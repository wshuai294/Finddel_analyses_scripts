#!/usr/bin/env python
"""strain_explained by haplotype (strain_v1 round 2, plan a-1-6-5-dreamy-lovelace Step 1b; bench/summarize_strain.py).

Question: does the relative whose reads carry a rel_only record itself carry the record's haplotype AT THE RECORD'S LOCUS?
Before 2026-10-12 the answer was 500 bp proximity to a host-vs-relative assembly difference (rel_diff2, EXPLAIN_TOL),
which the audit (ladder/reports/SD_strain_v1_reading_unexplained.md) found right by coincidence in 3 / 10 explained
records (the entry that "explained" them was a different nearby difference), blind to differences at alignment-block
boundaries (20 of 27 unexplained records were real), and satisfied by two false giant deletions (SD_..._giant.md:
sau DEL_8 99,440 bp and DEL_49 85,273 bp, each within 500 bp of some real difference).

The test, no new threshold:
1. Haplotype. bench/audit_records.build_haps rebuilds the record on its contig sequence R: FLANK (5 kb) of reference,
   the allele, FLANK of reference (two-sided: INS / DEL / REP / INV / DUP with a complete ALT), or flank + tail for a
   one-sided record (BND, and a LOWER_BOUND insertion's PARTIAL tails from `finddel extend`'s FASTA). ref_core is the
   same window with the reference in place of the allele (one-sided: the flank + the reference continuation of the
   tail's length).
2. Locus. The relative's assembly is aligned to the record's contig once per mixture (the cached rel_diff2_<k>.asm10 /
   asm5 PAFs of bench/summarize_strain.relative_diffs for F1 / F2: relative = query, host_win = target; the cached
   coasm/origin10_rel<k>.paf of origin_pafs for F3: co-assembly contig = query, relative = target; an asm20 pass is made
   and cached when those leave a flank in a gap). Each flank is anchored at the OUTERMOST flank base the relative has,
   through the longest primary alignment carrying it (the inner end may be a block boundary: an inversion's
   inverted-repeat edge, an IS the aligner split at). The host base is carried to the relative through the alignment's
   CIGAR; a base the alignment spans as a DELETION has no counterpart, and the anchor moves inward past it. The segment
   between the two anchors (two-sided; same relative contig, same strand, in order) or downstream of the one anchor
   (one-sided) is the relative's version of the locus. No base of a flank carried, anchors on different contigs /
   strands / out of order = the relative lacks the locus (sau BND 262204 and DEL_8's left flank lie inside the
   relative's 42,568 bp deletion: the one long alignment spans them as a D operation, the relative has no bases there,
   and the paste copies of those blocks elsewhere in the relative are no primary alignment of the flank) = unexplained
   for that relative.
3. Decision, two-sided (event_cut). The relative's version of the event is cut out of the locus by the record's INNER
   flank ends carried through the alignments: the cut runs from the nearest carried host base at or before
   (left inner end - w) to the nearest one at or after (right inner end + w), w = max(the record's sliding range at that
   junction by exact rotation, RESOLUTION - 1); an indel of record size the alignments place inside the flanks joins the
   cut when the record's own placement is ambiguous by that distance (shift_ambiguous: the same allele written there is a
   haplotype within the record's error budget of the original); a carried base is taken from ANY alignment on the
   anchors' contig and strand whose relative position lies between the anchors (a circular contig, `_C`, may wrap around
   its origin between them). The host bases between the cut and the record's breakpoints join both readings. The flanks
   themselves are not compared: their own differences (the relative's ANI, its other indels) are not the record's. The
   relative carries the record when
     NW(allele', middle) <= interior + (RESOLUTION - 1) + error_budget(len, id_median, reads=1)
                                                  (the event matches within ALT error; interior = the relative's measured
                                                   divergence over a host-derived INV / DUP allele's interval, 0 otherwise;
                                                   RESOLUTION - 1 = 49 bp of junction material below the pipeline's
                                                   minimum event size, which a record never carries)
     AND NW(ref_middle', middle) > NW(allele', middle) + error_budget(size, id_median, reads=1)
                                                                                  (the event is what separates the readings)
   size = the event's extent (INS the added bases, DEL end - pos, REP the larger side, INV the segment). When the cut
   refuses, the whole window between the anchors is read as well: NW(ref_core, seg) - NW(hap, seg) > the noise margin
   (the reference reading is worse) AND NW(hap, seg) - NW(ref_core, seg) + size <= the event budget (the event's own
   error, the flanks cancelling), allowed only where the relative carries both inner flank ends (a relative whose
   deletion is larger than the record's would otherwise pass the record's partial deletion as error-free, the uncarried
   bases cancelling as flank differences): a record whose representation differs from the aligner's at a TSD-like
   junction (sau INS_3, the same 100 bp insertion written 60 bp apart as two rotations of the insert, 12 edits between
   the two haplotypes) is one haplotype there, where no cut can see it. id_median is capped at ID_CAP (0.999, the gold
   guard's convention: an identity of 1.0 measured on five reads is no error-free ALT).
   One-sided: the TAIL alone is followed into the relative beyond the flank's last carried base (the breakpoint widened
   by RESOLUTION - 1 toward the flank, the host bases between joining the tail and the reference continuation alike): the
   longest prefix P within error_budget(P, id_median, reads=2) (a single-read tail against an assembly consensus: two
   error-bearing sequences; bisection, SHW distance is monotone in the prefix), the second condition on the reference
   continuation over the same P, and P must reach the audit's junction window (audit_records.W = 200 bp). The plan's
   margin was size / 2; measured on synthetic pairs (tests/test_strain_hap.py), a one-sided view of a real insertion
   fails it, because the reference continuation and the insert are two UNRELATED sequences whose edit distance is ~0.5
   of their length (random DNA), not 1.0. What the second condition must exclude is a relative that equals the
   reference at the event (ed_ref == ed_hap up to the noise on the event's bases): the margin is that noise. A deletion
   still separates the readings by exactly its size, a wrong insert by ~0.5 size.
4. A record with several haplotypes (a BND's tail alleles, a LOWER_BOUND's R and L tails) is explained when ANY of them
   is: each tail is a view of one molecule and the relative carrying one of them carries the difference. A record whose
   reads name several relatives is tested against each; explained_rel lists the relatives that carry it. A record
   without a haplotype (a competitor's symbolic INS, a competitor's BND) falls back to the proximity rule, flagged
   explained_by=proximity.

The mechanisms the first runs on the real grid taught (ladder/reports/SR_bench_r2.md, 1b), each read on the sequences:
- The event's own cut decides, not the window. sau INS_61_a1 (59 bp): the relative carries the ALT's 59 bases exactly
  (edit distance 0) at the position, yet NW over the 10 kb window put the reference reading 44 edits closer: a 1,074 bp
  and a 1.6 kb relative deletion inside the two flanks (2,800 edits of structure) let the global alignment pair the 59
  inserted bases with host bases the relative lacks.
- The window decides where the cut cannot see the event's representation. sau INS_3 above; sau INS_24 (43 kb) is the
  opposite case, a real insertion of the relative whose Finddel ALT differs from the relative's by 4,514 edits: refused
  by both, a wrong-detail record.
- A one-sided tail is judged over the longest prefix the relative follows. kpn BND_14's 100 kb one-sided walk matches
  the relative's block for 22 kb and then diverges (the walk went on through reads of other molecules); sau BND_1's tail
  is the relative's for 1.7 kb (the relative's 121 bp deletion seen from one side) and then enters an element copy. The
  junction is the relative's in both; the prefix length is reported (tail_match) so the walk-off itself stays visible.
  The tail is budgeted on its own bases: sau BND_13 (false, L5) came out explained at tail_match 258 while the whole
  haplotype's slack (flank + tail) paid for a 17 %-divergent tail.
- A one-sided anchor prefers the alignment that STOPS at the breakpoint. kpn BND_10's right flank (the rrn operon) is
  covered by two alignments of the relative: the 658 kb block that continues the reference across the breakpoint (the
  relative's copy of the operon with the host's left neighbour) and the 280 kb block that begins at the breakpoint (the
  relative's junction). The longest covering alignment is the reference-like one.
- A flank anchors at the outermost base the relative HAS: when the flank's outer end lies in a relative deletion or in
  an alignment gap, the anchor moves inward to the first base an alignment carries. A flank no base of which the
  relative has is still no locus (L4, DEL_8).
- The cut's bases come from any colinear alignment. sau REP_7's insert matches the relative for all its 7,527 bases; its
  right inner end is carried by a 482 bp alignment of a pasted block, not by the anchor's alignment, which begins 2.9 kb
  later where the relative carries the adjacent record REP_8 (both HAP H1).
- asm20 as the last alignment pass: sau REP_35's right flank lies in the B4 relative's 6.5 %-divergent block where asm5
  and asm10 leave a gap; a relative-vs-contig asm20 alignment (minimap2, cached beside the asm5 / asm10 PAFs) covers it.
- A host-derived allele carries the relative's own differences over its host interval. sau INV_4 (1.19 Mb): the relative
  follows the inverted haplotype at 86,359 edits over 1.2 Mb against a reference reading of 587,577, yet a flank-measured
  budget was 5,176: the relative's other indels INSIDE the inverted interval (tens of kb) are not sequencing error. For
  an INV / DUP allele (reference bases rewritten) the relative's divergence over that host interval is read off the
  alignment's CIGAR (mismatches, inserted and deleted bases, uncarried bases) and added to the budget.
- sau DEL_2 54884-56832 (8 records): the relative replaced the deleted 1,948 bp IS copy by 37 bp of its own (Finddel's
  STATUS says novel:38; a DEL record carries no junction material below the 50 bp minimum event size): RESOLUTION.
- sau INS_36 (14.7 kb): the relative's circular chromosome begins 2.4 kb from the record, so the locus wraps around
  the contig origin between the two flanks.

Columns written by summarize_strain: explained_by (haplotype | proximity), explained_rel, hap_ed, ref_ed (the cut's or
the window's distances of the best haplotype), flank_ed (the interior divergence budgeted for an INV / DUP), hap_note
(per relative and haplotype: ok | the refusal, with tail_match=<bp> for one-sided views); strain_explained =
the verdict; explained_prox = the old proximity verdict kept for comparison.
"""
from __future__ import annotations

import bisect
import math
import os
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(BENCH.parent))
import _naming as naming  # noqa: E402
naming.alias_legacy_package()   # an arm from before the rename (package of the old name): `finddel.bridge` below still imports
import audit_records as ar  # noqa: E402
import build_strain_case as bsc  # noqa: E402
from finddel.bridge import error_budget  # noqa: E402

FLANK = ar.FLANK
JUNCTION_W = ar.W        # a one-sided tail must be followed for at least the audit's junction window (200 bp)
ID_DEFAULT = 0.995       # a record without ID_MEDIAN (a competitor's, a 2-read BND): the analysis identity
ID_CAP = 0.999           # an ID_MEDIAN of 1.0 measured on a few reads is no error-free ALT: capped at the HiFi rate, as the
                         # gold guard of bench/run_ladder.sh caps a gold record's ID_MIN
RESOLUTION = 50          # the pipeline's --min-size (bench/run_strain_case.sh): junction material below it is no event of the
                         # record (sau DEL_2 54884-56832: the relative replaced the 1,948 bp IS copy by 37 bp of its own, which
                         # Finddel's STATUS notes as novel:38 and the DEL record does not carry); the relative's version may
                         # differ from the allele by that much at the junctions
P_BUDGET = 1e-3          # error_budget's tail probability (bench/audit_records, finddel/bridge)
RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s: str) -> str:
    return s.translate(RC)[::-1]


# ------------------------------------------------------------------------------------------------ alignments
class Aln:
    """One primary alignment between the record's contig ("host" side) and a relative's assembly, in host coordinates:
    host interval [hs, he) 0-based half-open. The aligned blocks (M / = / X operations) are kept as sorted arrays
    (host start, host end, relative start, direction), so every lookup is a bisect: `rel_of` carries a host base to the
    relative (None in a deletion), the carried-base queries find the nearest aligned base, `indels` lists the I / D
    operations of at least RESOLUTION bases with their host position."""
    __slots__ = ("host", "hs", "he", "rel", "strand", "rec", "host_is_target", "preset", "_b0", "_b1", "_r0", "_dir", "_indels")

    def __init__(self, rec: bsc.PafRec, host_is_target: bool, preset: str = ""):
        self.rec, self.host_is_target, self.preset = rec, host_is_target, preset
        self.strand = rec.strand
        if host_is_target:
            self.host, self.hs, self.he, self.rel = rec.tname, rec.ts, rec.te, rec.qname
        else:
            self.host, self.hs, self.he, self.rel = rec.qname, rec.qs, rec.qe, rec.tname
        b0, b1, r0, dr, indels = [], [], [], [], []
        for op, n, q0, q1, t0, t1 in rec.ops():
            if op in "M=X":
                if host_is_target:
                    h0, h1 = t0, t1
                    rs, d = (q0, 1) if rec.strand == "+" else (q1 - 1, -1)
                else:
                    h0, h1 = q0, q1
                    rs, d = (t0, 1) if rec.strand == "+" else (t0 + n - 1, -1)
                b0.append(h0); b1.append(h1); r0.append(rs); dr.append(d)
            elif op in "ID" and n >= 50:
                h0 = t0 if host_is_target else q0
                h1 = t1 if host_is_target else q1
                if not host_is_target and op == "I":        # an insertion of host bases is a D of the relative: host interval [q0, q1)
                    indels.append(("D", h0, h1, n))
                elif not host_is_target:                    # a deletion of host bases = relative bases inserted between host q0 - 1 and q0
                    indels.append(("I", q0, q0, n))
                else:
                    indels.append((op, h0, h1, n))
        self._b0, self._b1, self._r0, self._dir = b0, b1, r0, dr
        if not host_is_target and rec.strand == "-":        # host = query of a minus-strand alignment: blocks come in decreasing host order
            order = sorted(range(len(b0)), key=lambda i: b0[i])
            self._b0, self._b1, self._r0, self._dir = [b0[i] for i in order], [b1[i] for i in order], [r0[i] for i in order], [dr[i] for i in order]
            indels.sort(key=lambda x: x[1])
        self._indels = indels

    def span(self) -> int:
        return self.he - self.hs

    def _block(self, x0: int):
        """Index of the block carrying 0-based host base x0, or None."""
        i = bisect.bisect_right(self._b0, x0) - 1
        if i >= 0 and self._b0[i] <= x0 < self._b1[i]:
            return i
        return None

    def rel_of(self, x0: int):
        i = self._block(x0)
        if i is None:
            return None
        return self._r0[i] + self._dir[i] * (x0 - self._b0[i])

    def carried_blocks(self):
        """The host intervals [h0, h1) (0-based) this alignment carries as aligned bases."""
        return zip(self._b0, self._b1)

    def carries(self, pos1: int) -> bool:
        return self._block(pos1 - 1) is not None

    def last_carried_le(self, pos1: int):
        """The last host base (1-based) <= pos1 this alignment carries, or None."""
        i = bisect.bisect_right(self._b0, pos1 - 1) - 1
        if i < 0:
            return None
        return min(self._b1[i], pos1)

    def first_carried_ge(self, pos1: int):
        """The first host base (1-based) >= pos1 this alignment carries, or None."""
        i = bisect.bisect_right(self._b1, pos1 - 1)
        if i >= len(self._b0):
            return None
        return max(self._b0[i] + 1, pos1)

    def outermost_carried(self, lo: int, hi: int, outer_is_left: bool):
        """The outermost base (1-based) of host flank [lo, hi] this alignment carries as an aligned base, or None."""
        if outer_is_left:
            p = self.first_carried_ge(lo)
            return p if p is not None and p <= hi else None
        p = self.last_carried_le(hi)
        return p if p is not None and p >= lo else None

    def indels(self):
        """(op, h0, h1, n): the I / D operations of >= 50 bases in host coordinates (an I has h0 == h1: relative bases
        between host bases h0 - 1 and h0, 0-based)."""
        return self._indels


def load_alignments(paf: str, host_is_target: bool, preset: str = "") -> list[Aln]:
    if not paf or not os.path.exists(paf):
        return []
    return [Aln(r, host_is_target, preset) for r in bsc.read_paf(paf) if r.tp == "P"]


def locate(alns: list[Aln], contig: str, pos1: int):
    """(alignment, relative 0-based base) of host base pos1 (1-based) through the LONGEST primary alignment covering
    it; (None, None) when none covers it; (aln, None) when the alignment spans the base as a deletion."""
    x0 = pos1 - 1
    cands = [a for a in alns if a.host == contig and a.hs <= x0 < a.he]
    if not cands:
        return None, None
    a = max(cands, key=lambda a: a.span())
    return a, a.rel_of(x0)


class RelativeLocus:
    """One relative's assembly and its alignments against the record contigs of one case form. `asm20` = (paf path,
    host fasta, host_is_target): the alignment made on demand (minimap2 -cx asm20 --cs, cached) when the asm10 / asm5
    passes leave a flank with no carried base."""

    def __init__(self, name: str, assembly: str, pafs: list[tuple[str, bool]], asm20=None, threads: int = 4):
        import pysam
        self.name, self.assembly, self.asm20, self.threads = name, assembly, asm20, threads
        self.fa = pysam.FastaFile(assembly)
        self.alns = []
        for paf, host_is_target in pafs:                 # the asm10 pass first, asm5 second
            self.alns.append(load_alignments(paf, host_is_target, os.path.basename(paf)))
        self._asm20_loaded = False

    def _load_asm20(self) -> bool:
        if self._asm20_loaded or not self.asm20:
            return False
        self._asm20_loaded = True
        paf, host_fa, host_is_target = self.asm20
        if not os.path.exists(paf):
            import subprocess
            target, query = (host_fa, self.assembly) if host_is_target else (self.assembly, host_fa)
            subprocess.run(f"minimap2 -cx asm20 --cs -t {self.threads} {target} {query} 2>/dev/null > {paf}.tmp && mv {paf}.tmp {paf}",
                           shell=True, check=True, executable="/bin/bash")
        self.alns.append(load_alignments(paf, host_is_target, os.path.basename(paf)))
        return True

    def locate(self, contig: str, pos1: int):
        """(alignment, relative base) of one host base through the longest covering alignment of the first pass that
        covers it (asm10, asm5, asm20)."""
        for alns in self.alns:
            a, q = locate(alns, contig, pos1)
            if a is not None:
                return a, q
        return None, None

    def anchor(self, contig: str, flank: tuple, outer_is_left: bool, breakpoint: int | None = None, tail_dir: int = 0):
        """The flank's anchor (alignment, relative 0-based base, host 1-based base): the OUTERMOST flank base some
        primary alignment carries, the asm10 pass first, then asm5, then asm20 (made on demand). Among the alignments
        carrying that base, a one-sided record (`breakpoint`, `tail_dir` = -1 when the tail lies at lower host
        coordinates, +1 higher) prefers the alignments that do not reach beyond the breakpoint into the tail's side (the
        relative's version of the junction, not its copy of the reference arrangement); then the longest wins.
        (None, None, None) when no base of the flank is carried: the relative lacks the locus."""
        lo, hi = flank
        passes = list(range(len(self.alns)))
        while True:
            for i in passes:
                cands = []
                for a in self.alns[i]:
                    if a.host != contig or a.hs >= hi or a.he <= lo - 1:
                        continue
                    pos1 = a.outermost_carried(lo, hi, outer_is_left)
                    if pos1 is not None:
                        cands.append((pos1, a))
                if not cands:
                    continue
                outer = min(c[0] for c in cands) if outer_is_left else max(c[0] for c in cands)
                at = [a for p, a in cands if p == outer]
                if breakpoint is not None and tail_dir:
                    stop = [a for a in at if (a.hs >= breakpoint - 1 if tail_dir < 0 else a.he <= breakpoint)]
                    if stop:
                        at = stop
                a = max(at, key=lambda a: a.span())
                return a, a.rel_of(outer - 1), outer
            if not self._load_asm20():
                return None, None, None
            passes = [len(self.alns) - 1]

    def divergence_in(self, contig: str, lo: int, hi: int) -> int:
        """The relative's edits against host bases [lo, hi] (1-based): over the longest primary alignment covering the
        interval's bases, mismatches + inserted bases + deleted bases inside it, plus the host bases no alignment carries.
        What a relative's version of a host-derived allele (an inverted or duplicated interval) legitimately differs by."""
        x0, x1 = lo - 1, hi
        cands = [a for alns in self.alns for a in alns if a.host == contig and a.hs < x1 and a.he > x0]
        if not cands:
            return hi - lo + 1
        a = max(cands, key=lambda a: min(a.he, x1) - max(a.hs, x0))
        edits, carried = 0, 0
        for op, n, q0, q1, t0, t1 in a.rec.ops():
            h0, h1 = (t0, t1) if a.host_is_target else (min(q0, q1), max(q0, q1))
            if op == "I":
                if x0 <= h0 < x1:
                    edits += n
            elif op in "M=XD":
                ov = min(h1, x1) - max(h0, x0)
                if ov > 0:
                    if op == "X":
                        edits += ov
                    elif op == "D":
                        edits += ov
                    elif op == "M":
                        # a plain M hides mismatches: compare the bases
                        qs = a.rel_of(max(h0, x0))
                        if qs is not None and a.strand == "+":
                            rs = self.seq(a.rel, qs, qs + ov)
                        elif qs is not None:
                            rs = rc(self.seq(a.rel, qs - ov + 1, qs + 1))
                        else:
                            rs = ""
                        hs_ = max(h0, x0)
                        edits += sum(1 for i, b in enumerate(rs) if i + hs_ < len(self._host_cache(contig)) and b != self._host_cache(contig)[hs_ + i]) if rs else 0
                    if op != "D":
                        carried += ov
        return edits + (hi - lo + 1 - carried)

    def _host_cache(self, contig: str) -> str:
        return getattr(self, "_host_seqs", {}).get(contig, "")

    def set_host(self, contig: str, seq: str) -> None:
        if not hasattr(self, "_host_seqs"):
            self._host_seqs = {}
        self._host_seqs[contig] = seq

    def carried_on(self, contig: str, pos1: int, rel_ctg: str, strand: str):
        """(alignment, relative base) of host pos1 through an alignment on relative contig rel_ctg and strand, the
        longest covering one; (None, None) when none carries it."""
        x0 = pos1 - 1
        for alns in self.alns:
            c = [a for a in alns if a.host == contig and a.rel == rel_ctg and a.strand == strand and a.hs <= x0 < a.he and a.rel_of(x0) is not None]
            if c:
                a = max(c, key=lambda a: a.span())
                return a, a.rel_of(x0)
        return None, None

    def seq(self, ctg: str, s: int, e: int) -> str:
        """Relative bases [s, e) clamped to the contig."""
        n = self.fa.get_reference_length(ctg)
        s, e = max(0, s), min(n, e)
        return self.fa.fetch(ctg, s, e).upper() if e > s else ""


def relative_loci(mixd: str, form: str, outroot: str, prefixes) -> dict:
    """{rel<k>: RelativeLocus} for the relatives named by `prefixes` of a mixture, for the case form: F1 / F2 use the
    rel_diff2_<k> PAFs against host_win, F3 the origin10_rel<k> PAFs against the co-assembly contigs; the asm20 pass is
    made beside them when needed."""
    import pandas as pd
    out = {}
    if not prefixes:
        return out
    rd = pd.read_csv(os.path.join(mixd, "README.tsv"), sep="\t", dtype=str).set_index("key")["value"]
    man = bsc.load_manifest(rd["species"], outroot)
    for pre in sorted(prefixes):
        k = int(pre[3:])
        iso = rd.get(f"rel{k}_isolate")
        if iso is None:
            continue
        asm = man.loc[man.isolate == iso, "assembly"].iloc[0]
        if form == "F3":
            pafs = [(os.path.join(mixd, "coasm", f"origin10_rel{k}.paf"), False)]
            asm20 = (os.path.join(mixd, "coasm", f"origin20_rel{k}.paf"), os.path.join(mixd, "coasm", "f3_contigs.fa"), False)
        else:
            pafs = [(os.path.join(mixd, f"rel_diff2_{k}.asm10.paf"), True), (os.path.join(mixd, f"rel_diff2_{k}.asm5.paf"), True)]
            asm20 = (os.path.join(mixd, f"rel_diff2_{k}.asm20.paf"), os.path.join(mixd, "host_win.fa"), True)
        pafs = [(p, t) for p, t in pafs if os.path.exists(p)]
        if pafs:
            out[pre] = RelativeLocus(pre, asm, pafs, asm20 if os.path.exists(asm20[1]) else None)
    return out


# ------------------------------------------------------------------------------------------------ haplotype geometry
def hap_geometry(r: dict, hap: dict, R: str) -> dict:
    """The host flank intervals (1-based inclusive) and pieces of one haplotype of build_haps: kind, left (lo, hi) or
    None, right (lo, hi) or None, the flank sequences, the allele (two-sided: the bases between the flanks) or the tail
    (one-sided), ref_middle (the reference bases the allele replaces) and ref_core (the window with the reference in
    place of the allele; one-sided: flank + the reference continuation of the tail's length)."""
    seq, kind, js, span, rj = hap["seq"], hap["kind"], hap["junctions"], hap["insert_span"], hap["ref_junctions"]
    L = len(R)
    g = dict(kind=kind, left=None, right=None, lflank="", rflank="", tail="", allele="", ref_middle="", ref_core="")
    if kind == "two_sided":
        ll = js[0]
        rl = len(seq) - (span[1] if span else js[-1])
        lhi = rj[0]                                  # last host base of the left flank
        g["left"] = (lhi - ll + 1, lhi)
        rlo = rj[-1] + 1                             # first host base of the right flank
        g["right"] = (rlo, rlo + rl - 1)
        g["lflank"], g["rflank"] = seq[:ll], seq[len(seq) - rl:]
        g["allele"] = seq[ll:len(seq) - rl]
        g["ref_middle"] = R[lhi:rlo - 1]
        g["ref_core"] = R[g["left"][0] - 1:g["right"][1]]
    elif kind == "one_sided_R":
        ll = js[0]
        lhi = rj[0]
        g["left"] = (lhi - ll + 1, lhi)
        g["lflank"], g["tail"] = seq[:ll], seq[ll:]
        g["ref_core"] = g["lflank"] + R[lhi:min(L, lhi + len(g["tail"]))]
    elif kind == "one_sided_L":
        tl = js[0]
        g["tail"], g["rflank"] = seq[:tl], seq[tl:]
        rl = len(g["rflank"])
        # BND L: the flank begins AT the breakpoint base rj[0]; a LOWER_BOUND's .L tail: one base after it
        start = rj[0] if R[rj[0] - 1:rj[0] - 1 + rl] == g["rflank"] else rj[0] + 1
        g["right"] = (start, start + rl - 1)
        g["ref_core"] = R[max(0, start - 1 - tl):start - 1] + g["rflank"]
    return g


def event_size(r: dict, hap: dict, g: dict) -> int:
    t = r["svtype"]
    if g["kind"] != "two_sided":
        return len(g["tail"])
    if t in ("INS", "DUP"):
        return max(len(hap["seq"]) - len(g["ref_core"]), 1)          # the bases the haplotype adds (DUP: the extra copies)
    if t == "REP":
        return max(r["end"] - r["pos"], r["inslen"] or (hap["insert_span"][1] - hap["insert_span"][0]))
    if t == "DEL":
        return r["end"] - r["pos"]
    if t == "INV":
        return hap["insert_span"][1] - hap["insert_span"][0]
    return abs(r["svlen"]) or (r["end"] - r["pos"])


_EDIT_CACHE: dict = {}
_EDIT_START = 256


def _edit(q: str, t: str, mode: str, k: int) -> int:
    """edlib edit distance within k (-1 above it); the length difference is a lower bound, so a pair whose lengths
    differ by more than k is above it without an alignment (a 1.2 Mb reference core against an inverted segment).

    Two exact savings, neither changes an answer. (1) edlib given a fixed k runs ONE banded pass of width ~2k, so the
    whole-window readings (k = 2 x size + len / 10, larger than the sequences for a Mb-scale INV / DUP) cost the full
    n x m matrix whatever the true distance (a 1.2 Mb pair at distance 1e5: 80-200 s). The band is therefore doubled
    from the length difference until the distance fits (the answer is the distance when it is <= k, else -1, which
    every band >= the distance returns identically). (2) A pair is aligned once: records of one locus (every caller's
    records, every relative and haplotype) present the same two strings."""
    import edlib
    if not q or not t:
        return max(len(q), len(t)) if max(len(q), len(t)) <= k else -1
    if abs(len(q) - len(t)) > k and mode == "NW":
        return -1
    key = None
    if len(q) * len(t) > 4e8:               # only the pairs that cost seconds are worth a digest
        import hashlib
        key = (hashlib.blake2b(q.encode(), digest_size=16).digest(), hashlib.blake2b(t.encode(), digest_size=16).digest(), mode, k)
        if key in _EDIT_CACHE:
            return _EDIT_CACHE[key]
    kt = min(k, max(_EDIT_START, abs(len(q) - len(t)) * 2)) if k >= 0 else k
    while True:
        d = edlib.align(q, t, mode=mode, task="distance", k=kt)["editDistance"]
        if d >= 0 or kt >= k or kt < 0:
            break
        kt = min(k, kt * 4)
    if key is not None:
        _EDIT_CACHE[key] = d
    return d


def _budget(flank_ed: int, length: int, id_median: float) -> int:
    return int(math.ceil(flank_ed + error_budget(length, id_median, p=P_BUDGET, reads=1)))


def _oriented(rel: RelativeLocus, a: Aln, q_from: int, n: int, forward: bool) -> str:
    """n relative bases starting at relative base q_from and running in the direction of INCREASING host coordinates
    (forward=True; returned in the host's orientation) or of DECREASING ones (forward=False; returned read away from
    the anchor, i.e. in the reverse-complement of the host's orientation)."""
    fwd_in_q = (a.strand == "+") == forward
    if fwd_in_q:
        return rel.seq(a.rel, q_from, q_from + n)
    return rc(rel.seq(a.rel, q_from - n + 1, q_from + 1))


def _prefix_fit(q: str, t: str, k: int):
    """SHW of q against the start of t within k: (distance, 0-based end in t of the best prefix alignment), (-1, None)
    above k."""
    import edlib
    if not q:
        return 0, -1
    if not t:
        return (len(q), -1) if len(q) <= k else (-1, None)
    r = edlib.align(q, t, mode="SHW", task="locations", k=k)
    if r["editDistance"] < 0:
        return -1, None
    return r["editDistance"], r["locations"][0][1]


def _tail_follow(tail: str, seg_tail: str, ref_tail: str, id_median: float):
    """How far the relative follows a one-sided tail: the longest prefix P of `tail` within error_budget(P, id_median,
    reads=2) against `seg_tail` (the relative beyond the flank; SHW, monotone in P, found by bisection), the distance
    there, and the reference continuation's distance over the same P. The budget is the tail's own: a one-sided tail is
    single-read material joined by the walk and the relative's assembly is another error-bearing consensus, two
    sequences of one element (bridge.error_budget's reads=2); nothing of the flank's slack is spent on it."""
    def fit(P):
        k = int(math.ceil(error_budget(P, id_median, p=P_BUDGET, reads=2)))
        d, _ = _prefix_fit(tail[:P], seg_tail, k)
        return d, k
    T = len(tail)
    d, k = fit(T)
    if d >= 0:
        P = T
    else:
        lo, hi = 0, T
        while hi - lo > 1:
            mid = (lo + hi) // 2
            dm, _ = fit(mid)
            if dm >= 0:
                lo = mid
            else:
                hi = mid
        P = lo
        d, k = fit(P)
    margin = int(math.ceil(error_budget(max(P, 1), id_median, p=P_BUDGET, reads=2)))
    dr, _ = _prefix_fit(ref_tail[:P], seg_tail, d + margin)
    return P, d, (dr if dr >= 0 else -1), d + margin


def slide_range(R: str, li: int, ri: int, allele: str) -> tuple[int, int]:
    """How far the event can slide left / right on the reference and describe the same haplotype (the rotation of
    bench/evaluate.left_align / left_align_insertion applied to both the replaced bases X = R[li+1..ri-1] and the allele
    Y): one step left while the base before the event equals the last base of X and of Y (both rotating), one step right
    while the base after it equals their first base. The aligner may place the relative's indel anywhere in that range
    (sau INS_24: the relative's 44 kb insertion placed 9 bp before Finddel's position)."""
    X, Y = R[li:ri - 1], allele
    left = 0
    while li - 1 - left >= 0:
        b = R[li - 1 - left]
        if X and b != X[len(X) - 1 - (left % len(X))]:
            break
        if Y and b != Y[len(Y) - 1 - (left % len(Y))]:
            break
        if not X and not Y:
            break
        left += 1
    right = 0
    while ri - 1 + right < len(R):
        b = R[ri - 1 + right]
        if X and b != X[right % len(X)]:
            break
        if Y and b != Y[right % len(Y)]:
            break
        if not X and not Y:
            break
        right += 1
    return left, right


def shift_ambiguous(R: str, li: int, ri: int, allele: str, d: int, id_median: float) -> bool:
    """Is the record's placement ambiguous by d bases (d > 0 right, d < 0 left) within its own error budget: does the
    same allele written d bases away give a haplotype within error_budget(len, id_median, reads=1) of the record's? sau
    INS_3: a 100 bp insertion whose first 60 bases are a near-copy (7 mismatches) of the 60 host bases that follow it, so
    Finddel wrote it at 89372 and the relative's alignment at 89432: the two haplotypes are 12 edits apart over 4 kb. The
    exact rotation of slide_range sees no slide there; this sees the two placements as one record."""
    lo, hi = max(0, li - FLANK), min(len(R), ri - 1 + FLANK)
    nli, nri = li + d, ri + d
    if nli < lo or nri - 1 > hi or nli < 0 or nri - 1 > len(R):
        return False
    hap = R[lo:li] + allele + R[ri - 1:hi]
    hap2 = R[lo:nli] + allele + R[nri - 1:hi]
    k = int(math.ceil(error_budget(len(hap), id_median, p=P_BUDGET, reads=1)))
    return _edit(hap, hap2, "NW", k) >= 0


def circular(rel_ctg: str) -> bool:
    """hifiasm's circular contigs carry the _C suffix in this project's renamed assemblies."""
    return rel_ctg.endswith("_C")


def _unwrap(q: int, q_ref: int, n: int, strand: str) -> int:
    """Relative coordinate q as a monotone coordinate along the host direction starting at q_ref on a circular contig
    of length n: on '+' the host direction is increasing q, on '-' decreasing."""
    if strand == "+":
        return q if q >= q_ref else q + n
    return q if q <= q_ref else q - n


def _rel_slice(rel: RelativeLocus, ctg: str, a: int, b: int, strand: str) -> str:
    """Relative bases from monotone coordinate a to b (inclusive, host direction) in host orientation, across the
    origin of a circular contig when needed."""
    n = rel.fa.get_reference_length(ctg)
    if strand == "+":
        if b < a:
            return ""
        if b < n:
            return rel.seq(ctg, a, b + 1)
        return rel.seq(ctg, a, n) + rel.seq(ctg, 0, b - n + 1)
    if b > a:
        return ""
    if b >= 0:
        return rc(rel.seq(ctg, b, a + 1))
    return rc(rel.seq(ctg, 0, a + 1) + rel.seq(ctg, n + b, n))


def event_cut(rel: RelativeLocus, ctg: str, g: dict, aL: Aln, aR: Aln, qL: int, qR: int, id_median: float = ID_DEFAULT):
    """The relative's version of the event and the two readings to compare it with. The cut runs from hL, the nearest
    carried host base at or before (left inner end - w_left), to hR, the nearest carried base at or after (right inner
    end + w_right), where w = max(the record's sliding range at that junction, RESOLUTION - 1): the aligner may have
    placed the relative's indel anywhere in the junction homology (sau INS_24: 9 bp before Finddel's position) or within
    the record resolution (sau INS_3: 60 bp inside a tandem context), and the host bases added to both readings cost
    nothing. A carried base is taken from ANY alignment on the anchors' contig and strand whose relative position lies
    between the two anchors (sau REP_7: the right inner end is carried by a 482 bp alignment of a pasted block, not by
    the anchor's alignment, which begins 2.9 kb later, where the relative carries the adjacent record REP_8). Returns
    (middle, allele', ref_middle'), or None when no such bases exist in order."""
    R = g["R"]
    li, ri = g["left"][1], g["right"][0]
    sl, sr = slide_range(R, li, ri, g["allele"])
    tL = max(g["left"][0], li - max(sl, RESOLUTION - 1))
    tR = min(g["right"][1], ri + max(sr, RESOLUTION - 1))
    n = rel.fa.get_reference_length(aL.rel)
    strand = aL.strand
    uL, uR = qL, _unwrap(qR, qL, n, strand) if circular(aL.rel) else qR
    if (strand == "+" and uR < uL) or (strand == "-" and uR > uL):
        return None
    alns = [a for alns in rel.alns for a in alns if a.host == ctg and a.rel == aL.rel and a.strand == strand]
    # an indel of record size the alignments place inside the flanks: part of the cut when the record's own placement is
    # ambiguous by that distance (shift_ambiguous), whatever the exact rotation says
    for a in alns:
        if a.hs >= g["right"][1] or a.he <= g["left"][0] - 1:
            continue
        for op, h0, h1, nn in a.indels():
            # inside the FLANKS only: an op inside the event's own interval (an INV's relative indels) is the interior
            if nn < RESOLUTION or h0 < g["left"][0] - 1 or h0 > g["right"][1] or (li <= h0 < ri - 1):
                continue
            d = h0 - li
            if d == 0 or (li + d < g["left"][0]) or (ri + d > g["right"][1]):
                continue
            if shift_ambiguous(R, li, ri, g["allele"], d, id_median):
                if d < 0:
                    tL = min(tL, li + d)
                else:
                    tR = max(tR, h1 + 1 + (ri - li - 1))

    def nearest(target, before: bool):
        """(host base, relative monotone coordinate) of the carried base nearest to `target` on the required side whose
        relative position lies between the anchors; per alignment the candidate is its nearest carried base, then the
        next block outward while the relative position falls outside the anchors."""
        best = None
        for a in alns:
            pos1 = a.last_carried_le(target) if before else a.first_carried_ge(target)
            steps = 0
            while pos1 is not None and steps < 64:
                q = a.rel_of(pos1 - 1)
                u = _unwrap(q, qL, n, strand) if circular(aL.rel) else q
                if min(uL, uR) <= u <= max(uL, uR):
                    if best is None or (pos1 > best[0] if before else pos1 < best[0]):
                        best = (pos1, u)
                    break
                i = a._block(pos1 - 1)
                if before:
                    pos1 = a.last_carried_le(a._b0[i]) if i is not None and i > 0 else None
                else:
                    pos1 = a.first_carried_ge(a._b1[i] + 1) if i is not None else None
                steps += 1
        return best

    L = nearest(tL, True)
    Rr = nearest(tR, False)
    if L is None or Rr is None:
        return None
    (hL, u1), (hR, u2) = L, Rr
    if hR <= hL:
        return None
    if strand == "+":
        if u2 < u1 + 1:
            return None
        middle = _rel_slice(rel, aL.rel, u1 + 1, u2 - 1, "+")
    else:
        if u2 > u1 - 1:
            return None
        middle = _rel_slice(rel, aL.rel, u1 - 1, u2 + 1, "-")
    allele = R[hL:li] + g["allele"] + R[ri - 1:hR - 1]
    ref_middle = R[hL:hR - 1]
    return middle, allele, ref_middle


def judge_haplotype(r: dict, hap: dict, R: str, rel: RelativeLocus, id_median: float) -> dict:
    """One haplotype of one record against one relative. Returns dict(explained, ed_hap, ed_ref, ed_flanks, budget,
    size, tail_match, note). ed_hap / ed_ref are the event-cut distances (two-sided) or the tail's (one-sided)."""
    g = hap_geometry(r, hap, R)
    g["R"] = R
    seq, ctg = hap["seq"], r["contig"]
    size = event_size(r, hap, g)
    out = dict(explained=False, ed_hap=None, ed_ref=None, ed_flanks=None, budget=None, size=size, tail_match=None, note="")
    margin = int(math.ceil(error_budget(size, id_median, p=P_BUDGET, reads=1)))
    if g["kind"] == "two_sided":
        aL, qL, pL = rel.anchor(ctg, g["left"], True)
        aR, qR, pR = rel.anchor(ctg, g["right"], False)
        if aL is None or aR is None:
            out["note"] = "no_locus:flank_not_carried"; return out
        if aL.rel != aR.rel or aL.strand != aR.strand:
            out["note"] = "no_locus:anchors_on_different_contigs_or_strands"; return out
        if not circular(aL.rel) and ((aL.strand == "+" and qL > qR) or (aL.strand == "-" and qL < qR)):
            out["note"] = "no_locus:anchors_out_of_order"; return out
        interior = 0
        if r["svtype"] in ("INV", "DUP"):     # a host-derived allele carries the relative's own differences over its interval
            rel.set_host(ctg, R)
            interior = rel.divergence_in(ctg, g["left"][1] + 1, g["right"][0] - 1)
        cut = event_cut(rel, ctg, g, aL, aR, qL, qR, id_median)
        note_cut = "no_locus:event_cut_not_colinear"
        if cut is not None:
            middle, allele, ref_middle = cut
            k1 = _budget(interior + RESOLUTION - 1, max(len(allele), len(middle), 1), id_median)
            ev_hap = _edit(allele, middle, "NW", k1)
            out.update(ed_flanks=interior, budget=k1, ed_hap=ev_hap)
            if ev_hap < 0:
                note_cut = f"event>budget({k1})"
            else:
                ev_ref = _edit(ref_middle, middle, "NW", ev_hap + margin)
                out["ed_ref"] = ev_ref if ev_ref >= 0 else f">{ev_hap + margin}"
                if ev_ref >= 0:
                    note_cut = "relative_equals_reference_at_the_event"
                else:
                    out["explained"] = True; out["note"] = "ok"
                    return out
        # the whole-window reading, where a representation of the event the cut cannot see (sau INS_3: the same insertion
        # written 60 bp apart as two rotations, 12 edits between the haplotypes) is still one haplotype: the flanks cancel
        # between the two readings, the event's own error is NW(hap, seg) - NW(ref_core, seg) + size, and the reference
        # reading must be worse by more than the noise on the event's bases
        # ... and only where the relative carries both of the record's inner flank ends: a relative lacking them (its
        # deletion larger than the record's) would let the uncarried bases cancel as flank differences
        li, ri = g["left"][1], g["right"][0]
        if rel.carried_on(ctg, li, aL.rel, aL.strand)[1] is None or rel.carried_on(ctg, ri, aL.rel, aL.strand)[1] is None:
            out["note"] = note_cut + "|window_not_applicable(inner_end_not_carried)"; return out
        seg = _rel_slice(rel, aL.rel, qL, _unwrap(qR, qL, rel.fa.get_reference_length(aL.rel), aL.strand) if circular(aL.rel) else qR, aL.strand)
        cutL, cutR = pL - g["left"][0], g["right"][1] - pR
        hap_seq = seq[cutL:len(seq) - cutR if cutR else None]
        ref_core = g["ref_core"][cutL:len(g["ref_core"]) - cutR if cutR else None]
        kw = 2 * size + int(math.ceil(interior + RESOLUTION - 1 + error_budget(len(hap_seq), id_median, p=P_BUDGET, reads=1))) + len(hap_seq) // 10
        w_ref = _edit(ref_core, seg, "NW", kw + max(len(ref_core), len(seg)) // 10 + abs(len(ref_core) - len(seg)))
        w_hap = _edit(hap_seq, seg, "NW", kw + max(len(hap_seq), len(seg)) // 10 + abs(len(hap_seq) - len(seg)))
        if w_ref < 0 or w_hap < 0:
            out["note"] = note_cut + "|window_undecided"; return out
        ev_err = w_hap - w_ref + size
        kb = int(math.ceil(interior + RESOLUTION - 1 + error_budget(len(hap_seq), id_median, p=P_BUDGET, reads=1)))
        out["note"] = note_cut + f"|window:hap={w_hap},ref={w_ref}"
        if w_ref - w_hap > margin and ev_err <= kb:
            out.update(explained=True, ed_hap=w_hap, ed_ref=w_ref, budget=kb, note=f"ok(window:hap={w_hap},ref={w_ref},event_err={ev_err})")
        return out
    # ---- one-sided: the flank anchored, the tail followed as far as the relative follows it
    one_left = g["kind"] == "one_sided_R"
    flank = g["left"] if one_left else g["right"]
    bp = flank[1] if one_left else flank[0]
    a, q, p_anchor = rel.anchor(ctg, flank, one_left, breakpoint=bp, tail_dir=1 if one_left else -1)
    if a is None:
        out["note"] = "no_locus:flank_not_carried"; return out
    # the tail begins where the relative's version of the flank ends: the breakpoint base when the anchor alignment
    # carries it, else its last carried base toward the breakpoint (the uncarried bases are deleted in the relative and
    # join the reference continuation of the comparison)
    # widened by the record resolution: the aligner may place the relative's junction within it (sau BND_28, the
    # one-sided view of the 44 kb insertion the relative's alignment places 9 bp earlier); the host bases between join
    # the tail and the reference continuation alike
    t = max(flank[0], bp - (RESOLUTION - 1)) if one_left else min(flank[1], bp + (RESOLUTION - 1))
    hF = a.last_carried_le(t) if one_left else a.first_carried_ge(t)
    if hF is None:
        out["note"] = "no_locus:flank_not_carried"; return out
    qF = a.rel_of(hF - 1)
    extra = R[hF:bp] if one_left else R[bp - 1:hF - 1]
    tail = (extra + g["tail"]) if one_left else (g["tail"] + extra)
    ref_tail = (R[hF:hF + len(tail)] if one_left else R[max(0, hF - 1 - len(tail)):hF - 1])
    if not one_left:                        # the L form read from its flank outward: everything in that orientation
        tail, ref_tail = rc(tail), rc(ref_tail)
    k_fl = int(math.ceil(error_budget(len(tail), id_median, p=P_BUDGET, reads=2)))
    seg_tail = _oriented(rel, a, qF, len(tail) + k_fl + 2, forward=one_left)[1:]      # from the base after hF
    P, d, dr, k2 = _tail_follow(tail, seg_tail, ref_tail, id_median)
    out.update(ed_flanks=0, budget=int(math.ceil(error_budget(max(P, 1), id_median, p=P_BUDGET, reads=2))), ed_hap=d, tail_match=P,
               ed_ref=dr if dr >= 0 else f">{k2}")
    if P - len(extra) < JUNCTION_W:
        out["note"] = f"junction_not_followed(tail_match={max(0, P - len(extra))})"; return out
    if dr >= 0:
        out["note"] = f"relative_equals_reference_at_the_event(tail_match={P})"; return out
    out["explained"] = True
    out["note"] = "ok" if P == len(tail) else f"ok(tail_match={P}/{len(tail)})"
    out["tail_match"] = max(0, P - len(extra))
    return out


def explained_by_haplotype(r: dict, R: str, tails: dict, rels: dict, siblings=()) -> dict:
    """The record (audit_records.load_vcf dict) against every relative in `rels` ({prefix: RelativeLocus}). Returns
    dict(explained, explained_rel, hap_ed, ref_ed, flank_ed, note, n_haps); n_haps 0 = no haplotype (fallback)."""
    haps = ar.build_haps(r, R, tails, siblings)
    res = dict(explained=False, explained_rel="", hap_ed="", ref_ed="", flank_ed="", note="", n_haps=len(haps))
    if not haps:
        res["note"] = "no_haplotype"; return res
    try:
        idm = min(float(r.get("id_median") or ID_DEFAULT), ID_CAP)
    except ValueError:
        idm = ID_DEFAULT
    notes, best, who = [], None, []
    for pre, rel in rels.items():
        for h in haps:
            t = judge_haplotype(r, h, R, rel, idm)
            notes.append(f"{pre}:{h['name'][len(r['id']):] or 'hap'}:{t['note']}")
            if t["explained"] and pre not in who:
                who.append(pre)
            if best is None or (t["explained"] and not best["explained"]) or \
               (t["explained"] == best["explained"] and t["ed_hap"] is not None and (best["ed_hap"] is None or t["ed_hap"] < best["ed_hap"])):
                best = t
    res.update(explained=bool(who), explained_rel=";".join(who), note="|".join(notes))
    if best is not None:
        res.update(hap_ed="" if best["ed_hap"] is None else best["ed_hap"], ref_ed="" if best["ed_ref"] is None else best["ed_ref"],
                   flank_ed="" if best["ed_flanks"] is None else best["ed_flanks"])
    return res
