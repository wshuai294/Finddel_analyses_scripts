#!/usr/bin/env python3
"""The IS-family case: a host with a dispersed multi-copy IS, part of it polymorphic, and reads of OTHER genomes
that carry the same family - the stratum in which Finddel's re-entry closure reported an 85 kb deletion between two
IS copies of susan2 3366_C (2026-09-21).

What the existing simulators cannot express, and this one does:
  * a payload that IS present in the reference: `simulate.py` verifies every payload absent (`_novel_seq`), so an
    IS copy could never be a polymorphic insertion or deletion. Here `--is-del` host copies are ABSENT from the
    donor (true 1.4 kb deletions) and `--is-ins` copies are PRESENT only in the donor (true insertions whose
    payload is a copy of the family).
  * reads that consist of the element and little else: `--foreign` genomes are random sequence NOVEL to the host
    carrying the family as a single copy, a TANDEM pair and an INVERTED pair (3366_C's reads were
    `[flank][IS +][IS -]`), read at `--foreign-depth` with the susan read lengths (median 2.4 kb). Every existing
    "other genome" was a point-mutated copy of the whole host, whose reads are anchored in long unique flank.
    Each foreign copy is a random HOST copy mutated by <= `--foreign-div` (0.3 %): 3366_C's foreign reads matched
    host copy 7 at 0.997 while the host's own copies are 0.97-1.0 apart, and `finddel map` keeps only alignments
    at >= 0.98 identity, so copies drawn independently at 1.5 % from the consensus would never reach the BAM.
  * the fragmented assembly, in Finddel's single-contig design: `--fragments F` cuts the host genome into F
    contigs; the reads still come from the INTACT genome (fragmentation is an assembly artefact), but the
    reference Finddel sees (`ref.fa`) is ONE fragment - the one with the most IS copies - so the family's other
    copies sit on sequence Finddel never sees and their reads land on the analysed fragment's copies.

Host layout: `--is-copies` scattered copies (half inverted, >= `--copy-gap` = 15 kb apart) plus one tandem pair
(350 bp spacer) and one inverted pair, as 3366_C has at 251964 / 253754; `--is-len a,b,c` makes SEVERAL families,
each with that layout, and `--normal-events TYPE:SIZE,...` adds ordinary events to the donor (novel insertions
verified absent from the host, deletions of host sequence) at random loci >= `--keep-away` from every copy and every
other event, or fully random with `--keep-away 0` (the stress test, bench/run_stress_cpr.sh, 2026-09-23; truth
family `none`).

The population model (`--cells K`, shuai 2026-09-23: "不同的cell有不同的indel", deletions may overlap): instead of one
donor carrying every event at `--af`, K equal-frequency cell haplotypes; every event is carried by m random cells,
m uniform in [round(lo*K), round(hi*K)] of `--cell-af lo,hi`, so its AF is m / K and differs from event to event
(truth `af` per row, the carrier cells in the `cells` column). Events overlap freely ACROSS cells (two deletions of
different cells, an insertion inside another cell's deleted interval) and never within one cell, where the sequence
would be undefined (`_conflict`, `_assign_cells`); each cell's haplotype is the host with its own events applied
(`cells.fa`). `--depth` is the population's total; reads come from a uniformly chosen cell (`sim<n>_c<k>`). Per-copy divergence from the family consensus is drawn
uniformly in [0, --is-div], so pairwise identity spans 1 - 2*is_div .. 1.0 (0.97-1.0 for the default 0.015, the
range measured on 3366_C).

Outputs (all coordinates 1-based closed, in the analysed fragment's coordinates unless said otherwise):
  ref.fa        the analysed fragment only (what Finddel gets as --ref)
  reads.fq      host reads (reference / donor mixture at --af, tag sim) + foreign reads (tag foreign<g>_)
  truth.tsv     the standard columns (contig start end type size ins_size af seq allele) + family; events on the
                analysed fragment only
  repeats.tsv   add_repeats.py's columns (contig start end length kind family unit copies divergence strand note),
                one row per IS copy on the analysed fragment, kind IS - what bench/evaluate.py reads for in_repeat
  layout.tsv    every IS copy of every sequence (host coordinates for the host, own coordinates for the foreign
                genomes) with orientation, arrangement and polymorphism status
  genome.fa     all host fragments and the foreign genomes, for review only
"""
from __future__ import annotations

import argparse
import os
import random
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from simulate import RC, _novel_seq, mutate_hifi, rand_seq, read_fasta, add_read_model_arg, set_read_model  # noqa: E402
from simulate_repeat_insertions import mutate, write_fasta  # noqa: E402


def rc(s: str) -> str:
    return s.translate(RC)[::-1]


def _spots(n, length, rng, taken, min_gap, edge, span=0):
    """n positions >= min_gap from every taken interval and from each other, `edge` away from the ends."""
    out = []
    guard = 0
    while len(out) < n and guard < 200000:
        guard += 1
        p = rng.randrange(edge, length - edge - span)
        if all(abs(p - q) >= min_gap for q in out) and all(not (a - min_gap <= p + span and p <= b + min_gap) for a, b in taken):
            out.append(p)
    if len(out) < n:
        raise SystemExit(f"cannot place {n} features on {length} bp")
    return sorted(out)


def _longest_free(length, taken, min_gap, edge):
    """The longest span a feature placed by `_spots` (same `taken`, `min_gap`, `edge`) can have."""
    best, cur = 0, edge
    for a, b in sorted(taken) + [(length - edge + min_gap, length)]:
        best = max(best, a - min_gap - cur - 1)
        cur = max(cur, b + min_gap + 1)
    return best


def _insert_many(seq, items):
    """items: [(0-based position, sequence, label)] -> (new sequence, [(1-based start, 1-based end, label)])."""
    out, cur, rows = [], 0, []
    for p, s, label in sorted(items, key=lambda x: x[0]):
        out.append(seq[cur:p]); start = sum(map(len, out)) + 1
        out.append(s); rows.append((start, start + len(s) - 1, label)); cur = p
    out.append(seq[cur:])
    return "".join(out), rows


def build_family_genome(base, families, n_single, rng, div, min_gap=15000, edge=30000, tandem_spacer=350, inv_spacer=(0, 300),
                        sources=None, flanks=None, shared_flank=None):
    """Scattered single copies + one tandem pair + one inverted pair PER FAMILY. `families` = [(name, consensus)];
    with one family the draws are those of the original single-family simulator. Returns (sequence, copies),
    copies = [(start, end, strand, arrangement, divergence, family)] 1-based on the returned sequence. Each copy
    is the family consensus mutated by a divergence drawn in [0, div]; with `sources` ({family: [sequences in
    consensus orientation]}) each copy is instead a random source mutated that way - how a foreign genome's copies
    relate to the host's: the 3366_C reads matched host copy 7 at 0.997 while the host copies are 0.97-1.0 apart.
    With `flanks` ({family: [(left flank, right flank)] parallel to sources, consensus orientation}) and
    `shared_flank` = (lo, hi), every SINGLE copy also carries, on a random side, its source's host flank of a
    uniform lo-hi bp (2678_C 602274: reads of 17406_L share the IS copy and 355 bp beyond it with the host, align
    through the copy and clip in host-unique sequence); the arrangement string records it (`single+Lflank300`)."""
    def draw(fam, cons, flank=False):
        d = rng.uniform(0, div)
        if not sources:
            return mutate(cons, d, rng), d, ""
        k = rng.randrange(len(sources[fam]))          # the same draw as rng.choice
        src, note = sources[fam][k], ""
        if flank and shared_flank and flanks:
            f = rng.randint(*shared_flank); side = rng.choice("LR"); lf, rf = flanks[fam][k]
            src = (lf[-f:] + src) if side == "L" else (src + rf[:f]); note = f"+{side}flank{f}"
        return mutate(src, d, rng), d, note
    items = []
    spans = []
    for fam, cons in families:
        spans += [(len(cons) + 50, "single", fam, cons)] * n_single + [(2 * len(cons) + tandem_spacer, "tandem", fam, cons),
                                                                       (2 * len(cons) + inv_spacer[1], "inverted", fam, cons)]
    pos = _spots(len(spans), len(base), rng, [], min_gap, edge)
    rng.shuffle(spans)
    for p, (span, kind, fam, cons) in zip(pos, spans):
        if kind == "single":
            cp, d, note = draw(fam, cons, flank=True); st = 1 if rng.random() < 0.5 else -1
            items.append((p, cp if st == 1 else rc(cp), ("single" + note, st, d, fam)))
        elif kind == "tandem":
            (a, d1, _), (b, d2, _) = draw(fam, cons), draw(fam, cons); st = 1 if rng.random() < 0.5 else -1
            sp = rand_seq(tandem_spacer, rng=rng)
            block = (a + sp + b) if st == 1 else rc(a + sp + b)
            items.append((p, block, ("tandem", st, (d1, d2), len(a), len(sp), len(b), fam)))
        else:
            (a, d1, _), (b, d2, _) = draw(fam, cons), draw(fam, cons); st = 1 if rng.random() < 0.5 else -1
            sp = rand_seq(rng.randint(*inv_spacer), rng=rng)
            block = a + sp + rc(b)                      # [IS +][spacer][IS -]: the 3366_C read
            items.append((p, block if st == 1 else rc(block), ("inverted", st, (d1, d2), len(a), len(sp), len(b), fam)))
    seq, rows = _insert_many(base, items)
    copies = []
    for start, end, label in rows:
        kind, st, fam = label[0], label[1], label[-1]
        if kind.startswith("single"):
            copies.append((start, end, st, kind, round(label[2], 4), fam))
        else:
            (d1, d2), la, lsp, lb = label[2], label[3], label[4], label[5]
            if kind == "tandem":
                first_strand = second_strand = st
            else:
                first_strand, second_strand = (1, -1) if st == 1 else (-1, 1)
            if st == 1:
                copies.append((start, start + la - 1, first_strand, kind, round(d1, 4), fam))
                copies.append((end - lb + 1, end, second_strand, kind, round(d2, 4), fam))
            else:                                         # the block was reverse complemented: b comes first
                copies.append((start, start + lb - 1, first_strand, kind, round(d2, 4), fam))
                copies.append((end - la + 1, end, second_strand, kind, round(d1, 4), fam))
    return seq, sorted(copies)


def circle_read(circle: str, rl: int, rng) -> str:
    """One read of a circular molecule: a uniform start on the circle, `rl` bases read around it (several times when
    the read is longer than the circle), HiFi errors, a random strand."""
    st = rng.randrange(len(circle))
    mol = circle * (rl // len(circle) + 2)
    r = mutate_hifi(mol[st:st + rl], rng)
    return rc(r) if rng.random() < 0.5 else r


def _parse_events(spec: str) -> list:
    """'INS:3000,DEL:5000' -> [('INS', 3000), ('DEL', 5000)]."""
    out = []
    for item in (spec or "").split(","):
        if not item.strip():
            continue
        t, n = item.split(":")
        t = t.strip().upper()
        if t not in ("INS", "DEL"):
            raise SystemExit(f"--normal-events takes INS and DEL only, not {t}")
        out.append((t, int(n)))
    return out


def apply_edits(seq, deletions, insertions):
    """deletions: [(start, end)] 1-based closed on `seq`; insertions: [(pos, payload)] pos = 1-based base before.
    Returns the edited sequence."""
    ev = sorted([(s - 1, e, "") for s, e in deletions] + [(p, p, pay) for p, pay in insertions])
    out, cur = [], 0
    for a, b, pay in ev:
        out.append(seq[cur:a]); out.append(pay); cur = b
    out.append(seq[cur:])
    return "".join(out)


def _conflict(a, b) -> bool:
    """Two events cannot sit in ONE cell when their intervals overlap: two deletions sharing a base, an insertion
    whose base lies in a deleted interval or at its boundary base (the junction), two insertions at one base.
    Events: (kind, start, end, ...), 1-based closed; an insertion's start = end = the base before it."""
    ka, sa, ea = a[0], a[1], a[2]
    kb, sb, eb = b[0], b[1], b[2]
    if ka == "DEL" and kb == "DEL":
        return not (ea < sb or eb < sa)
    if ka == "INS" and kb == "INS":
        return sa == sb
    (pi, ds, de) = (sa, sb, eb) if ka == "INS" else (sb, sa, ea)
    return ds - 1 <= pi <= de


def _assign_cells(events, K, m_lo, m_hi, rng):
    """The population model: every event is carried by m cells (m uniform in [m_lo, m_hi]) chosen among the cells
    where it conflicts with no event already there, so events overlap freely ACROSS cells and never within one
    (a cell's sequence must be defined). Events are taken in random order. Returns (cells per event, events per
    cell). With 70 events over 10 cells a conflict-free cell always exists; fewer than m is possible and taken."""
    order = list(range(len(events)))
    rng.shuffle(order)
    ev_cells = [None] * len(events)
    cell_events = [[] for _ in range(K)]
    for i in order:
        m = rng.randint(m_lo, m_hi)
        free = [c for c in range(K) if not any(_conflict(events[i], o) for o in cell_events[c])]
        if not free:
            raise SystemExit(f"no cell can carry event {events[i][:3]}: every cell holds an overlapping event")
        chosen = sorted(rng.sample(free, min(m, len(free))))
        ev_cells[i] = chosen
        for c in chosen:
            cell_events[c].append(events[i])
    for c in range(K):     # the guarantee the haplotype rests on
        evs = cell_events[c]
        assert not any(_conflict(x, y) for i, x in enumerate(evs) for y in evs[i + 1:])
    return ev_cells, cell_events


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, help="base contig (the host backbone)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--depth", type=float, default=30, help="host read depth over the whole host genome")
    ap.add_argument("--af", type=float, default=0.5, help="fraction of host reads drawn from the donor (the cells carrying the polymorphic copies)")
    ap.add_argument("--read-lengths", help="empirical read lengths, one per line (susan: median 2.4 kb)")
    ap.add_argument("--seed", type=int, default=1)
    add_read_model_arg(ap)
    ap.add_argument("--is-len", default="1448", help="family consensus length; a comma list makes SEVERAL families, each with --is-copies single copies plus its own tandem and inverted pair (the stress test)")
    ap.add_argument("--is-copies", type=int, default=9, help="scattered single copies in the host PER FAMILY (plus one tandem and one inverted pair per family)")
    ap.add_argument("--copy-gap", type=int, default=15000, help="min distance between the host's IS copies")
    ap.add_argument("--normal-events", default="", help="comma list TYPE:SIZE of ordinary events in the donor besides the IS polymorphisms: INS of novel sequence (verified absent from the host), DEL of host sequence; random loci >= --keep-away from every IS copy and every other event (the stress test)")
    ap.add_argument("--is-div", type=float, default=0.015, help="per-copy divergence from the family consensus, uniform in [0, is_div]")
    ap.add_argument("--is-del", type=int, default=3, help="single copies of the analysed fragment ABSENT in the donor (true deletions)")
    ap.add_argument("--is-ins", type=int, default=2, help="copies PRESENT only in the donor, on the analysed fragment (true insertions)")
    ap.add_argument("--foreign", type=int, default=3, help="foreign genomes carrying the family (single + tandem pair + inverted pair each)")
    ap.add_argument("--foreign-len", type=int, default=150000)
    ap.add_argument("--foreign-depth", type=float, default=20.0, help="read depth of EACH foreign genome (0 = none)")
    ap.add_argument("--foreign-div", type=float, default=0.003, help="a foreign copy is a random HOST copy mutated by <= this (3366_C: the foreign reads matched one host copy at 0.997)")
    ap.add_argument("--fragments", type=int, default=1, help="cut the host genome into this many contigs; Finddel gets the one with the most IS copies")
    ap.add_argument("--keep-away", type=int, default=20000, help="min distance of events and cuts from every IS copy and from each other; 0 = event loci fully random (only an overlap of two events' intervals is excluded)")
    # round 14 (DESIGN.md 2026-09-22): the 2256_C and 4_C mechanisms
    ap.add_argument("--cargo-ins", type=int, default=-1, help="one more donor insertion on the analysed fragment: [IS-][cargo of this many novel bp][IS+] (0 = an inverted pair with a spacer <= 300 bp); -1 = none (2256_C)")
    ap.add_argument("--cargo-foreign", type=int, default=0, help="foreign genomes carrying [IS-][novel cargo 30-50 kb][IS+][1.5 kb][IS+] (arrangement cargo_between_copies), each with its own cargo, at --foreign-depth (2256_C's decoy)")
    ap.add_argument("--analysed", choices=["most", "single"], default="most", help="which fragment Finddel gets: the one with the most IS copies, or the one with the FEWEST (>= 1) so that the family's other copies lie on other contigs (4_C)")
    ap.add_argument("--ins-near-copy", help="comma-separated distances (bp) downstream of the analysed fragment's first single copy where the donor insertions go, instead of random spots (4_C: 10000,30000,100000)")
    ap.add_argument("--del-single-copy", action="store_true", help="the analysed fragment's first single copy is absent in the donor (4_C DEL_194's situation); replaces --is-del")
    # the population model (shuai 2026-09-23, the stress test: "不同的cell有不同的indel", deletions may overlap)
    ap.add_argument("--cells", type=int, default=0, help="K equal-frequency cell haplotypes instead of one donor: every event is carried by a random subset of cells (its AF = cells / K), events overlap freely ACROSS cells and never within one; --depth is the population's total, --af is ignored")
    ap.add_argument("--cell-af", default="0.1,0.3", help="lo,hi: an event is carried by m cells, m uniform in [round(lo*K), round(hi*K)] (at least 1)")
    ap.add_argument("--near-pairs", type=int, default=0, help="cells mode: this many insertion events (IS or ordinary, at random) are re-placed 50-450 bp from another event of the layout, so two junctions lie within one clip cluster's 500 bp, two exact insertions within 200 bp, or an insertion at a deleted copy's end (the 2678_C inconsistent records 580927 / 1020245 / 1094838 / 27406)")
    ap.add_argument("--singletons", type=int, default=0, help="cells mode: this many extra insertions (alternately an IS copy and a novel 300-1500 bp sequence) each carried by exactly ONE read, placed in pairs 100-450 bp apart, half the pairs also 100-450 bp from an existing event; truth.tsv marks them singleton=1 (never counted for recall; a record with >= 2 reads at such a site is manufactured support: 2678_C 485993 / 659523)")
    ap.add_argument("--element-junction-pairs", type=int, default=0, help="cells mode (M145, susan 2256_C REP 451295 / 2678_C 48228 / 543_C 1484906): this many PAIRS of one-read element junctions on the analysed fragment: at X one read leaves the host into the first part of a novel element E, at Y = X + 2-15 kb one read enters the host from E's last part, the two clipped tails overlapping by >= 400 bp inside E; two molecules (E inserted at X and E inserted at Y, each read by ONE read at ONE junction, truth singleton=1); E has --ejp-copies copies on an extra contig element_hub of genome.fa (absent from the analysed fragment), read at --foreign-depth. Any record joining X and Y is false. Needs MAP_GENOME=1 (--ref genome.fa): with the element absent from --ref the overlap is novel sequence and no rule can tell the two molecules apart")
    ap.add_argument("--ejp-copies", type=int, default=3, help="copies of the element on element_hub (--element-junction-pairs)")
    ap.add_argument("--foreign-shared-flank", help="lo,hi: every foreign SINGLE copy carries, on a random side, the host flank of its source copy (uniform lo-hi bp, mutated at --foreign-div): foreign reads then align through the copy into host-unique sequence and clip where the flank ends (2678_C 602274, the 17406_L reads)")
    ap.add_argument("--relative-strains", type=int, default=0, help="relative genomes = the analysed fragment's REFERENCE haplotype with a 2-15 kb piece deleted on EACH side of one kept single copy, reads at --foreign-depth: their alignments hold the copy between two big CIGAR deletions, [unique][copy][unique] in one read (1230_C DEL_1 / DEL_4, M61); truth carries no event there, so any record their reads make is a false positive")
    # the circle set (shuai 2026-09-25: "有些indel sequence，比如prophage，是游离的，可以单独成环，replicate"): elements that
    # are also free circles, read by their own stream of reads that wrap around the circle (bench/run_stress_cpr.sh CIRCLES=1)
    ap.add_argument("--prophages", type=int, default=0, help="cells mode: prophage-like elements at an attB core O taken from the host; half INSERTIONS (absent from the reference, O + body inserted in the carrier cells: hl O body O hr) and half DELETIONS (integrated in the reference as hl O body O hr, O + body excised in the carrier cells); each is also a free circle O + body at a relative copy number from --circle-cn")
    ap.add_argument("--prophage-len", default="10000,50000", help="lo,hi: body length of a prophage-like element")
    ap.add_argument("--att-len", default="10,50", help="lo,hi: length of the att core O (a direct repeat at the two ends of the integrated element; the circle carries one copy)")
    ap.add_argument("--att-list", default="", help="comma list of att core lengths (0 allowed: no core): when given, the prophage elements of each kind form the full cross att x --circle-cn (each cell once per len(att) x len(cn) elements, in a seed-shuffled order) instead of a random --att-len (the prophage set, 2026-10-04: M55 / M56)")
    ap.add_argument("--prophage-kind", choices=("both", "ins", "del"), default="both", help="which prophage-like events --prophages makes: half insertions and half deletions (both), or all insertions / all deletions")
    ap.add_argument("--circle-cn", default="0,0.2,1,3", help="circle read depth relative to --depth, cycled over the prophage insertions and, separately, over the deletions (0 = the element does not circulate: the negative control)")
    ap.add_argument("--circle-only", type=int, default=0, help="cells mode: elements integrated in the reference that circulate (at the largest non-zero --circle-cn values) with no cell carrying the excision; truth type CIRC, no event to recall")
    ap.add_argument("--is-circles", type=int, default=0, help="cells mode: this many IS deletion / insertion events also circulate as a circle of the copy (shorter than most reads, which wrap around it several times)")
    ap.add_argument("--tandem-controls", type=int, default=0, help="cells mode: elements of --tandem-len inserted as a tandem DIMER (hl O X O X O hr) with no circle: the end -> start junction exists in the chromosome only")
    ap.add_argument("--tandem-len", default="1000,3000", help="lo,hi: body length of a tandem control")
    # the structures behind the run2 false circles (2026-09-26, shuai: "把这种复杂的情况加进模拟里面"), each its own stream
    ap.add_argument("--compound-relatives", type=int, default=0, help="cells mode: K relative strains of the host, each = the analysed fragment with 2-4 deletions of 100-500 bp spaced 200-3,000 bp apart (one molecule carrying several operations), read at --compound-depth; truth rows type DEL with column `hap` = the relative's name (susan 258_L DEL_14 / DEL_15 / DEL_18, M78: each operation is a record, the records of one relative must share INFO HAP)")
    ap.add_argument("--compound-depth", type=float, default=3.0, help="read depth of each compound relative (its deletions' AF = this / --depth)")
    ap.add_argument("--foreign-dimers", type=int, default=0, help="cells mode: K non-circulating elements (alternately an IS event and the shortest prophage-like element without a circle) also sit as a head-to-tail DIMER [E][0-50 bp][E] in an extra foreign genome at --foreign-depth (run2 cow_bioreactor_1 270_C / 22_C: IS66 dimers 11-22 bp apart in two other genomes; soil_s1_2 1929_L: a 13 kb element)")
    ap.add_argument("--partial-copy", type=int, default=0, help="cells mode: K prophage-like DELETIONS (alternately without and with a circle) whose host flank after END begins with a copy of the element's first --partial-len bases at 0.2 %% divergence (run2 cow_bioreactor_2 90_C: 1.8 kb at 0.994; soil_s4_1 390_C the mirror; M58: host reads through that copy look like circle reads)")
    ap.add_argument("--partial-len", default="600,1000", help="lo,hi: length of the partial copy after END")
    ap.add_argument("--dup-events", type=int, default=0, help="cells mode: K tandem duplications of a host segment of --dup-len in 1-3 cells (truth type DUP; run2: 6 DUP records flagged CIRCULAR)")
    ap.add_argument("--dup-len", default="2000,15000", help="lo,hi: length of a duplicated segment")
    ap.add_argument("--related-circles", type=int, default=0, help="cells mode: K elements A inserted like --prophages, each with a variant B = A at 3 %% divergence except an identical --related-shared stretch at A's end; A and B both circulate at --related-cn (run2 cow_bioreactor_2 357_L, M57: the walks switched between two phage variants inside the stretch they share)")
    ap.add_argument("--related-len", default="30000,45000", help="lo,hi: body length of a related-circle element A")
    ap.add_argument("--related-shared", default="12000,15000", help="lo,hi: the stretch at the end of A that its variant B carries identically")
    ap.add_argument("--related-att", default="8,20", help="lo,hi: att core of a related-circle element (short: a core >= ~30 bp stops the L walk by M55 before the walks can meet)")
    ap.add_argument("--related-cn", default="0.1,0.3", help="circle depth of A and of B relative to --depth (low: the high-copy brake stays off, as at 357_L)")
    ap.add_argument("--species", default="", help="comma list of divergences: one OTHER SPECIES / STRAIN per value = the analysed host fragment mutated at that rate (80 %% substitutions, 10 %% insertions, 10 %% deletions) carrying its OWN events (--species-events novel insertions + deletions of 300 bp-5 kb, two copies of every IS family at other loci), read at --species-depth and tagged species<g>_ (the foreign-reads set, 2026-10-01: do other species' reads make false positives?); no truth event, so every record built on their reads is a false positive")
    ap.add_argument("--species-depth", type=float, default=10.0, help="read depth of EACH species genome")
    ap.add_argument("--species-events", type=int, default=5, help="novel insertions AND deletions per species genome")
    ap.add_argument("--alt-contig", choices=("bubbles", "whole"), default=None, help="cells mode, one fragment: alternative contigs of the host in genome.fa (no extra reads), the events they carry marked on_alt=1 in truth.tsv. `bubbles`: one contig host_alt_<k> per event of cell 0 = that allele with --alt-flank bp of host on each side, what hifiasm writes for a bubble; `whole`: cell 0's entire haplotype as host_alt (a whole-genome duplicate at zero divergence: every read of the fragment lands on both contigs at MAPQ 0, measured as the extreme, 2026-10-01)")
    ap.add_argument("--alt-flank", type=int, default=10000, help="host flank on each side of a bubble alt contig")
    # the host-block set (2026-10-05; shuai: "插入片段带有宿主自身的片段，这个怎么系统解决？在模拟数据集加上这种模拟，并且放入回归集"):
    # insertions whose insert CARRIES A COPY OF HOST SEQUENCE (a block). The aligner places the block on its source
    # copy and the junction block end -> target reads as a DEL / INV / DUP between two host loci (FP_CATALOG M72,
    # M74-M77; DESIGN.md "Bounded blocks"). Each architecture is a real case's shape; every event is a cell event
    # like the others (its own stream, nothing else moves when the flag is off).
    ap.add_argument("--host-block", type=int, default=0, help="cells mode, one fragment: multiplier of --host-block-spec (0 = none). Truth column arch = hb_<architecture>; per-event table hostblock.tsv")
    ap.add_argument("--host-block-spec", default="copy_paste:4,novel_element_block:4,block_novel:4,element_adjacent_block:4,tandem_dup_extra:3,two_copy_excision:2,deletion_plus_variant:3,inverted:4",
                    help="architecture:count per multiplier. copy_paste = [block] pasted far away (H1, a dispersed duplication); novel_element_block = [800 bp novel][IS copy][block] (H2, the M72S shape, susan 108_C DEL_10); block_novel = [block][novel] (H3, M74's mirror); element_adjacent_block = [a fixed IS copy as it sits][the host right after it] (H4, one-ended transposition: the block's source is adjacent to the element in situ); tandem_dup_extra = [block][novel 300-800] inserted right after the block (H5, 3751_L INS 86130); two_copy_excision = a 1.5 kb two-copy element, copy A integrated in the reference and excised in some cells, copy B in a foreign genome followed by the contig's first 1.4 kb (H6, M76 1798_L); deletion_plus_variant = a real deletion whose carrier cells ALSO carry a long host-copy insertion 0.5-2.5 kb past its far breakpoint, present in further cells too (H7, 2526_L DEL_33: the undecidable control, the deletion must stay); inverted = H2 pasted inverted (H8)")
    ap.add_argument("--host-block-len", default="1000,2000;5000,12000", help="short;long block length ranges lo,hi, alternating within an architecture (a block shorter / longer than most reads)")
    a = ap.parse_args()
    set_read_model(a.read_model)
    spec_divs = [float(x) for x in a.species.split(",") if x.strip()]
    if a.alt_contig is not None and (a.cells <= 0 or a.fragments != 1):
        raise SystemExit("--alt-contig needs --cells and one fragment")

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    name, base = read_fasta(a.ref)
    layout_rng = random.Random(f"isfam-layout-{a.seed}")
    is_lens = [int(x) for x in a.is_len.split(",")]
    # one family per length; the stream key of the single-family case is unchanged (the IS-family grid)
    families = [(f"IS_{n}", rand_seq(n, gc=0.5, rng=random.Random(f"isfam-family-{a.seed}-{n}"))) for n in is_lens]
    fam_seq = dict(families)
    family = families[0][1]            # the cargo arrangement (2256_C) uses the first family

    # ---- host: backbone + the families
    host, copies = build_family_genome(base, families, a.is_copies, layout_rng, a.is_div, min_gap=a.copy_gap)
    # ---- prophage-like elements (the circle set): own streams, so the families' layout above is the seed's as always.
    # attB = a core O of the host at index p. An element integrated there reads hl O body O hr, the circle is O + body
    # (attP carries one core), the excision leaves hl O hr. Elements of the reference (deletions, circle-only) are
    # integrated into the host here, which shifts every later coordinate; insertions and tandem controls only get
    # their site. Loci >= 10 kb from every IS copy and from each other.
    ph = []
    hb6 = []                        # --host-block two_copy_excision elements (integrated in the reference below)
    hb_spec = {k: int(v) * a.host_block for k, v in (x.split(":") for x in a.host_block_spec.split(",") if x.strip())} if a.host_block else {}
    new_arch = a.foreign_dimers or a.partial_copy or a.dup_events or a.related_circles or a.host_block
    if a.prophages or a.circle_only or a.tandem_controls or a.is_circles or new_arch:
        if a.cells <= 0 or a.fragments != 1:
            raise SystemExit("--prophages / --circle-only / --is-circles / --tandem-controls / --foreign-dimers / --partial-copy / "
                             "--dup-events / --related-circles need --cells and one fragment")
    if a.prophages or a.circle_only or a.tandem_controls or a.related_circles or hb_spec.get("two_copy_excision", 0):
        import mappy
        prng = random.Random(f"isfam-prophage-{a.seed}")
        pidx = mappy.Aligner(seq=host, preset="asm20")
        n_ins = {"both": (a.prophages + 1) // 2, "ins": a.prophages, "del": 0}[a.prophage_kind]
        kinds = (["pins"] * n_ins + ["pdel"] * (a.prophages - n_ins) + ["conly"] * a.circle_only
                 + ["tandem"] * a.tandem_controls)
        prng.shuffle(kinds)
        locs = _spots(len(kinds), len(host), prng, [(s_, e_) for s_, e_, *_ in copies], 10000, 20000)
        # related-circle elements come last, loci and all from their own stream, so the elements above are the
        # seed's as before
        rel_rng = random.Random(f"isfam-related-{a.seed}")
        if a.related_circles:
            locs = locs + _spots(a.related_circles, len(host), rel_rng, [(s_, e_) for s_, e_, *_ in copies] + [(q, q) for q in locs], 10000, 20000)
            kinds = kinds + ["related"] * a.related_circles
        cn_all = [float(x) for x in a.circle_cn.split(",")]
        cn_pos = sorted({x for x in cn_all if x > 0}, reverse=True) or [1.0]
        (plo, phi), (alo, ahi), (tlo, thi) = ([int(x) for x in v.split(",")] for v in (a.prophage_len, a.att_len, a.tandem_len))
        (rlo, rhi), (slo, shi), (ralo, rahi) = ([int(x) for x in v.split(",")] for v in (a.related_len, a.related_shared, a.related_att))
        rel_cn = [float(x) for x in a.related_cn.split(",")]
        att_list = [int(x) for x in a.att_list.split(",") if x.strip()]
        # the att x cn cross, cell order shuffled by its own stream so that core length and copy number do not run
        # along the contig with the (sorted) loci; element i of a kind takes cell grid[i] (cycled)
        grid = [(att_list[j // len(cn_all)], cn_all[j % len(cn_all)]) for j in range(len(att_list) * len(cn_all))]
        random.Random(f"isfam-attgrid-{a.seed}").shuffle(grid)
        seen = {}
        for p, k in zip(locs, kinds):
            i = seen.get(k, 0); seen[k] = i + 1
            if k == "related":
                # A = O + body inserted in cells like a prophage; its variant B shares A's last `shared` bases exactly
                # and differs by 3 % everywhere else; both circulate (B's circle reads have no locus in the host)
                att = rel_rng.randint(ralo, rahi)
                body = _novel_seq(rel_rng.randint(rlo, rhi), rel_rng, pidx, f"related body at {p}")
                sh = min(rel_rng.randint(slo, shi), len(body) - 1000)
                body_b = mutate(body[:-sh], 0.03, rel_rng) + body[-sh:]
                ph.append(dict(kind=k, p=p, core=host[p:p + att], body=body, cn=rel_cn[(2 * i) % len(rel_cn)],
                               body_b=body_b, cn_b=rel_cn[(2 * i + 1) % len(rel_cn)], shared=sh))
                continue
            att = grid[i % len(grid)][0] if att_list and k in ("pins", "pdel") else prng.randint(alo, ahi)
            body = _novel_seq(prng.randint(tlo, thi) if k == "tandem" else prng.randint(plo, phi), prng, pidx, f"{k} body at {p}")
            cn = 0.0 if k == "tandem" else (cn_pos[i % len(cn_pos)] if k == "conly" else cn_all[i % len(cn_all)])
            if att_list and k in ("pins", "pdel"):
                cn = grid[i % len(grid)][1]
            ph.append(dict(kind=k, p=p, core=host[p:p + att], body=body, cn=cn))
        # --partial-copy (M58): the host flank after END of some deletions begins with a copy of the element's start,
        # 0.2 % diverged, 600-1000 bp: hl O body [copy] O hr in the reference, the excision leaves hl [copy] O hr.
        # Alternately an element without a circle (every flag is false) and one with a circle (still to be found)
        if a.partial_copy:
            pc_rng = random.Random(f"isfam-pcopy-{a.seed}")
            (qlo, qhi) = (int(x) for x in a.partial_len.split(","))
            pdel0 = [x for x in ph if x["kind"] == "pdel" and x["cn"] == 0]
            pdel1 = [x for x in ph if x["kind"] == "pdel" and x["cn"] > 0]
            for j in range(a.partial_copy):
                pool_ = pdel0 if j % 2 == 0 else pdel1
                if not pool_:
                    continue
                x = pool_.pop(0)
                el = x["core"] + x["body"]
                x["pcopy"] = mutate(el[:pc_rng.randint(qlo, qhi)], 0.002, pc_rng)
        # --host-block two_copy_excision (H6, M76 1798_L): a 1.5 kb element of its own, copy A integrated in the
        # reference here (excised in some cells below), copy B in a foreign genome right before a copy of the
        # contig's first 1.4 kb; its own stream, loci >= 10 kb from every copy and element
        if hb_spec.get("two_copy_excision", 0):
            h6rng = random.Random(f"isfam-hostblock6-{a.seed}")
            locs6 = _spots(hb_spec["two_copy_excision"], len(host), h6rng, [(s_, e_) for s_, e_, *_ in copies] + [(q, q) for q in locs], 10000, 20000)
            for p in locs6:
                hb6.append(dict(p=p, body=_novel_seq(1500, h6rng, pidx, f"two-copy element at {p}"), rng=h6rng))
        integ = ([(x["p"], x["core"] + x["body"] + x.get("pcopy", ""), j) for j, x in enumerate(ph) if x["kind"] in ("pdel", "conly")]
                 + [(x["p"], x["body"], ("hb6", j)) for j, x in enumerate(hb6)])
        added = sorted((p, len(el)) for p, el, _ in integ)

        def shifted(q0):          # 0-based host index -> index after the integrations (no locus lies inside a copy)
            return q0 + sum(n_ for p_, n_ in added if p_ < q0)
        host, rows_ = _insert_many(host, integ)
        for st_, en_, j in rows_:
            if isinstance(j, tuple):
                hb6[j[1]]["s"], hb6[j[1]]["e"] = st_, en_                        # 1-based copy A in the new host
                continue
            ph[j]["s"], ph[j]["e"] = st_, en_ - len(ph[j].get("pcopy", ""))     # 1-based O + body in the new host
        for x in ph:
            if x["kind"] in ("pins", "tandem", "related"):
                x["pos"] = shifted(x["p"])                          # 1-based base before O
        copies = sorted((shifted(s_ - 1) + 1, shifted(s_ - 1) + 1 + (e_ - s_), *rest) for s_, e_, *rest in copies)
    L = len(host)
    taken = [(s, e) for s, e, *_ in copies]

    # ---- fragments: cuts away from every copy; the analysed fragment is the one with the most copies
    cuts = []
    if a.fragments > 1:
        step = L // a.fragments
        for k in range(1, a.fragments):
            c = k * step
            for _ in range(10000):
                if all(not (s - a.keep_away <= c <= e + a.keep_away) for s, e in taken):
                    break
                c += 997
            cuts.append(c)
    if a.analysed == "single":
        # 4_C: the analysed fragment holds exactly ONE copy of the family - the single copy with the longest run of
        # copy-free sequence downstream, cut 30 kb before it and `keep_away` before the next copy; the family's
        # other copies stay on the other fragments (and the foreign genomes), so `_block_is_repeat` on the analysed
        # contig is false and the copy is placed at MAPQ 60
        starts = sorted(s for s, *_ in copies)
        best = None
        for s, e, st, kind, d, _fam in copies:
            if kind != "single":
                continue
            nxt = min((x for x in starts if x > e), default=L)
            if best is None or nxt - e > best[0]:
                best = (nxt - e, s, e, nxt)
        _, s1, e1, nxt = best
        cuts = sorted({max(1, s1 - 30000), min(L - 1, nxt - a.keep_away)})
    bounds = [0] + cuts + [L]
    frags = [(bounds[i], bounds[i + 1]) for i in range(len(bounds) - 1)]
    n_in = [sum(1 for s, e, *_ in copies if lo < s <= hi) for lo, hi in frags]
    if a.analysed == "single":
        k_an = next(i for i, (lo, hi) in enumerate(frags) if lo < s1 <= hi)
    else:
        k_an = max(range(len(frags)), key=lambda i: (n_in[i], -i))
    lo, hi = frags[k_an]
    frag_name = f"host_f{k_an + 1}of{len(frags)}"
    in_frag = [c for c in copies if lo < c[0] <= hi]

    # ---- polymorphic copies: deletions among the analysed fragment's single copies, insertions elsewhere on it
    singles = [c for c in in_frag if c[3] == "single"]
    first_single = min(singles, key=lambda c: c[0]) if singles else None
    layout_rng.shuffle(singles)
    dels = sorted(singles[:a.is_del], key=lambda c: c[0])
    if a.del_single_copy:
        dels = [first_single] if first_single else []
    if len(dels) < a.is_del:
        print(f"only {len(dels)} single copies on the analysed fragment: {len(dels)} deletions instead of {a.is_del}")
    # --keep-away 0 (shuai 2026-09-23, the stress test: "完全随机"): event loci are uniform over the fragment, may touch
    # each other, fall inside a fixed IS copy or delete one; only what makes the donor undefined is excluded (two
    # events whose intervals overlap: an insertion inside a deleted interval, two deletions of one base, two
    # insertions at one base). With keep_away > 0 the layout is the original one (events keep_away from every copy).
    gap = max(a.keep_away, 1)
    edge = a.keep_away if a.keep_away > 0 else 100
    ins_edge = 30000 if a.keep_away > 0 else edge
    avoid = ([(s, e) for s, e, *_ in copies] if a.keep_away > 0 else [(s, e) for s, e, *_ in dels]) + [(c, c) for c in cuts]
    if a.cells > 0:
        # cells mode: an event's locus is uniform over the fragment; two events may overlap (they go to different
        # cells), so nothing is excluded here except the same insertion base twice (`gap` = 1 on `ins_pos` below)
        avoid = [(c, c) for c in cuts]
    ins_pos = _spots(a.is_ins, L, layout_rng, avoid, gap, ins_edge) if a.is_ins else []
    ins_pos = [p for p in ins_pos if lo + edge < p < hi - edge]
    guard = 0
    while len(ins_pos) < a.is_ins and guard < 100:
        guard += 1
        p = _spots(1, hi - lo, layout_rng, [(s - lo, e - lo) for s, e in avoid] + [(q - lo, q - lo) for q in ins_pos], gap, edge)[0] + lo
        ins_pos.append(p)
    if a.ins_near_copy and first_single:
        # 4_C: the insertions at fixed distances downstream of the analysed fragment's first single copy
        ins_pos = [first_single[1] + int(d) for d in a.ins_near_copy.split(",")]
        ins_pos = [p for p in ins_pos if p < hi - 1000]
    # the inserted copy's family: a random one when there are several (no extra draw with one family)
    ins_fam = [layout_rng.choice(families)[0] if len(families) > 1 else families[0][0] for _ in ins_pos]
    ins_pay = [mutate(fam_seq[f], layout_rng.uniform(0, a.is_div), layout_rng) for f in ins_fam]
    ins_pay = [p if layout_rng.random() < 0.5 else rc(p) for p in ins_pay]
    ins_kind = ["single"] * len(ins_pos)
    if a.cargo_ins >= 0:
        # 2256_C: [IS-][cargo][IS+] inserted in the donor; cargo 0 = an inverted pair with a short spacer
        p = _spots(1, hi - lo, layout_rng, [(s - lo, e - lo) for s, e in avoid] + [(q - lo, q - lo) for q in ins_pos], gap, edge)[0] + lo
        e1, e2 = mutate(family, layout_rng.uniform(0, a.is_div), layout_rng), mutate(family, layout_rng.uniform(0, a.is_div), layout_rng)
        mid = rand_seq(a.cargo_ins, gc=0.5, rng=layout_rng) if a.cargo_ins > 0 else rand_seq(layout_rng.randint(0, 300), rng=layout_rng)
        ins_pos.append(p); ins_pay.append(rc(e1) + mid + e2); ins_kind.append("cargo_between_copies"); ins_fam.append(families[0][0])
    # ---- ordinary events (the stress test): novel insertions and deletions of host sequence at random loci,
    # >= keep_away from every IS copy, every IS polymorphism and each other; a deletion never touches a copy
    normal_ins, normal_del = [], []              # [(pos, payload)], [(start, end)] on the host
    normal = _parse_events(a.normal_events)
    if normal:
        import mappy
        host_idx = mappy.Aligner(seq=host, preset="asm20")
        busy = [(s, e) for s, e in avoid] + [(q, q) for q in ins_pos]
        for t, size in normal:
            span = size if t == "DEL" else 0
            taken = [(s - lo, e - lo) for s, e in busy]
            if a.cells > 0:
                # a deletion may overlap anything (another cell carries the other event); an insertion only avoids
                # the exact base of another insertion
                taken = [] if t == "DEL" else [(q - lo, q - lo) for q, r in busy if q == r and q not in {c for c in cuts}]
            p = _spots(1, hi - lo, layout_rng, taken, gap, edge, span=span)[0] + lo
            if t == "DEL":
                normal_del.append((p + 1, p + size)); busy.append((p + 1, p + size))
            else:
                normal_ins.append((p, _novel_seq(size, layout_rng, host_idx, f"INS {size} at {p - lo}"))); busy.append((p, p))
    # ---- --near-pairs: insertion events re-placed 50-450 bp from another event (its own stream; the layout above is
    # untouched when off). The base of another insertion is excluded (the cell's sequence would be undefined);
    # everything else, a deletion's boundary or interior, a fixed copy, is allowed and the cells sort it out.
    near_of = {}
    if a.near_pairs > 0 and a.cells > 0:
        nrng = random.Random(f"isfam-near-{a.seed}")
        movable = [("is", i) for i in range(len(ins_pos))] + [("normal", i) for i in range(len(normal_ins))]
        nrng.shuffle(movable)
        for kind, i in movable[:a.near_pairs]:
            own = ins_pos[i] if kind == "is" else normal_ins[i][0]
            anchors = ([(s, e) for s, e, *_ in dels] + normal_del + [(p, p) for p in ins_pos if p != own]
                       + [(p, p) for p, _ in normal_ins if p != own])
            for _ in range(1000):
                s, e = nrng.choice(anchors); d = nrng.randint(50, 450) * nrng.choice((-1, 1)); q = (s if d < 0 else e) + d
                if lo + edge < q < hi - edge and q not in {p for p in ins_pos} | {p for p, _ in normal_ins}:
                    break
            else:
                continue
            if kind == "is":
                ins_pos[i] = q
            else:
                normal_ins[i] = (q, normal_ins[i][1])
            near_of[q] = s if d < 0 else e
    # ---- every event as (kind, start, end, payload, family, source): the donor (one haplotype) or the cells
    events = ([("DEL", s, e, "", fam, "is_del") for s, e, st, kind, d, fam in dels]
              + [("INS", p, p, pay, fam, kind) for p, pay, kind, fam in zip(ins_pos, ins_pay, ins_kind, ins_fam)]
              + [("DEL", s, e, "", "none", "ordinary_deletion") for s, e in normal_del]
              + [("INS", p, p, pay, "none", "ordinary_insertion") for p, pay in normal_ins])
    # prophage-like elements: insertions of O + body after the base before O, excisions of O + body, tandem dimers
    for x in ph:
        if x["kind"] == "pins":
            x["key"] = ("INS", x["pos"], x["pos"]); events.append(("INS", x["pos"], x["pos"], x["core"] + x["body"], "none", "prophage_insertion"))
        elif x["kind"] == "related":
            x["key"] = ("INS", x["pos"], x["pos"]); events.append(("INS", x["pos"], x["pos"], x["core"] + x["body"], "none", "related_circle_insertion"))
        elif x["kind"] == "pdel":
            x["key"] = ("DEL", x["s"], x["e"]); events.append(("DEL", x["s"], x["e"], "", "none", "prophage_deletion"))
        elif x["kind"] == "tandem":
            x["key"] = ("INS", x["pos"], x["pos"]); events.append(("INS", x["pos"], x["pos"], (x["core"] + x["body"]) * 2, "none", "tandem_control"))
        else:
            x["key"] = ("CIRC", x["s"], x["e"])
    # --dup-events: a tandem duplication of a host segment [s, e] in 1-3 cells = the segment inserted again right
    # after its end (hl S S hr); truth type DUP. Loci >= 5 kb from every IS copy and every element above
    dup_of = {}                     # end -> start of each duplicated segment (the event is written as INS at end)
    if a.dup_events:
        drng = random.Random(f"isfam-dup-{a.seed}")
        dlo, dhi = (int(x) for x in a.dup_len.split(","))
        busy = [(s_ - lo, e_ - lo) for s_, e_, *_ in copies if lo < s_ <= hi]
        busy += [(x["s"] - lo, x["e"] - lo) if "s" in x else (x["pos"] - lo, x["pos"] - lo) for x in ph]
        for _ in range(a.dup_events):
            n_ = drng.randint(dlo, dhi)
            # a host crowded by the other structures may have no free stretch that long left (seed 2 with every
            # structure on): the length is then drawn again from what the longest free stretch allows, 1 kb of play
            # kept so that rejection sampling finds a position
            room = _longest_free(hi - lo, busy, 5000, 20000) - 1000
            if n_ > room:
                if room < dlo:
                    raise SystemExit(f"no room for a {dlo} bp duplication")
                n_ = drng.randint(dlo, room)
            q = _spots(1, hi - lo, drng, busy, 5000, 20000, span=n_)[0]
            s_, e_ = q + 1 + lo, q + n_ + lo
            dup_of[e_] = s_; busy.append((q + 1, q + n_))
            events.append(("INS", e_, e_, host[s_ - 1:e_], "none", "tandem_duplication"))
    # ---- --host-block (2026-10-05, the host-block set; FP_CATALOG M72 / M74-M77): insertions whose insert carries
    # a copy of host sequence. Own stream; block sources and target sites >= 5 kb from every IS copy, element and
    # event, a target >= 20 kb from its block. hb_rows feeds hostblock.tsv, hb_arch the truth column `arch`,
    # hb_pairs the (deletion, variant) pairs whose cells are tied below.
    hb_rows, hb_arch, hb_pairs, hb_foreign = [], {}, [], []
    if hb_spec:
        import mappy
        hrng = random.Random(f"isfam-hostblock-{a.seed}")
        hidx = mappy.Aligner(seq=host, preset="asm20")
        (sl, sh), (ll, lh) = ([int(v) for v in part.split(",")] for part in a.host_block_len.split(";"))
        busy = [(s_ - lo, e_ - lo) for s_, e_, *_ in copies if lo < s_ <= hi]
        busy += [(x["s"] - lo, x["e"] - lo) if "s" in x else (x["pos"] - lo, x["pos"] - lo) for x in ph]
        busy += [(s_ - lo, e_ - lo) for _, s_, e_, *_ in events]
        busy += [(x["s"] - lo, x["e"] - lo) for x in hb6]

        GAP, EDGE = 2000, 10000          # from every busy interval / the fragment ends (a 1 Mb host crowded by 54 copies + 70 events)

        def fit(n_):
            """A length the host still has room for: the longest free stretch, 1 kb of play kept (dup-events' rule)."""
            room = _longest_free(hi - lo, busy, GAP, EDGE) - 1000
            if room < 500:
                raise SystemExit(f"--host-block: no free stretch left (longest {room} bp)")
            return min(n_, room)

        def free(span, away=None):
            """A free stretch of `span` bp (0 = a site): returns the 1-based base before it (span 0) or its 1-based
            start; `away` = (s, e) the stretch must lie >= 20 kb from."""
            for _ in range(200):
                q = _spots(1, hi - lo, hrng, busy, GAP, EDGE, span=span)[0]
                if away is None or q + lo + span < away[0] - 20000 or q + lo > away[1] + 20000:
                    break
            busy.append((q, q + span))
            return q + lo if span == 0 else q + 1 + lo

        def block(short):
            n_ = fit(hrng.randint(sl, sh) if short else hrng.randint(ll, lh))
            s_ = free(n_)
            return s_, s_ + n_ - 1

        def el_copy():
            fam_ = hrng.choice(families)[0]
            return mutate(fam_seq[fam_], hrng.uniform(0, a.is_div), hrng)

        def add(arch, kind, pos, end, pay, src, bs, be, strand="+", extra=""):
            key = (kind, pos, end)
            hb_arch[key] = f"hb_{arch}"
            events.append((kind, pos, end, pay, "none", src))
            hb_rows.append(dict(arch=arch, event=len(events) - 1, type=kind, pos=pos, end=end, size=len(pay) if kind == "INS" else end - pos + 1,
                                block_start=bs, block_end=be, block_len=(be - bs + 1) if bs else 0, strand=strand, extra=extra))
            return len(events) - 1

        order = ["copy_paste", "novel_element_block", "block_novel", "element_adjacent_block", "tandem_dup_extra",
                 "two_copy_excision", "deletion_plus_variant", "inverted"]
        fixed_singles = [c for c in singles if c not in dels]
        hrng.shuffle(fixed_singles)
        for arch in order:
            for i in range(hb_spec.get(arch, 0)):
                short = i % 2 == 0
                if arch in ("copy_paste", "novel_element_block", "block_novel", "inverted"):
                    bs, be = block(short)
                    blk = host[bs - 1:be]
                    pos = free(0, away=(bs, be))
                    if arch == "copy_paste":
                        pay, extra = blk, "block"
                    elif arch == "novel_element_block":
                        nov, el = _novel_seq(800, hrng, hidx, f"host-block novel at {pos - lo}"), el_copy()
                        pay, extra = nov + el + blk, f"novel{len(nov)}+element{len(el)}+block"
                    elif arch == "block_novel":
                        nov = _novel_seq(hrng.randint(800, 2000), hrng, hidx, f"host-block novel at {pos - lo}")
                        pay, extra = blk + nov, f"block+novel{len(nov)}"
                    else:
                        nov, el = _novel_seq(800, hrng, hidx, f"host-block novel at {pos - lo}"), el_copy()
                        pay, extra = rc(nov + el + blk), f"rc(novel{len(nov)}+element{len(el)}+block)"
                    add(arch, "INS", pos, pos, pay, f"hostblock_{arch}", bs, be, "-" if arch == "inverted" else "+", extra)
                elif arch == "element_adjacent_block":
                    # the block is the host right after a fixed single copy; the insert = that copy as it sits + the block
                    n_ = fit(hrng.randint(sl, sh) if short else hrng.randint(ll, lh))
                    while fixed_singles:
                        c = fixed_singles.pop()
                        cs, ce = c[0], c[1]
                        if ce + n_ + GAP < hi and not any(x - GAP <= ce + n_ - lo and ce + 1 - lo <= y + GAP for x, y in busy if (x, y) != (cs - lo, ce - lo)):
                            break
                    else:
                        raise SystemExit("--host-block: no fixed single copy with a free stretch after it")
                    bs, be = ce + 1, ce + n_
                    busy.append((bs - lo, be - lo))
                    pos = free(0, away=(cs, be))
                    add(arch, "INS", pos, pos, host[cs - 1:ce] + host[bs - 1:be], f"hostblock_{arch}", bs, be, "+",
                        f"copy{cs - lo}-{ce - lo}+block")
                elif arch == "tandem_dup_extra":
                    bs, be = block(True)
                    nov = _novel_seq(hrng.randint(300, 800), hrng, hidx, f"host-block extra at {be - lo}")
                    add(arch, "INS", be, be, host[bs - 1:be] + nov, f"hostblock_{arch}", bs, be, "+", f"block+novel{len(nov)}")
                elif arch == "two_copy_excision":
                    if i >= len(hb6):
                        continue
                    x = hb6[i]
                    add(arch, "DEL", x["s"], x["e"], "", f"hostblock_{arch}", x["s"], x["e"], "+", "copy_A_excised")
                    fb = rand_seq(60000, gc=0.5, rng=x["rng"])
                    head_ = host[lo:lo + 1400]
                    hb_foreign.append((f"hbforeign{i + 1}", fb[:30000] + mutate(x["body"], 0.002, x["rng"]) + head_ + fb[30000:],
                                       [(30001, 30000 + len(x["body"]), 1, "two_copy_element_B", 0.002, "none")]))
                else:   # deletion_plus_variant (H7): DEL [d1, d2] + a long host-copy insertion at d2 + off in the SAME cells (and more)
                    off = hrng.randint(500, 2500)
                    size = max(2000, fit(hrng.randint(5000, 20000) + off + 1) - off - 1)
                    d1 = free(size + off + 1)
                    d2 = d1 + size - 1
                    xs, xe = block(False)
                    i_del = add(arch, "DEL", d1, d2, "", f"hostblock_{arch}", d2 + 1, d2 + off, "+", f"variant_at_{d2 + off - lo}")
                    i_x = add(arch + "_copy", "INS", d2 + off, d2 + off, host[xs - 1:xe], f"hostblock_{arch}_copy", xs, xe, "+",
                              f"with_deletion_{d1 - lo}-{d2 - lo}")
                    hb_pairs.append((i_del, i_x))
    if a.cells > 0:
        lo_af, hi_af = (float(x) for x in a.cell_af.split(","))
        m_lo, m_hi = max(1, round(lo_af * a.cells)), max(1, round(hi_af * a.cells))
        ev_cells, cell_events = _assign_cells(events, a.cells, m_lo, m_hi, layout_rng)
        for i_del, i_x in hb_pairs:          # H7: every cell carrying the deletion also carries the variant beside it
            for c in ev_cells[i_del]:
                if c not in ev_cells[i_x] and not any(_conflict(events[i_x], o) for o in cell_events[c]):
                    ev_cells[i_x] = sorted(ev_cells[i_x] + [c]); cell_events[c].append(events[i_x])
        cell_seq = [apply_edits(host, [(s, e) for k, s, e, *_ in cell_events[c] if k == "DEL"],
                                [(s, pay) for k, s, e, pay, *_ in cell_events[c] if k == "INS"]) for c in range(a.cells)]
        donor = None
    else:
        ev_cells, cell_events, cell_seq = None, None, None
        donor = apply_edits(host, [(s, e) for s, e, *_ in dels] + normal_del, list(zip(ins_pos, ins_pay)) + normal_ins)
    # ---- --singletons: insertions carried by ONE read each (its own streams), in pairs 100-450 bp apart, half the
    # pairs beside an existing event; alternately an IS copy and a novel sequence. They are no cell's event: a
    # haplotype per singleton exists only for its read (2678_C 485993: two single reads 402 bp apart became a
    # 2-read record)
    singletons = []                 # [(pos = base before, payload, family)]
    if a.singletons > 0 and a.cells > 0:
        import mappy
        srng = random.Random(f"isfam-singleton-{a.seed}")
        sidx = mappy.Aligner(seq=host, preset="asm20")
        ev_pts = [s for k, s, e, *_ in events] + [e for k, s, e, *_ in events]
        for i in range(a.singletons):
            if i % 2 == 0:
                if (i // 2) % 2 == 0 and ev_pts:
                    q = srng.choice(ev_pts) + srng.randint(100, 450) * srng.choice((-1, 1))
                else:
                    q = srng.randrange(lo + edge, hi - edge)
            else:
                q = singletons[-1][0] + srng.randint(100, 450) * srng.choice((-1, 1))
            q = min(max(q, lo + edge), hi - edge)
            if i % 2 == 0:
                fam = srng.choice(families)[0]
                pay = mutate(fam_seq[fam], srng.uniform(0, a.is_div), srng); pay = pay if srng.random() < 0.5 else rc(pay)
            else:
                fam = "none"; pay = _novel_seq(srng.randint(300, 1500), srng, sidx, f"singleton {i + 1} at {q - lo}")
            singletons.append((q, pay, fam))

    # ---- --element-junction-pairs (M145): two molecules carrying one element E at X and at Y, each read by ONE read at
    # ONE junction (R at X: [host..X][E start]; L at Y: [E end][Y+1..host]); E lives on its own contig of genome.fa
    ejp, hub = [], None                   # ejp: [(X, Y, E, R read sequence, L read sequence)]; hub: (name, seq)
    if a.element_junction_pairs > 0 and a.cells == 0:
        sys.exit("--element-junction-pairs needs --cells > 0")
    if a.element_junction_pairs > 0 and a.cells > 0:
        import mappy
        erng = random.Random(f"isfam-ejp-{a.seed}")
        eidx = mappy.Aligner(seq=host, preset="asm20")
        elem = _novel_seq(erng.randint(1200, 2400), erng, eidx, "element_junction_pairs element")
        hb = rand_seq(60000, gc=0.5, rng=erng)
        for k in range(a.ejp_copies):
            at = 8000 + k * (50000 // max(a.ejp_copies, 1))
            hb = hb[:at] + mutate(elem, erng.uniform(0, a.is_div), erng) + hb[at:]
        hub = ("element_hub", hb)
        busy = [s for k, s, e, *_ in events] + [e for k, s, e, *_ in events] + [q for q, *_ in singletons]
        E = len(elem)
        for i in range(a.element_junction_pairs):
            for _ in range(1000):
                X = erng.randrange(lo + max(edge, 5000), hi - max(edge, 5000) - 16000)
                Y = X + erng.randint(2000, 15000)
                if all(abs(X - b) > 3000 and abs(Y - b) > 3000 for b in busy):
                    break
            else:
                sys.exit(f"--element-junction-pairs: no free place for pair {i + 1}")
            busy += [X, Y]
            a_el = erng.randint(E // 2 + 250, E - 150); b_el = erng.randint(E // 2 + 250, E - 150)
            r_read = host[X - erng.randint(800, 2000):X] + elem[:a_el]          # host[:X] = bases 1..X, E after base X
            l_read = elem[E - b_el:] + host[Y:Y + erng.randint(800, 2000)]      # E before base Y + 1
            ejp.append((X, Y, elem, r_read, l_read))
    # ---- foreign genomes: novel backbone + single, tandem pair, inverted pair
    foreign = []
    host_copies = {fam: [] for fam, _ in families}                    # consensus orientation, per family
    host_flanks = {fam: [] for fam, _ in families}                    # (left, right) of each copy, consensus orientation
    shared_flank = tuple(int(x) for x in a.foreign_shared_flank.split(",")) if a.foreign_shared_flank else None
    FL = shared_flank[1] if shared_flank else 0
    for s, e, st, kind, d, fam in copies:
        cp, lf, rf = host[s - 1:e], host[max(0, s - 1 - FL):s - 1], host[e:e + FL]
        if st == -1:
            cp, lf, rf = rc(cp), rc(rf), rc(lf)
        host_copies[fam].append(cp); host_flanks[fam].append((lf, rf))
    for g in range(a.foreign):
        frng = random.Random(f"isfam-foreign-{a.seed}-{g}")
        fb = rand_seq(a.foreign_len, gc=0.5, rng=frng)
        # 3 arrangements per family; several families need a closer spacing on a 150 kb genome (one family: 15 kb as before)
        gap = min(15000, (a.foreign_len - 20000) // (3 * len(families) + 1) // 2)
        fseq, fcopies = build_family_genome(fb, families, 1, frng, a.foreign_div, min_gap=gap, edge=10000,
                                            tandem_spacer=frng.randint(0, 500), sources=host_copies,
                                            flanks=host_flanks, shared_flank=shared_flank)
        foreign.append((f"foreign{g + 1}", fseq, fcopies))
    for g in range(a.cargo_foreign):
        # 2256_C's decoy: a foreign genome carrying [IS-][cargo 30-50 kb][IS+][1.5 kb][IS+], its own novel cargo
        frng = random.Random(f"isfam-cargo-foreign-{a.seed}-{g}")
        fb = rand_seq(a.foreign_len, gc=0.5, rng=frng)
        e1, e2, e3 = (mutate(frng.choice(host_copies[families[0][0]]), frng.uniform(0, a.foreign_div), frng) for _ in range(3))
        cargo = rand_seq(frng.randint(30000, 50000), gc=0.5, rng=frng); sp = rand_seq(1500, rng=frng)
        block = rc(e1) + cargo + e2 + sp + e3
        p = _spots(1, len(fb), frng, [], 15000, 10000)[0]
        fseq, rows = _insert_many(fb, [(p, block, "cargo_between_copies")])
        start = rows[0][0]
        fcopies = [(start, start + len(e1) - 1, -1, "cargo_between_copies", 0.0),
                   (start + len(e1) + len(cargo), start + len(e1) + len(cargo) + len(e2) - 1, 1, "cargo_between_copies", 0.0),
                   (start + len(block) - len(e3), start + len(block) - 1, 1, "cargo_between_copies", 0.0)]
        foreign.append((f"cargoforeign{g + 1}", fseq, fcopies))

    foreign += hb_foreign
    # ---- the circles: [(molecule, relative copy number, truth key)]; an IS circle is its copy as it sits in the
    # reference (deletion) or as inserted (insertion)
    circles = [(x["core"] + x["body"], x["cn"], x["key"]) for x in ph if x["cn"] > 0]
    if a.is_circles:
        crng = random.Random(f"isfam-iscircles-{a.seed}")
        cn_pos = sorted({float(x) for x in a.circle_cn.split(",") if float(x) > 0}, reverse=True) or [1.0]
        is_evs = [i for i, ev in enumerate(events) if ev[5] in ("is_del", "single")]
        for j, i in enumerate(sorted(crng.sample(is_evs, min(a.is_circles, len(is_evs))))):
            k, s_, e_, pay, fam, src = events[i]
            circles.append((host[s_ - 1:e_] if k == "DEL" else pay, cn_pos[j % len(cn_pos)], (k, s_, e_)))
    # a related-circle element's variant B circulates too; its key names no truth event (B has no locus)
    circles += [(x["core"] + x["body_b"], x["cn_b"], ("RELATED_B", x["pos"], x["pos"])) for x in ph if x["kind"] == "related"]
    circle_of = {key: cn for _, cn, key in circles}
    att_of = {x["key"]: len(x["core"]) for x in ph}
    circ_cols = bool(ph or circles)
    # the architecture of each event behind a run2 false circle (truth column `arch`, only when one is simulated)
    arch_of = {x["key"]: "partial_copy" for x in ph if "pcopy" in x}
    arch_of.update({x["key"]: "related_circle" for x in ph if x["kind"] == "related"})
    arch_of.update({("INS", e_, e_): "tandem_duplication" for e_ in dup_of})
    arch_of.update(hb_arch)
    # --foreign-dimers: the element of a non-circulating event (alternately an IS event and the shortest prophage-like
    # element without a circle or partial copy) as a head-to-tail dimer [E][0-50 bp][E], each copy 0.1 % diverged, in
    # an extra foreign genome of novel sequence read at --foreign-depth like the others
    if a.foreign_dimers:
        drng2 = random.Random(f"isfam-fdimer-{a.seed}")
        circ_keys = {key for _, cn, key in circles}
        is_pool = [ev for ev in events if ev[5] in ("is_del", "single") and (ev[0], ev[1], ev[2]) not in circ_keys]
        drng2.shuffle(is_pool)
        pro_pool = sorted((x for x in ph if x["kind"] in ("pins", "pdel") and x["cn"] == 0 and "pcopy" not in x), key=lambda x: len(x["body"]))
        for j in range(a.foreign_dimers):
            if (j % 2 == 0 or not pro_pool) and is_pool:
                k, s_, e_, pay, fam_, src = is_pool.pop(0)
                el, key = (host[s_ - 1:e_] if k == "DEL" else pay), (k, s_, e_)
            elif pro_pool:
                x = pro_pool.pop(0)
                el, key, fam_ = x["core"] + x["body"], x["key"], "none"
            else:
                break
            sp = rand_seq(drng2.randint(0, 50), rng=drng2)
            e1, e2 = mutate(el, 0.001, drng2), mutate(el, 0.001, drng2)
            fb = rand_seq(max(60000, 2 * len(el) + 40000), gc=0.5, rng=drng2)
            q = len(fb) // 2
            fseq = fb[:q] + e1 + sp + e2 + fb[q:]
            fcop = [(q + 1, q + len(e1), 1, "foreign_dimer", 0.001, fam_),
                    (q + len(e1) + len(sp) + 1, q + len(e1) + len(sp) + len(e2), 1, "foreign_dimer", 0.001, fam_)]
            foreign.append((f"dimerforeign{j + 1}", fseq, fcop))
            arch_of[key] = "foreign_dimer"
    arch_cols = bool(new_arch)

    # ---- relatives (M61, round 23; 1230_C DEL_1 / DEL_4): another strain of the HOST whose haplotype keeps one
    # single copy but lacks 2-15 kb on each side of it. Its reads align to the analysed fragment as
    # [unique][copy][unique] with a big CIGAR deletion on each side of the copy - the internal-block form of the
    # anchoring rule. No truth event: whatever record these reads make is a false positive.
    relatives = []
    if a.relative_strains:
        rrng = random.Random(f"isfam-relatives-{a.seed}")
        busy_rel = [(s_, e_) for _, s_, e_, *_ in events] if a.cells > 0 else \
            [(s_, e_) for s_, e_, *_ in dels] + [(q, q) for q in ins_pos] + list(normal_del) + [(q, q) for q, _ in normal_ins]
        busy_rel += [(x["s"], x["e"]) for x in ph]
        kept = [c for c in singles if c not in dels]
        rrng.shuffle(kept)
        for c in kept:
            if len(relatives) >= a.relative_strains:
                break
            s_, e_ = c[0], c[1]
            d1, d2 = rrng.randint(2000, 15000), rrng.randint(2000, 15000)
            gl, gr = (s_ - d1, s_ - 1), (e_ + 1, e_ + d2)          # the two deleted intervals, host coords
            if gl[0] <= lo + 5000 or gr[1] >= hi - 5000:
                continue
            if any(x - 2000 <= gr[1] and gl[0] <= y + 2000 for x, y in busy_rel):
                continue
            rseq = host[lo:gl[0] - 1] + host[s_ - 1:e_] + host[gr[1]:hi]
            relatives.append((f"relative{len(relatives) + 1}", rseq, []))
            busy_rel.append((gl[0], gr[1]))
            print(f"relative{len(relatives)}: keeps the copy {s_ - lo}-{e_ - lo}, lacks {gl[0] - lo}-{gl[1] - lo} "
                  f"and {gr[0] - lo}-{gr[1] - lo} (fragment coordinates)")
        foreign += relatives

    # ---- compound relatives (M78, 2026-10-03; susan 258_L): another strain of the host whose haplotype lacks 2-4
    # short pieces (100-500 bp) within a few kb of each other, read at --compound-depth. Every operation is a real
    # deletion of that strain (truth DEL, af = compound depth / depth) and the records of one relative are ONE
    # haplotype: truth column `hap` names it, bench/hap_link_report.py scores whether the VCF links them (INFO HAP).
    compound = []
    if a.compound_relatives:
        if a.cells <= 0 or a.fragments != 1:
            raise SystemExit("--compound-relatives needs --cells and one fragment")
        crng = random.Random(f"isfam-compound-{a.seed}")
        busy_c = [(s_, e_) for _, s_, e_, *_ in events] + [(x["s"], x["e"]) for x in ph] + [(c[0], c[1]) for c in copies]
        for k in range(a.compound_relatives):
            for _ in range(500):
                n_ops = crng.randint(2, 4)
                sizes = [crng.randint(100, 500) for _ in range(n_ops)]
                gaps = [crng.randint(200, 3000) for _ in range(n_ops - 1)]
                total = sum(sizes) + sum(gaps)
                s0 = crng.randint(lo + 10000, hi - 10000 - total)
                ops, cur = [], s0
                for q, sz in enumerate(sizes):
                    ops.append((cur, cur + sz - 1))
                    cur += sz + (gaps[q] if q < n_ops - 1 else 0)
                if any(x - 2000 <= ops[-1][1] and ops[0][0] <= y + 2000 for x, y in busy_c):
                    continue
                break
            else:
                raise SystemExit("--compound-relatives: no room for another relative")
            rseq = apply_edits(host[lo:hi], [(s_ - lo, e_ - lo) for s_, e_ in ops], [])
            compound.append((f"compound{k + 1}", rseq, ops))
            busy_c.append((ops[0][0], ops[-1][1]))
            print(f"compound{k + 1}: deletions " + ", ".join(f"{s_ - lo}-{e_ - lo}" for s_, e_ in ops) + " (fragment coordinates)")

    # ---- other species / strains (the foreign-reads set, 2026-10-01): the analysed fragment mutated at a divergence,
    # with its own structural variants at loci the host does not have (novel insertions verified absent from the host,
    # deletions) and two copies of every family at other loci (the shared-family case). Own streams per value, so the
    # host layout, the cells and every other genome are the seed's as before. No truth event.
    species = []
    species_events = []
    if spec_divs:
        import mappy
        sidx = mappy.Aligner(seq=host, preset="asm20")
        for g, d in enumerate(spec_divs):
            srng = random.Random(f"isfam-species-{a.seed}-{d:g}")
            sseq = mutate(host[lo:hi], d, srng)
            n_ev = a.species_events
            spots = _spots(2 * n_ev + 2 * len(families), len(sseq), srng, [], 8000, 20000)
            srng.shuffle(spots)
            inss, dels, rows = [], [], []
            for q in spots[:n_ev]:
                pay = _novel_seq(srng.randint(300, 5000), srng, sidx, f"species{g + 1} INS")
                inss.append((q, pay)); rows.append(("INS", q, q, len(pay)))
            for q in spots[n_ev:2 * n_ev]:
                sz = srng.randint(300, 5000)
                dels.append((q + 1, q + sz)); rows.append(("DEL", q + 1, q + sz, sz))
            for k, (fam, _) in enumerate(families):
                for q in spots[2 * n_ev + 2 * k:2 * n_ev + 2 * k + 2]:
                    cp = mutate(srng.choice(host_copies[fam]), srng.uniform(0, a.foreign_div), srng)
                    inss.append((q, cp if srng.random() < 0.5 else rc(cp))); rows.append((f"IS:{fam}", q, q, len(cp)))
            sseq = apply_edits(sseq, dels, inss)
            sname = f"species{g + 1}_d{d:g}"
            species.append((sname, sseq, d))
            species_events += [(sname, d, *r) for r in rows]
    alt_contig = []
    if a.alt_contig == "whole":
        alt_contig = [("host_alt", cell_seq[0])]
    elif a.alt_contig == "bubbles":
        # one contig per event cell 0 carries: the allele with host flank on each side (host coordinates; a DUP's
        # inserted copy is written as the insertion it is)
        k_alt = 0
        for (k, s_, e_, pay, fam, src), cl in zip(events, ev_cells):
            if 0 not in cl:
                continue
            k_alt += 1
            if k == "DEL":
                seq_ = host[max(0, s_ - 1 - a.alt_flank):s_ - 1] + host[e_:e_ + a.alt_flank]
            else:
                seq_ = host[max(0, s_ - a.alt_flank):s_] + pay + host[s_:s_ + a.alt_flank]
            alt_contig.append((f"host_alt_{k_alt}", seq_))

    # ---- outputs: reference (the analysed fragment), truth, repeats, layout, genome
    frag_seq = host[lo:hi]
    write_fasta(out / "ref.fa", [(frag_name, frag_seq)])
    write_fasta(out / "genome.fa", [(f"host_f{i + 1}of{len(frags)}", host[x:y]) for i, (x, y) in enumerate(frags)] + [(n, s) for n, s, _ in foreign]
                + [(n, s) for n, s, _ in species] + [(n, s) for n, s, _ in compound] + alt_contig + ([hub] if hub else []))
    if species_events:
        with open(out / "species.tsv", "w") as fh:
            fh.write("genome\tdivergence\ttype\tstart\tend\tsize\n")
            for sname, d, t, s_, e_, sz in species_events:
                fh.write(f"{sname}\t{d:g}\t{t}\t{s_}\t{e_}\t{sz}\n")
    n_copies = {fam: sum(1 for c in copies if c[5] == fam) for fam, _ in families}
    with open(out / "truth.tsv", "w") as fh:
        if a.cells > 0:
            sg = "\tsingleton" if singletons or ejp else ""      # the column exists only when singletons were simulated
            cc = "\tcircle\tatt" if circ_cols else ""    # likewise circle (relative copy number, 0 = none) and att (core length)
            cc += "\tarch" if arch_cols else ""         # and arch (the run2 false-circle structure, `base` = none)
            cc += "\ton_alt" if a.alt_contig else ""   # and on_alt (the event is carried by the host_alt contig = cell 0)
            cc += "\thap" if compound else ""         # and hap (the compound relative whose haplotype the deletion belongs to)

            def cv(key, cl=(), hap="."):
                return ((f"\t{circle_of.get(key, 0):g}\t{att_of.get(key, 0)}" if circ_cols else "")
                        + (f"\t{arch_of.get(key, 'base')}" if arch_cols else "")
                        + (f"\t{int(0 in cl)}" if a.alt_contig else "")
                        + (f"\t{hap}" if compound else ""))
            fh.write("contig\tstart\tend\ttype\tsize\tins_size\taf\tseq\tallele\tfamily\tcells" + sg + cc + "\n")
            crow = []
            for (k, s, e, pay, fam, src), cl in zip(events, ev_cells):
                sz = len(pay) if k == "INS" else e - s + 1
                if src == "tandem_duplication":        # written as the insertion of [s, e] after e; truth is the DUP
                    crow.append((dup_of[e] - lo, e - lo, "DUP", sz, 0, "", fam, ",".join(map(str, cl)), len(cl) / a.cells, ("\t0" if sg else "") + cv((k, s, e), cl)))
                    continue
                crow.append((s - lo, e - lo, k, sz, len(pay), pay, fam, ",".join(map(str, cl)), len(cl) / a.cells, ("\t0" if sg else "") + cv((k, s, e), cl)))
            for q, pay, fam in singletons:
                crow.append((q - lo, q - lo, "INS", len(pay), len(pay), pay, fam, "", 1 / a.depth, "\t1" + cv(None)))
            for X, Y, elem, _, _ in ejp:        # two molecules, one read each: singletons (never counted for recall)
                for q in (X, Y):
                    crow.append((q - lo, q - lo, "INS", len(elem), len(elem), elem, "element_hub", "", 1 / a.depth, "\t1" + cv(None)))
            for x in ph:
                if x["kind"] == "conly":      # a circle with no excised cell: no event, the circle junction's site only
                    crow.append((x["s"] - lo, x["e"] - lo, "CIRC", x["e"] - x["s"] + 1, 0, "", "none", "", 0.0, ("\t0" if sg else "") + cv(x["key"])))
            for cname, _, ops in compound:
                for s_, e_ in ops:
                    crow.append((s_ - lo, e_ - lo, "DEL", e_ - s_ + 1, 0, "", "none", "", a.compound_depth / a.depth,
                                 ("\t0" if sg else "") + cv(None, hap=cname)))
            for s, e, t, sz, isz, sq, fam, cl, af, sgv in sorted(crow):
                fh.write(f"{frag_name}\t{s}\t{e}\t{t}\t{sz}\t{isz}\t{af:.2f}\t{sq}\t\t{fam}\t{cl}{sgv}\n")
        fh.write("" if a.cells > 0 else "contig\tstart\tend\ttype\tsize\tins_size\taf\tseq\tallele\tfamily\n")
        rows = [] if a.cells == 0 else None
        for s, e, st, kind, d, fam in (dels if rows is not None else []):
            rows.append((s - lo, e - lo, "DEL", e - s + 1, 0, "", fam))
        for p, pay, fam in (zip(ins_pos, ins_pay, ins_fam) if rows is not None else []):
            rows.append((p - lo, p - lo, "INS", len(pay), len(pay), pay, fam))
        for s, e in (normal_del if rows is not None else []):
            rows.append((s - lo, e - lo, "DEL", e - s + 1, 0, "", "none"))
        for p, pay in (normal_ins if rows is not None else []):
            rows.append((p - lo, p - lo, "INS", len(pay), len(pay), pay, "none"))
        for s, e, t, sz, isz, sq, fam in sorted(rows or []):
            fh.write(f"{frag_name}\t{s}\t{e}\t{t}\t{sz}\t{isz}\t{a.af}\t{sq}\t\t{fam}\n")
    with open(out / "repeats.tsv", "w") as fh:
        fh.write("contig\tstart\tend\tlength\tkind\tfamily\tunit\tcopies\tdivergence\tstrand\tnote\n")
        del_set = {(s, e) for s, e, *_ in dels}
        for s, e, st, kind, d, fam in in_frag:
            note = kind + ("; absent in the donor (true DEL)" if (s, e) in del_set else "")
            fh.write(f"{frag_name}\t{s - lo}\t{e - lo}\t{e - s + 1}\tIS\t{fam}\t{len(fam_seq[fam])}\t{n_copies[fam]}\t{d}\t{'+' if st == 1 else '-'}\t{note}\n")
    with open(out / "layout.tsv", "w") as fh:
        fh.write("sequence\tstart\tend\tstrand\tarrangement\tdivergence\tstatus\tfragment\tfamily\n")
        del_set = {(s, e) for s, e, *_ in dels}
        for s, e, st, kind, d, fam in copies:
            k = next(i for i, (x, y) in enumerate(frags) if x < s <= y)
            status = "absent_in_donor" if (s, e) in del_set else "fixed"
            if a.cells > 0 and (s, e) in del_set:
                i = next(i for i, ev in enumerate(events) if ev[5] == "is_del" and ev[1] == s and ev[2] == e)
                status = f"absent_in_cells({','.join(map(str, ev_cells[i]))})"
            fh.write(f"host\t{s}\t{e}\t{'+' if st == 1 else '-'}\t{kind}\t{d}\t{status}\thost_f{k + 1}of{len(frags)}\t{fam}\n")
        def who(i):
            return f"carried_by_cells({','.join(map(str, ev_cells[i]))})" if a.cells > 0 else "in_donor"
        for i, (k, s, e, pay, fam, src) in enumerate(events):
            if src == "is_del":
                continue                                   # the copy's own row above carries the status
            what = f"deleted_{who(i)}({e - s + 1} bp)" if k == "DEL" else f"inserted_{who(i)}({len(pay)} bp)"
            if k == "INS" and s in near_of:
                what += f" near({near_of[s]})"
            fh.write(f"host\t{s}\t{e}\t.\t{src}\t.\t{what}\t{frag_name}\t{fam}\n")
        for q, pay, fam in singletons:
            fh.write(f"host\t{q}\t{q}\t.\tsingleton\t.\tinserted_in_one_read({len(pay)} bp)\t{frag_name}\t{fam}\n")
        for X, Y, elem, _, _ in ejp:
            fh.write(f"host\t{X}\t{X}\t.\telement_junction_pair\t.\tR_junction_read_only({len(elem)} bp element, mate L at {Y - lo})\t{frag_name}\telement_hub\n")
            fh.write(f"host\t{Y}\t{Y}\t.\telement_junction_pair\t.\tL_junction_read_only({len(elem)} bp element, mate R at {X - lo})\t{frag_name}\telement_hub\n")
        for x in ph:
            k, s_, e_ = x["key"]
            what = {"pins": "inserted", "pdel": "integrated_in_reference", "conly": "integrated_in_reference_never_excised",
                    "tandem": "inserted_as_tandem_dimer", "related": "inserted_related_circle"}[x["kind"]]
            extra = ""
            if "pcopy" in x:
                extra = f", partial copy of its first {len(x['pcopy'])} bp after END"
            if x["kind"] == "related":
                extra = f", variant B circle {x['cn_b']:g} sharing the last {x['shared']} bp"
            fh.write(f"host\t{s_}\t{e_}\t.\t{x['kind']}\t.\t{what}(body {len(x['body'])} bp, att {len(x['core'])} bp, circle {x['cn']:g}{extra})\t{frag_name}\tnone\n")
        for e_, s_ in sorted(dup_of.items()):
            i = next(i for i, ev in enumerate(events) if ev[5] == "tandem_duplication" and ev[1] == e_)
            fh.write(f"host\t{s_}\t{e_}\t.\tdup\t.\tduplicated_{who(i)}({e_ - s_ + 1} bp)\t{frag_name}\tnone\n")
        for x in hb6:
            fh.write(f"host\t{x['s']}\t{x['e']}\t+\ttwo_copy_element_A\t.\tintegrated_in_reference\t{frag_name}\tnone\n")
        for n, _, fc in foreign:
            for s, e, st, kind, d, fam in fc:
                fh.write(f"{n}\t{s}\t{e}\t{'+' if st == 1 else '-'}\t{kind}\t{d}\tforeign\t.\t{fam}\n")
    (out / "contig.txt").write_text(frag_name + "\n")
    if hb_rows:
        with open(out / "hostblock.tsv", "w") as fh:
            fh.write("arch\ttype\tpos\tend\tsize\tblock_start\tblock_end\tblock_len\tstrand\textra\tcells\taf\n")
            for r in hb_rows:
                cl = ev_cells[r["event"]] if a.cells > 0 else []
                fh.write(f"{r['arch']}\t{r['type']}\t{r['pos'] - lo}\t{r['end'] - lo}\t{r['size']}\t{(r['block_start'] - lo) if r['block_start'] else 0}\t"
                         f"{(r['block_end'] - lo) if r['block_end'] else 0}\t{r['block_len']}\t{r['strand']}\t{r['extra']}\t{','.join(map(str, cl))}\t{len(cl) / max(a.cells, 1):.2f}\n")
    if a.cells > 0:
        write_fasta(out / "cells.fa", [(f"cell{c}", cell_seq[c]) for c in range(a.cells)])
    if circles:
        write_fasta(out / "circles.fa", [(f"circle{k + 1} {key[0]}:{key[1] - lo}-{key[2] - lo} cn={cn:g}", c) for k, (c, cn, key) in enumerate(circles)])

    # ---- reads: host (reference / donor at --af) from the INTACT genome, then the foreign genomes
    lens = [int(x) for x in open(a.read_lengths) if x.strip()] if a.read_lengths else None
    read_rng = random.Random(f"isfam-reads-{a.seed}-{a.af}-{a.depth}-{a.is_copies}-{a.fragments}" + (f"-cells{a.cells}" if a.cells > 0 else ""))
    frn_rng = random.Random(f"isfam-foreign-reads-{a.seed}-{a.foreign_depth}-{a.foreign}")

    def fragment(rl, src, rng):
        s = rng.randrange(0, len(src) - rl)
        r = mutate_hifi(src[s:s + rl], rng)
        return rc(r) if rng.random() < 0.5 else r

    def draw_len(rng):
        return rng.choice(lens) if lens else max(500, int(rng.lognormvariate(8.9, 0.45)))

    n = 0; made = 0; n_donor = 0; n_foreign = 0; made_f = 0; n_circle = 0
    with open(out / "reads.fq", "w") as fq:
        total = int(a.depth * L)
        while made < total:
            rl = draw_len(read_rng)
            if a.cells > 0:
                c = read_rng.randrange(a.cells); src = cell_seq[c]
            else:
                c = None; src = donor if read_rng.random() < a.af else host
            if rl >= len(src):
                continue
            r = fragment(rl, src, read_rng); n += 1; made += len(r); n_donor += src is donor
            fq.write(f"@sim{n}{'' if c is None else f'_c{c}'}\n{r}\n+\n{'~' * len(r)}\n")
        sr_rng = random.Random(f"isfam-singleton-reads-{a.seed}")
        for i, (q, pay, fam) in enumerate(singletons):
            hap = apply_edits(host, [], [(q, pay)])        # hap[:q] == host[:q], the payload starts at index q
            rl = 0
            while rl < 1500:
                rl = draw_len(sr_rng)
            st = sr_rng.randint(q - rl + 500, q - 500)     # >= 500 bp before the insertion base, >= 500 bp after it
            r = mutate_hifi(hap[st:st + rl], sr_rng); r = rc(r) if sr_rng.random() < 0.5 else r
            n += 1
            fq.write(f"@singleton{i + 1}_{n}\n{r}\n+\n{'~' * len(r)}\n")
        ej_rng = random.Random(f"isfam-ejp-reads-{a.seed}")
        for i, (X, Y, elem, rr, lr) in enumerate(ejp):
            for side, seq_ in (("R", rr), ("L", lr)):
                r = mutate_hifi(seq_, ej_rng); r = rc(r) if ej_rng.random() < 0.5 else r
                n += 1
                fq.write(f"@ejpair{i + 1}{side}_{n}\n{r}\n+\n{'~' * len(r)}\n")
        if hub:
            hb_rng = random.Random(f"isfam-ejp-hub-reads-{a.seed}-{a.foreign_depth}")
            tot = int(a.foreign_depth * len(hub[1])); got = 0
            while got < tot:
                rl = draw_len(hb_rng)
                if rl >= len(hub[1]):
                    continue
                r = fragment(rl, hub[1], hb_rng); n += 1; n_foreign += 1; got += len(r); made_f += len(r)
                fq.write(f"@element_hub_{n}\n{r}\n+\n{'~' * len(r)}\n")
        for g, (fname, fseq, _) in enumerate(foreign):
            tot = int(a.foreign_depth * len(fseq)); got = 0
            while got < tot:
                rl = draw_len(frn_rng)
                if rl >= len(fseq):
                    continue
                r = fragment(rl, fseq, frn_rng); n += 1; n_foreign += 1; got += len(r); made_f += len(r)
                fq.write(f"@{fname}_{n}\n{r}\n+\n{'~' * len(r)}\n")
        sp_rng = random.Random(f"isfam-species-reads-{a.seed}-{a.species_depth}")
        n_species = 0
        for sname, sseq, _ in species:
            tot = int(a.species_depth * len(sseq)); got = 0
            while got < tot:
                rl = draw_len(sp_rng)
                if rl >= len(sseq):
                    continue
                r = fragment(rl, sseq, sp_rng); n += 1; n_species += 1; got += len(r)
                fq.write(f"@{sname}_{n}\n{r}\n+\n{'~' * len(r)}\n")
        co_rng = random.Random(f"isfam-compound-reads-{a.seed}-{a.compound_depth}")
        n_compound = 0
        for cname, cseq_, _ in compound:
            tot = int(a.compound_depth * len(cseq_)); got = 0
            while got < tot:
                rl = draw_len(co_rng)
                if rl >= len(cseq_):
                    continue
                r = fragment(rl, cseq_, co_rng); n += 1; n_compound += 1; got += len(r)
                fq.write(f"@{cname}_{n}\n{r}\n+\n{'~' * len(r)}\n")
        cr_rng = random.Random(f"isfam-circle-reads-{a.seed}-{a.depth}")
        for k, (cseq, cn, key) in enumerate(circles):
            tot = int(cn * a.depth * len(cseq)); got = 0
            while got < tot:
                r = circle_read(cseq, draw_len(cr_rng), cr_rng); n += 1; n_circle += 1; got += len(r)
                fq.write(f"@circle{k + 1}_{n}\n{r}\n+\n{'~' * len(r)}\n")

    print(f"host {L} bp with {len(copies)} IS copies ({a.is_copies} single + tandem pair + inverted pair per family), "
          f"families {', '.join(f'{f} ({len(c)} bp)' for f, c in families)}, "
          f"per-copy divergence <= {a.is_div}; {len(frags)} fragment(s), analysed {frag_name} = host {lo + 1}-{hi} "
          f"({hi - lo} bp, {len(in_frag)} copies)")
    print(f"events on {frag_name}: {len(dels)} DEL (copies absent in the donor) + {len(ins_pos)} INS (copies present only in the donor), " + (f"AF per event = carrier cells / {a.cells}" if a.cells > 0 else f"AF {a.af}")
          + (f"; ordinary events: {len(normal_ins)} INS + {len(normal_del)} DEL" if normal else ""))
    print(f"foreign genomes: {len(foreign)} x {a.foreign_len} bp, 4 copies per family each (single, tandem pair, inverted pair) = host copies mutated by <= {a.foreign_div}, {a.foreign_depth}x each"
          + (f"; {a.cargo_foreign} of them cargo_between_copies" if a.cargo_foreign else ""))
    print(f"reads: {n} total, host {n - n_foreign} ({made / L:.1f}x, {n_donor} from the donor), foreign {n_foreign} ({made_f} bp)"
          + (f", compound relatives {len(compound)} x {a.compound_depth}x = {n_compound} reads" if compound else ""))
    if a.cells > 0:
        import collections
        af_hist = collections.Counter(len(cl) for cl in ev_cells)
        dels_all = [(s, e, i) for i, (k, s, e, *_) in enumerate(events) if k == "DEL"]
        ov = sum(1 for x in range(len(dels_all)) for y in range(x + 1, len(dels_all)) if not (dels_all[x][1] < dels_all[y][0] or dels_all[y][1] < dels_all[x][0]))
        in_del = sum(1 for i, (k, s, e, *_) in enumerate(events) if k == "INS" for (ds, de, j) in dels_all if ds - 1 <= s <= de)
        fixed = [(s, e) for s, e, *_ in in_frag if (s, e) not in {(x, y) for x, y, *_ in dels}]
        in_copy = sum(1 for k, s, e, *_ in events if k == "INS" for (cs, ce) in fixed if cs <= s <= ce)
        print(f"cells: {a.cells}, events per cell {[len(x) for x in cell_events]}, carried by m cells: "
              + ", ".join(f"m={m}: {af_hist[m]}" for m in sorted(af_hist))
              + f"; overlapping deletion pairs {ov}, insertions inside another event's deleted interval {in_del}, insertions inside a fixed copy {in_copy}")
    for s, e, st, kind, d, fam in in_frag:
        print(f"  copy {s - lo}-{e - lo} {'+' if st == 1 else '-'} {kind} {fam} div {d}" + ("  DELETED in donor" if (s, e) in {(x, y) for x, y, *_ in dels} else ""))
    if near_of:
        print(f"near pairs: {len(near_of)} insertions re-placed beside another event: " + ", ".join(f"{q - lo} ({q - anc:+d} from {anc - lo})" for q, anc in sorted(near_of.items())))
    if singletons:
        print(f"singletons: {len(singletons)} insertions carried by one read each: " + ", ".join(f"{q - lo} ({len(pay)} bp {fam})" for q, pay, fam in singletons))
    if ejp:
        print(f"element junction pairs: {len(ejp)} x (R read at X, L read at Y) inside a {len(ejp[0][2])} bp element with {a.ejp_copies} copies on element_hub: "
              + ", ".join(f"{X - lo}/{Y - lo}" for X, Y, *_ in ejp))
    if shared_flank:
        print(f"foreign single copies carry {shared_flank[0]}-{shared_flank[1]} bp of their source copy's host flank")
    for x in ph:
        k, s_, e_ = x["key"]
        print(f"  {x['kind']} {k} {s_ - lo}-{e_ - lo}: body {len(x['body'])} bp, att {len(x['core'])} bp, circle {x['cn']:g}")
    if arch_of:
        print("run2 false-circle structures: " + ", ".join(f"{v} {k[0]} {k[1] - lo}" for k, v in sorted(arch_of.items(), key=lambda kv: kv[0][1]))
              + "".join(f"; DUP {s_ - lo}-{e_ - lo}" for e_, s_ in sorted(dup_of.items())))
    if circles:
        print(f"circles: {len(circles)} molecules, {n_circle} reads: " + ", ".join(f"{key[0]} {key[1] - lo} ({len(c)} bp, cn {cn:g})" for c, cn, key in circles))
    for p, pay, fam in zip(ins_pos, ins_pay, ins_fam):
        print(f"  INS at {p - lo}: {len(pay)} bp copy of {fam}" + (f" near({near_of[p] - lo})" if p in near_of else ""))
    for s, e in normal_del:
        print(f"  ordinary DEL {s - lo}-{e - lo} ({e - s + 1} bp)")
    for p, pay in normal_ins:
        print(f"  ordinary INS at {p - lo}: {len(pay)} bp novel")


if __name__ == "__main__":
    main()
