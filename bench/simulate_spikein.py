#!/usr/bin/env python
"""Spike InDels into REAL HiFi reads at the read level (BAMSurgeon's idea, redone for long reads and long inserts).

Why (2026-10-03): every simulated set draws its reads with `mutate_hifi` (uniform, context-free errors) and no
public near-identical strain pair with HiFi on both members exists, so a real-read benchmark with an exact truth has
to be built from real reads themselves. Here every base, every sequencing error, every chimera, the read lengths,
the host's own population variation and the whole alignment background are real; what is synthetic is the
junctions (concatenations of real-read bases at exact reference coordinates) and the allele fraction.

Host = one contig of a real BAM with its real reads (the BAM's primaries on that contig: the pool definition of the
HG002 chromosome runs). Events are placed at random on the host, >= --min-gap apart.

DEL of [p+1, p+S] (1-based closed): every host read overlapping the interval is a carrier with probability AF (one
coin per read). A carrier that starts left of p loses its bases aligned inside the interval; when it ended inside
the interval it is continued with the bases of another real host read from p+S+1 (one splice at the far breakpoint)
so its length is kept. A carrier that STARTS inside the interval is dropped: its fragment does not exist on the
carrier haplotype (that is the real depth loss). Non-carriers are untouched.

INS at p (after base p) of D[q, q+S), a segment of a DONOR contig of the same assembly that is REMOVED from the
reference Finddel sees (the inserted sequence is novel to --ref, like an unassembled element), with the donor's REAL
reads as the material. A carrier host read crossing p is cut at p, continued with a donor read's bases from q
(chained to a second donor read only when the first runs out), then, when the read is longer than the insert, with
its own bases from p+1 (length kept). Fragments that start inside the insert come from the donor reads lying inside
[q, q+S) at the rate AF x host depth / donor depth (donor reads starting before q are NOT used: those fragments are
the host carriers); a donor read running past q+S is continued with real host bases from p+1. Donor segments are
chosen unique against the reference (asm20), away from the donor's ends, N-free, with donor depth >= AF x host depth
where possible (a shortfall is recorded, never hidden).

Outputs in --out: ref.fa (the reference minus the donors; --ref-contigs restricts it), reads.fq (every host primary,
edited or not, plus the donor reads used; names unchanged), truth.tsv (bench/simulate.py's columns + event_id,
donor, donor_start, donor_end, host_depth, donor_depth, donor_rate, carriers_l, crossing_l, carriers_r, crossing_r,
af_l, af_r), carriers.tsv (every edited, generated or dropped read: event, role, source reads, splices, lengths),
alt.fa (the carrier haplotype of every event with 5 kb flanks, for review). `--af 0` writes the UNEDITED read set
with an empty truth: the background arm (the host's own real records, which a spike-in case must not be charged for).

Coordinates: 1-based on the reference as everywhere in Finddel; pysam's 0-based values get +1 once, here.

Usage:
  python bench/simulate_spikein.py --bam host.bam --contig 543_C --ref scaffold.fa --donor-bam susan.nc.bam \
      --donors 3042_L,2808_L --out case_dir --af 0.3 --seed 1 \
      --events INS:3000,INS:8000,INS:20000,INS:40000,DEL:2000,DEL:8000,DEL:20000
Contig names may be the short form (543_C) when the FASTA / BAM names end in _<short>.
"""
import argparse
import bisect
import random
import sys
from collections import defaultdict
from pathlib import Path

import pysam

RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
TOL = 30            # a junction may sit this many bases from an aligned base of the read (indel errors, soft clips)
FILL_TOP = 5        # fills pick at random among the FILL_TOP longest-spanning source reads


def rc(s):
    return s.translate(RC)[::-1]


def resolve_name(short, names):
    """The full contig name for a short one (543_C -> ..._PB_543_C), or the name itself."""
    if short in names:
        return short
    hits = [n for n in names if n.endswith("_" + short) or n == short]
    if len(hits) != 1:
        raise SystemExit(f"contig {short!r}: {len(hits)} matches in the reference / BAM")
    return hits[0]


class Reads:
    """Primary alignments of one BAM contig with a read-position lookup per read.

    `qpos_left(aln, r)`  = index just past the last read base aligned at reference <= r (prefix end, exclusive)
    `qpos_right(aln, r)` = index of the first read base aligned at reference >= r (suffix start)
    Both accept a junction up to TOL bases from the nearest aligned base and return None beyond that.
    Reference positions are 1-based here; pysam's 0-based pairs get +1 once.
    """

    def __init__(self, bam, contig):
        self.bam = bam
        self.contig = contig
        self._pairs = {}

    def fetch(self, start1, end1):
        """Primary alignments overlapping [start1, end1] (1-based closed)."""
        out = []
        for a in self.bam.fetch(self.contig, max(0, start1 - 1), end1):
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.query_sequence is None:
                continue
            out.append(a)
        return out

    def depth_at(self, pos1):
        return sum(1 for a in self.bam.fetch(self.contig, pos1 - 1, pos1)
                   if not (a.is_secondary or a.is_supplementary or a.is_unmapped))

    def depth_over(self, start1, end1):
        n = 0.0
        for a in self.bam.fetch(self.contig, start1 - 1, end1):
            if a.is_secondary or a.is_supplementary or a.is_unmapped:
                continue
            n += min(a.reference_end, end1) - max(a.reference_start, start1 - 1)
        return n / max(1, end1 - start1 + 1)

    def pairs(self, a):
        k = (a.query_name, a.reference_start)
        if k not in self._pairs:
            pr = a.get_aligned_pairs(matches_only=True)
            self._pairs[k] = ([q for q, _ in pr], [r + 1 for _, r in pr])
        return self._pairs[k]

    def qpos_left(self, a, r):
        qs, rs = self.pairs(a)
        i = bisect.bisect_right(rs, r) - 1
        if i < 0 or r - rs[i] > TOL:
            return None
        return qs[i] + 1

    def qpos_right(self, a, r):
        qs, rs = self.pairs(a)
        i = bisect.bisect_left(rs, r)
        if i >= len(rs) or rs[i] - r > TOL:
            return None
        return qs[i]

    def start1(self, a):
        return a.reference_start + 1

    def end1(self, a):
        return a.reference_end


class Filler:
    """Real-read bases along the reference from a position onward (or up to a position backward)."""

    def __init__(self, reads: Reads, rng, exclude=frozenset()):
        self.reads, self.rng, self.exclude = reads, rng, exclude
        self.used = set()      # source reads already copied by this filler: two carriers of one event should not share
                               # one real read's bases (and its errors) when another source read is available

    def _pick(self, pool):
        fresh = [a for a in pool if a.query_name not in self.used]
        a = self.rng.choice(fresh if fresh else pool)
        self.used.add(a.query_name)
        return a

    def forward(self, r_from, n):
        """`n` read bases starting at reference position r_from, from one real read's ALIGNED bases (a soft-clipped
        tail is that read's own story, never copied), chained to another read when it runs out. Returns
        (bases, [source names], n_splices); bases may be shorter than n when nothing covers the span."""
        out, srcs, splices = [], [], 0
        pos, need = r_from, n
        while need > 0:
            cands = [a for a in self.reads.fetch(pos, pos) if a.query_name not in self.exclude
                     and self.reads.qpos_right(a, pos) is not None and self.reads.end1(a) >= pos]
            if not cands:
                break
            enough = [a for a in cands if self.reads.end1(a) - pos + 1 >= need]
            pool = enough if enough else sorted(cands, key=lambda a: -self.reads.end1(a))[:FILL_TOP]
            a = self._pick(pool)
            q0 = self.reads.qpos_right(a, pos)
            piece = a.query_sequence[q0:min(q0 + need, a.query_alignment_end)]
            if not piece:
                break
            out.append(piece); srcs.append(a.query_name)
            need -= len(piece)
            if need > 0:
                pos = self.reads.end1(a) + 1
                splices += 1
        return "".join(out), srcs, splices

    def backward(self, r_to, n):
        """`n` read bases ending at reference position r_to (inclusive), read backwards: the mirror of forward()."""
        out, srcs, splices = [], [], 0
        pos, need = r_to, n
        while need > 0:
            cands = [a for a in self.reads.fetch(pos, pos) if a.query_name not in self.exclude
                     and self.reads.qpos_left(a, pos) is not None and self.reads.start1(a) <= pos]
            if not cands:
                break
            enough = [a for a in cands if pos - self.reads.start1(a) + 1 >= need]
            pool = enough if enough else sorted(cands, key=lambda a: self.reads.start1(a))[:FILL_TOP]
            a = self._pick(pool)
            q1 = self.reads.qpos_left(a, pos)
            piece = a.query_sequence[max(a.query_alignment_start, q1 - need):q1]
            if not piece:
                break
            out.insert(0, piece); srcs.insert(0, a.query_name)
            need -= len(piece)
            if need > 0:
                pos = self.reads.start1(a) - 1
                splices += 1
        return "".join(out), srcs, splices


def oriented(a, seq):
    """A read's sequence in its original strand (the BAM stores the reference strand)."""
    return rc(seq) if a.is_reverse else seq


def parse_events(s):
    out = []
    for tok in s.split(","):
        tok = tok.strip()
        if not tok:
            continue
        t, sz = tok.split(":")
        if t not in ("INS", "DEL"):
            raise SystemExit(f"event type {t}: INS or DEL only")
        out.append((t, int(sz)))
    return out


def place_events(events, L, rng, edge, min_gap, host: Reads, host_seq, min_depth, tries=2000):
    """Random, non-overlapping event positions on the host: p = base before the event, footprint [p, p+S] for a DEL,
    [p, p] for an INS, every footprint >= min_gap from every other, >= min_depth primaries at p and at the far
    breakpoint, no N within the footprint."""
    placed = []
    for ev_id, (t, sz) in enumerate(events, 1):
        for _ in range(tries):
            p = rng.randrange(edge, L - edge - (sz if t == "DEL" else 0))
            lo, hi = p, p + (sz if t == "DEL" else 0)
            if any(not (hi + min_gap < plo or phi + min_gap < lo) for _, _, _, plo, phi in placed):
                continue
            if "N" in host_seq[lo - 1:hi + 1]:
                continue
            if host.depth_at(p) < min_depth or host.depth_at(hi + 1) < min_depth:
                continue
            placed.append((ev_id, t, sz, lo, hi))
            break
        else:
            raise SystemExit(f"could not place event {ev_id} {t}:{sz} (host too short or too shallow)")
    return placed


def choose_donor_segments(placed, donors, donor_reads, donor_seqs, rng, uniq, edge, min_depth_rate, af, host_depths, tries=300):
    """One donor segment per INS: random donor, random start, N-free, >= edge from the donor's ends, unique against
    the reference (no asm20 hit >= 300 bp at >= 0.9), depth >= af x host depth when any such segment exists."""
    taken = defaultdict(list)
    out = {}
    for ev_id, t, sz, lo, hi in placed:
        if t != "INS":
            continue
        best = None
        for k in range(tries):
            d = rng.choice(donors)
            seq = donor_seqs[d]
            if len(seq) < sz + 2 * edge:
                continue
            q = rng.randrange(edge, len(seq) - edge - sz)
            if any(not (q + sz < a or b < q) for a, b in taken[d]):
                continue
            seg = seq[q:q + sz]
            if "N" in seg or not uniq(seg):
                continue
            dd = donor_reads[d].depth_over(q + 1, q + sz)
            need = af * host_depths[ev_id] * min_depth_rate
            cand = (d, q, dd)
            if dd >= need:
                best = cand
                break
            if best is None or dd > best[2]:
                best = cand
        if best is None:
            raise SystemExit(f"no donor segment for event {ev_id} INS:{sz}")
        d, q, dd = best
        taken[d].append((q, q + sz))
        out[ev_id] = (d, q, dd)      # q 0-based start; donor_start (1-based) = q + 1
    return out


class Uniq:
    """Is a sequence absent from the reference Finddel will see? asm20, all chains, both strands: a hit >= 300 bp
    at >= 0.9 identity = present."""

    def __init__(self, fasta_path, max_bases=200_000_000):
        import mappy
        total = sum(int(l.split("\t")[1]) for l in open(fasta_path + ".fai"))
        if total > max_bases:
            print(f"uniqueness check: reference {total/1e6:.0f} Mb > {max_bases/1e6:.0f} Mb, checking the HOST contig only", file=sys.stderr)
            self.idx = None
            return
        self.idx = mappy.Aligner(fasta_path, preset="asm20", n_threads=2, extra_flags=0x100000)
        if not self.idx:
            raise SystemExit("cannot index ref.fa for the uniqueness check")

    def set_host(self, host_seq):
        if self.idx is None:
            import mappy
            self.idx = mappy.Aligner(seq=host_seq, preset="asm20", n_threads=2, extra_flags=0x100000)

    def __call__(self, seq):
        for h in self.idx.map(seq):
            if h.blen >= 300 and h.mlen / max(1, h.blen) >= 0.9:
                return False
        return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True, help="real BAM holding the host contig's primaries (full read sequences)")
    ap.add_argument("--contig", required=True, help="host contig (short names allowed)")
    ap.add_argument("--ref", required=True, help="reference FASTA (indexed) that holds the host and the donors")
    ap.add_argument("--donor-bam", help="BAM with the donor contigs' primaries (default: --bam)")
    ap.add_argument("--donors", default="", help="comma-separated donor contigs (needed for INS events)")
    ap.add_argument("--ref-contigs", default="", help="comma-separated contigs to keep in ref.fa besides the host (default: host only)")
    ap.add_argument("--events", default="INS:3000,INS:8000,INS:20000,INS:40000,DEL:2000,DEL:8000,DEL:20000")
    ap.add_argument("--af", type=float, default=0.3)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--min-gap", type=int, default=60000, help="distance between event footprints (> the longest read)")
    ap.add_argument("--edge", type=int, default=30000)
    ap.add_argument("--donor-edge", type=int, default=5000)
    ap.add_argument("--min-depth", type=int, default=5, help="primaries required at every breakpoint of a placed event")
    ap.add_argument("--donor-depth-rate", type=float, default=0.8, help="accept a donor segment at >= this x --layout-af x host depth")
    ap.add_argument("--layout-af", type=float, default=0.5, help="the AF the donor-depth requirement is sized for (the grid's highest), "
                    "so that every AF of a seed shares one layout")
    ap.add_argument("--alt-flank", type=int, default=5000)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    rng_layout = random.Random(f"spikein:layout:{a.seed}:{a.events}")   # event positions and donor segments: the SEED alone
    rng = random.Random(f"spikein:{a.seed}:{a.af}")                       # the carrier coins and the fill choices
    fa = pysam.FastaFile(a.ref)
    names = list(fa.references)
    host = resolve_name(a.contig, names)
    donors = [resolve_name(x, names) for x in a.donors.split(",") if x.strip()]
    keep = [host] + [resolve_name(x, names) for x in a.ref_contigs.split(",") if x.strip()]
    for d in donors:
        if d in keep:
            raise SystemExit(f"donor {d} is also in the reference Finddel sees")
    host_seq = fa.fetch(host).upper()
    L = len(host_seq)
    events = parse_events(a.events)
    if any(t == "INS" for t, _ in events) and not donors and a.af > 0:
        raise SystemExit("INS events need --donors")

    # ref.fa: the host (+ --ref-contigs), never a donor
    with open(out / "ref.fa", "w") as fh:
        for c in keep:
            s = fa.fetch(c)
            fh.write(f">{c}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    pysam.faidx(str(out / "ref.fa"))

    bam = pysam.AlignmentFile(a.bam)
    dbam = pysam.AlignmentFile(a.donor_bam) if a.donor_bam else bam
    hreads = Reads(bam, host)
    dreads = {d: Reads(dbam, d) for d in donors}
    donor_seqs = {d: fa.fetch(d).upper() for d in donors}

    truth, carriers, alts = [], [], []
    edited = {}          # read name -> new sequence (reference strand)
    dropped = set()
    generated = []       # (name, seq) donor-derived reads
    placed = []
    if a.af > 0:
        placed = place_events(events, L, rng_layout, a.edge, a.min_gap, hreads, host_seq, a.min_depth)
        host_depths = {ev_id: hreads.depth_at(lo) for ev_id, _, _, lo, _ in placed}
        uniq = Uniq(str(out / "ref.fa"))
        uniq.set_host(host_seq)
        segs = choose_donor_segments(placed, donors, dreads, donor_seqs, rng_layout, uniq, a.donor_edge, a.donor_depth_rate, a.layout_af, host_depths)

    for ev_id, t, sz, p, hi in placed:
        hfill = Filler(hreads, rng)
        n_car_l = n_cross_l = n_car_r = n_cross_r = 0
        if t == "DEL":
            s1, e1 = p + 1, p + sz                      # deleted bases, 1-based closed
            for r in hreads.fetch(s1, e1):
                rs, re = hreads.start1(r), hreads.end1(r)
                crosses_l, crosses_r = rs <= p < re, rs <= e1 < re
                n_cross_l += crosses_l; n_cross_r += crosses_r
                if rng.random() >= a.af:
                    continue
                name, seq = r.query_name, r.query_sequence
                if rs > p:                               # starts inside the deleted interval: no such carrier fragment
                    dropped.add(name)
                    carriers.append((name, ev_id, t, "dropped_inside", "", 0, len(seq), 0))
                    continue
                ql = hreads.qpos_left(r, p)
                if ql is None:
                    carriers.append((name, ev_id, t, "uneditable_left", "", 0, len(seq), len(seq)))
                    continue
                n_car_l += 1
                left = seq[:ql]
                if re > e1:                              # the read's own bases continue after the interval
                    qr = hreads.qpos_right(r, e1 + 1)
                    if qr is None:
                        carriers.append((name, ev_id, t, "uneditable_right", "", 0, len(seq), len(seq)))
                        n_car_l -= 1
                        continue
                    new, srcs, spl, role = left + seq[qr:], [], 0, "carrier_cut"
                    n_car_r += 1
                else:                                    # ended inside the interval: continue with another real read
                    need = len(seq) - len(left)
                    fill, srcs, spl = hfill.forward(e1 + 1, need)
                    new, role = left + fill, ("carrier_spliced" if len(fill) == need else "carrier_spliced_short" if fill else "carrier_truncated")
                    if len(fill) > 0:
                        n_car_r += 1
                edited[name] = new
                carriers.append((name, ev_id, t, role, ";".join(srcs), spl, len(seq), len(new)))
            # the crossing count at the right breakpoint sees the carriers that now reach it
            truth.append(dict(contig=host, start=s1, end=e1, type="DEL", size=sz, ins_size=0, af=a.af, seq="", allele="",
                              event_id=ev_id, donor="", donor_start="", donor_end="", host_depth=host_depths[ev_id], donor_depth="",
                              donor_rate="", carriers_l=n_car_l, crossing_l=n_cross_l, carriers_r=n_car_r, crossing_r=n_cross_r))
            alts.append((f"ev{ev_id}_DEL_{s1}_{e1}", host_seq[max(0, p - a.alt_flank):p] + host_seq[e1:e1 + a.alt_flank]))
        else:
            d, q, dd = segs[ev_id]
            dseq = donor_seqs[d]
            ins = dseq[q:q + sz]
            dq1, dqe = q + 1, q + sz                     # 1-based donor coordinates of the insert
            dfill = Filler(dreads[d], rng)
            # host reads crossing p
            for r in hreads.fetch(p, p + 1):
                rs, re = hreads.start1(r), hreads.end1(r)
                if not (rs <= p < re):
                    continue
                n_cross_l += 1
                if rng.random() >= a.af:
                    continue
                name, seq = r.query_name, r.query_sequence
                ql = hreads.qpos_left(r, p)
                if ql is None:
                    carriers.append((name, ev_id, t, "uneditable_left", "", 0, len(seq), len(seq)))
                    continue
                n_car_l += 1
                left = seq[:ql]
                rem = len(seq) - len(left)
                fill, srcs, spl = dfill.forward(dq1, min(rem, sz))
                new = left + fill
                role = "carrier_into_insert" if len(fill) == min(rem, sz) else "carrier_into_insert_short"
                if rem > sz and len(fill) == sz:         # crosses the whole insert: its own right flank, length kept
                    qr = hreads.qpos_right(r, p + 1)
                    if qr is not None:
                        new = new + seq[qr:qr + (rem - sz)]
                        role = "carrier_through_insert"
                        n_car_r += 1
                edited[name] = new
                carriers.append((name, ev_id, t, role, ";".join(srcs), spl, len(seq), len(new)))
            # fragments starting inside the insert: the donor's own reads at the mixing rate
            rate = min(1.0, a.af * host_depths[ev_id] / max(dd, 1e-9))
            hfill2 = Filler(hreads, rng)
            for r in dreads[d].fetch(dq1, dqe):
                rs, re = dreads[d].start1(r), dreads[d].end1(r)
                if rs < dq1:
                    continue                             # fragments starting before the insert are the host carriers
                if rng.random() >= rate:
                    continue
                name, seq = r.query_name, r.query_sequence
                if re <= dqe:
                    generated.append((name, oriented(r, seq)))
                    carriers.append((name, ev_id, t, "donor_interior", d, 0, len(seq), len(seq)))
                    continue
                ql = dreads[d].qpos_left(r, dqe)
                if ql is None:
                    carriers.append((name, ev_id, t, "donor_uneditable", d, 0, len(seq), 0))
                    continue
                left = seq[:ql]
                fill, srcs, spl = hfill2.forward(p + 1, len(seq) - len(left))
                new = left + fill
                generated.append((name, oriented(r, new)))
                carriers.append((name, ev_id, t, "donor_right_junction", ";".join([d] + srcs), spl, len(seq), len(new)))
                if fill:
                    n_car_r += 1
            n_cross_r = hreads.depth_at(p + 1)
            truth.append(dict(contig=host, start=p, end=p, type="INS", size=sz, ins_size=sz, af=a.af, seq=ins, allele="",
                              event_id=ev_id, donor=d, donor_start=dq1, donor_end=dqe, host_depth=host_depths[ev_id], donor_depth=round(dd, 1),
                              donor_rate=round(rate, 3), carriers_l=n_car_l, crossing_l=n_cross_l, carriers_r=n_car_r, crossing_r=n_cross_r))
            alts.append((f"ev{ev_id}_INS_{p}_{d}_{dq1}_{dqe}", host_seq[max(0, p - a.alt_flank):p] + ins + host_seq[p:p + a.alt_flank]))

    # reads.fq: every host primary (edited or not, dropped ones left out) + the donor-derived reads
    n_host = n_edit = 0
    seen = set()
    with open(out / "reads.fq", "w") as fq:
        def put(name, s):
            fq.write(f"@{name}\n{s}\n+\n{'~' * len(s)}\n")
        for r in bam.fetch(host):
            if r.is_unmapped or r.is_supplementary or r.query_sequence is None:
                continue
            if r.is_secondary:
                continue
            name = r.query_name
            if name in seen:
                continue
            seen.add(name)
            if name in dropped:
                continue
            if name in edited:
                put(name, oriented(r, edited[name])); n_edit += 1
            else:
                put(name, oriented(r, r.query_sequence))
            n_host += 1
        for name, s in generated:
            if name in seen:
                name = name + "/spk"
            seen.add(name)
            put(name, s)

    cols = ["contig", "start", "end", "type", "size", "ins_size", "af", "seq", "allele", "event_id", "donor", "donor_start", "donor_end",
            "host_depth", "donor_depth", "donor_rate", "carriers_l", "crossing_l", "carriers_r", "crossing_r", "af_l", "af_r"]
    with open(out / "truth.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for tr in truth:
            tr["af_l"] = round(tr["carriers_l"] / tr["crossing_l"], 3) if tr["crossing_l"] else ""
            tr["af_r"] = round(tr["carriers_r"] / tr["crossing_r"], 3) if tr["crossing_r"] else ""
            fh.write("\t".join(str(tr[c]) for c in cols) + "\n")
    with open(out / "carriers.tsv", "w") as fh:
        fh.write("read\tevent_id\ttype\trole\tsources\tsplices\torig_len\tnew_len\n")
        for row in carriers:
            fh.write("\t".join(str(x) for x in row) + "\n")
    with open(out / "alt.fa", "w") as fh:
        for nm, s in alts:
            fh.write(f">{nm}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    roles = defaultdict(int)
    for row in carriers:
        roles[row[3]] += 1
    print(f"host {host} {L} bp, {n_host} host reads written ({n_edit} edited, {len(dropped)} dropped), {len(generated)} donor-derived reads, "
          f"{len(truth)} truth rows, ref.fa = {len(keep)} contig(s)")
    for tr in truth:
        print(f"  ev{tr['event_id']} {tr['type']} {tr['start']}-{tr['end']} size {tr['size']} host_depth {tr['host_depth']} "
              f"donor {tr['donor']} {tr['donor_start']}-{tr['donor_end']} donor_depth {tr['donor_depth']} rate {tr['donor_rate']} "
              f"AF_L {tr['carriers_l']}/{tr['crossing_l']} AF_R {tr['carriers_r']}/{tr['crossing_r']}")
    print("  roles: " + ", ".join(f"{k} {v}" for k, v in sorted(roles.items())))


if __name__ == "__main__":
    main()
