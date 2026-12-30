"""Simulate a donor genome with long InDels and HiFi-like reads from it.

Reads are then mapped to the ORIGINAL reference, so insertions in the donor appear as novel
sequence absent from the reference (insertions longer than reads cannot be spanned).
All truth coordinates are 1-based on the reference (closed intervals; INS = base before the insertion). Donor coordinates are not reported.

Usage:
  python bench/simulate.py --ref ref.fa --out simdir --events "INS:3000,DEL:5000,REP:10000:8000" \
      --depth 20 --read-lengths lengths.txt --af 1.0 --seed 1

Multi-allelic insertion sites: "MINS:5000:8000[:12000]" puts DIFFERENT inserted sequences at ONE position, one per
donor genome (allele k lives in donor k). --allele-af 0.3,0.3 gives each allele's read fraction (default: --af split
equally); --shared-prefix N makes the alleles identical over their first N bp (tail-clustering stress).
Truth rows carry an `allele` column (k/n) for such sites; regular events are present in every donor.
Two-allele sites whose alleles OVERLAP (share a breakpoint, a junction or an interval; 2026-09-23, from susan 2678_C
27406 where an IS copy S carries a 3.9 kb element X inserted 13 bp before its end in some cells and X in place of
S in others). Each keeps reference segment S = [p, p+D) and puts allele 1 in donor 1, allele 2 in donor 2:
  SJR:D:I   allele 1 inserts X (I novel bp) after S (INS at p+D), allele 2 replaces S by X (REP p+1..p+D):
            both alleles read the junction X|ref[p+D]  (2678_C 27406)
  SJL:D:I   the mirror: allele 1 inserts X before S (INS at p), allele 2 replaces S by X; shared junction ref[p-1]|X
  DSS:D1:D2 two deletions with the same start: [p+1, p+D1] and [p+1, p+D2] (D1 < D2); shared left breakpoint
  DSE:D1:D2 two deletions with the same end: [p+D2-D1+1, p+D2] and [p+1, p+D2]; shared right breakpoint
  DNS:Do:Di nested deletions: [p+1, p+Do] and, inside it, [p+o+1, p+o+Di] with o = (Do-Di)/2; no shared breakpoint
  DVI:D:I   a deletion [p+1, p+D] in allele 1, an insertion X at p in allele 2: same left breakpoint, other junction
  DVR:D:I   a deletion of S in allele 1, S replaced by X in allele 2: same two breakpoints, other junctions
  MREP:D:I  a multi-allelic REPLACEMENT: S (D bp) replaced by X1 in allele 1 and by X2 in allele 2, two independent
            novel sequences of I bp each (equal length, different sequence). The one site shape that brings a
            REP_PAIR with several tail clusters into cmd_extend's allele branch (M62: that branch wrote every
            closure as a pure INS at st and dropped the replaced interval; susan 32_C 492620).
Two alleles, so --allele-af takes two values; donors beyond the site's alleles carry the reference there.
  CLUSTER:k (k = 3..5) one region with k overlapping events, one per allele (shuai 2026-09-23, "a region might
            contain 3-5 indels, some of them overlapped together"): allele 1 DEL [p+1, p+3000], allele 2 INS of
            4,000 novel bp at p+1500 (inside allele 1's interval), allele 3 REP [p+2001, p+4500] by 3,000 novel bp,
            allele 4 DEL [p+1001, p+5000] (over 1, 2 and 3), allele 5 INS of 2,500 novel bp at p+4500 (the end of
            allele 3's interval); each insertion is its own novel sequence. --allele-af takes k values.
"""
import argparse
import random
from pathlib import Path


def read_fasta(p):
    name, seq = None, []
    for l in open(p):
        if l.startswith(">"):
            if name: break
            name = l[1:].split()[0]
        else:
            seq.append(l.strip())
    return name, "".join(seq).upper()


def rand_seq(n, gc=0.5, rng=random):
    return "".join(rng.choice("GC") if rng.random() < gc else rng.choice("AT") for _ in range(n))


_EMPIRICAL = None          # set by set_read_model("empirical:<profile.json>"); None = the uniform model below
_ONTQ = None               # set by set_read_model("ontq:<profile.json>") (bench/read_model_ont.py); None = no quality model
_PAIRED = False            # set by set_read_model("paired:<model>"): errors from their own per-read stream
_DEFAULT_RATES = (0.0005, 0.0008, 0.0008)


class EmpiricalModel:
    """HiFi errors drawn from a profile measured on real reads (bench/read_profile.py): every read draws its own error
    rate from the real per-read distribution (most HiFi reads carry no error, a few carry most of them), then walks
    the sequence run by run: a homopolymer run of length k loses or gains one base at the measured per-run rates
    hp[k], every base may be substituted or carry a non-homopolymer 1 bp indel at the measured per-base rates; all
    rates scaled by the read's multiplier. Measured on susan 543_C (results/mac_readmodel/profile_543C.json): 0.45
    errors per kb, 70 % insertions, 82 % of indels in runs, against mutate_hifi's uniform 2.05 per kb."""

    def __init__(self, path):
        import json
        p = json.load(open(path))
        self.path = path
        self.sub, self.nins, self.ndel = p["sub_rate"], p["nonhp_ins"], p["nonhp_del"]
        self.K = int(p["max_k"])
        self.hp = {int(k): (v["del_rate"], v["ins_rate"]) for k, v in p["hp"].items()}
        pr = p["per_read_err_per_kb"]
        self.sample, self.mean = pr["sample"], pr["mean"]

    def mutate(self, seq, rng):
        m = (rng.choice(self.sample) / self.mean) if self.mean > 0 else 1.0
        if m <= 0:
            return seq
        sub, nins, ndel = self.sub * m, self.nins * m, self.ndel * m
        out, i, n = [], 0, len(seq)
        while i < n:
            b = seq[i]
            j = i + 1
            while j < n and seq[j] == b:
                j += 1
            k = j - i
            dr, ir = self.hp.get(min(k, self.K), (0.0, 0.0))
            buf = []
            for c in seq[i:j]:
                r = rng.random()
                if r < sub:
                    buf.append(rng.choice("ACGT".replace(c, "") or "A"))
                elif r < sub + nins:
                    buf.append(c); buf.append(rng.choice("ACGT"))
                elif r < sub + nins + ndel:
                    continue
                else:
                    buf.append(c)
            r = rng.random()
            if r < dr * m:
                if buf:
                    buf.pop()
            elif r < (dr + ir) * m:
                buf.append(b)
            out.extend(buf)
            i = j
        return "".join(out)


def set_read_model(spec, allow_ontq=False):
    """`mutate` (default, byte-identical to every earlier run), `empirical:<profile.json>` or `ontq:<profile.json>`
    (Nanopore R10.4.1 reads with coupled base qualities, bench/read_model_ont.py; only bench/simulate.py itself writes
    qualities, so the other simulators that import this function refuse it: allow_ontq=False); `badread` is run outside
    (bench/run_sim_case.sh's READ_MODEL env, not a mutator). Returns the model name.
    A `paired:` prefix (paired:mutate, paired:empirical:<json>) takes ONE draw from the read stream per read and draws
    that read's errors from a stream seeded by it: the two models then consume the read stream identically, so two
    arms of one seed share every read's position, length and strand and differ only in the errors (plan item C; the
    unpaired models consume one draw per base, so every read after the first lands elsewhere)."""
    global _EMPIRICAL, _PAIRED, _ONTQ
    _ONTQ = None
    _PAIRED = bool(spec) and spec.startswith("paired:")
    if _PAIRED:
        spec = spec[len("paired:"):]
    if spec in (None, "", "mutate", "uniform"):
        _EMPIRICAL = None
        return "mutate"
    if spec.startswith("empirical:"):
        _EMPIRICAL = EmpiricalModel(spec.split(":", 1)[1])
        return "empirical"
    if spec.startswith("ontq:"):
        if not allow_ontq:
            raise SystemExit("--read-model ontq:<profile.json> is supported by bench/simulate.py only (it writes the qualities)")
        _EMPIRICAL = None
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from read_model_ont import OntQModel
        _ONTQ = OntQModel(spec.split(":", 1)[1])
        return "ontq"
    raise SystemExit(f"--read-model {spec!r}: mutate, empirical:<profile.json> or ontq:<profile.json>")


def add_read_model_arg(ap):
    ap.add_argument("--read-model", default="mutate", help="mutate (uniform, the default of every set so far), empirical:<profile.json> or ontq:<profile.json> (ONT R10.4.1 with real-coupled qualities, bench/read_profile_ont.py; bench/simulate.py only); prefix paired: to share every "
                    "read's position / length / strand between models (errors from their own per-read stream) "
                    "(bench/read_profile.py: real per-read rates, homopolymer indels)")


def mutate_hifi(seq, rng, sub=0.0005, ins=0.0008, dele=0.0008):
    if _PAIRED and (sub, ins, dele) == _DEFAULT_RATES:
        rng = random.Random(rng.getrandbits(64))
    if _EMPIRICAL is not None and (sub, ins, dele) == _DEFAULT_RATES:
        return _EMPIRICAL.mutate(seq, rng)
    out = []
    for b in seq:
        r = rng.random()
        if r < sub:
            out.append(rng.choice("ACGT".replace(b, "") or "A"))
        elif r < sub + ins:
            out.append(b); out.append(rng.choice("ACGT"))
        elif r < sub + ins + dele:
            continue
        else:
            out.append(b)
    return "".join(out)


RC = str.maketrans("ACGT", "TGCA")


def _ref_index(ref: str):
    """minimap2 index of the reference, used to verify that a simulated insertion is absent from it."""
    import mappy
    idx = mappy.Aligner(seq=ref, preset="asm20")
    if not idx:
        raise SystemExit("cannot index the reference for the payload novelty check")
    return idx


def _novel_seq(n: int, rng, ref_idx, what: str, prefix: str = "", min_block: int = 300, tries: int = 20) -> str:
    """A random sequence that is verified to be ABSENT from the reference.

    Drawing at random is not enough: add_repeats.py builds its repeat units with the same rand_seq, and when the
    two random streams stand at the same offset they emit the same bases (grid v2). An insertion that is partly
    present in the reference is not an insertion - reads of it align to the reference, every caller reports the
    implied junctions, and the benchmark scores correct behaviour as a false positive. The property is therefore
    checked here instead of assumed."""
    if n <= 0:
        return ""
    for _ in range(tries):
        s = rand_seq(n, gc=0.5, rng=rng)
        hit = max((h.mlen for h in ref_idx.map(prefix + s)), default=0) if ref_idx is not None else 0
        if hit < min_block:
            return s
        print(f"  redrawing {what}: {hit} bp of the draw are already in the reference")
    raise SystemExit(f"no novel sequence for {what} after {tries} draws")


TWO_ALLELE = ("SJR", "SJL", "DSS", "DSE", "DNS", "DVI", "DVR", "MREP", "CLUSTER")
CLUSTER_OPS = [(0, 3000, None), (1500, 0, 4000), (2000, 2500, 3000), (1000, 4000, None), (4500, 0, 2500)]


def _two_allele_ops(t: str, spec: tuple) -> list:
    """The alleles of a multi-allele site as (offset from p, deleted length, inserted novel bp or None / X for
    the two-allele types): allele k deletes ref[p+o, p+o+dl) and puts its sequence there. See the module docstring."""
    a, b = spec
    if t == "CLUSTER":
        if not 3 <= a <= 5:
            raise SystemExit("CLUSTER:k needs k in 3..5")
        return [(o, dl, ins) for o, dl, ins in CLUSTER_OPS[:a]]
    if t == "SJR":
        return [(a, 0, True), (0, a, True)]
    if t == "SJL":
        return [(0, 0, True), (0, a, True)]
    if t == "DSS":
        return [(0, a, False), (0, b, False)]
    if t == "DSE":
        return [(b - a, a, False), (0, b, False)]
    if t == "DNS":
        return [(0, a, False), ((a - b) // 2, b, False)]
    if t == "DVI":
        return [(0, a, False), (0, 0, True)]
    if t == "DVR":
        return [(0, a, False), (0, a, True)]
    if t == "MREP":
        if a < 50:
            raise SystemExit(f"MREP:{a}:{b} needs the replaced interval >= 50 bp (a REP, not an INS)")
        return [(0, a, True), (0, a, True)]
    raise SystemExit("unknown two-allele site " + t)


def _two_allele_layout(t: str, a: int, b: int) -> tuple:
    """(reference footprint, novel bp) of a two-allele site."""
    ops = _two_allele_ops(t, (a, b))
    if t in ("DSS", "DSE") and not a < b:
        raise SystemExit(f"{t}:{a}:{b} needs the first deletion shorter than the second")
    if t == "DNS" and not b < a:
        raise SystemExit(f"DNS:{a}:{b} needs the inner deletion shorter than the outer")
    if t == "CLUSTER":
        return max(o + dl for o, dl, _ in ops), [x or 0 for _, _, x in ops]
    ins_len = b if any(x for _, _, x in ops) else 0
    return max(o + dl for o, dl, _ in ops), ins_len


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--events", required=True, help="comma list TYPE:SIZE")
    ap.add_argument("--depth", type=float, default=20)
    ap.add_argument("--read-lengths", help="file with one read length per line (empirical distribution)")
    ap.add_argument("--mean-len", type=int, default=8000)
    ap.add_argument("--af", type=float, default=1.0, help="fraction of reads drawn from the donor (rest from the reference)")
    ap.add_argument("--min-gap", type=int, default=60000, help="min reference distance between the end of one event and the start of the next")
    ap.add_argument("--edge", type=int, default=50000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--alt-contigs", help="also write this fasta: the reference contig PLUS, for every event, the donor region +-alt_flank as a separate contig (mimics assemblers that resolve minor alleles as extra contigs)")
    ap.add_argument("--alt-flank", type=int, default=20000)
    add_read_model_arg(ap)
    ap.add_argument("--chimera-rate", type=float, default=0.0, help="fraction of reads that are two unrelated fragments joined (library chimeras); each half random orientation")
    ap.add_argument("--strain-af", type=float, default=0.0, help="fraction of reads drawn from a related strain = reference with SNPs only (no structural difference)")
    ap.add_argument("--relative-depth", type=float, default=0.0, help="EXTRA coverage from a related genome written as a second contig of ref_multi.fa: the reference at --relative-div, carrying its OWN insertions at the same positions. Map with `finddel map` against ref_multi.fa to get the non-competitive regime (the relative's reads also align to the reference contig, as secondaries, and clip at its breakpoints with their own sequence)")
    ap.add_argument("--relative-div", type=float, default=0.015, help="SNP divergence of that related genome (keep it inside the identity window `finddel map` accepts, default 0.98)")
    ap.add_argument("--relatives", type=int, default=1, help="how many related genomes share --relative-depth. One relative contributes ONE foreign tail allele per breakpoint; a metagenome has dozens of genomes above the identity cutoff, which is what splits a susan site into a dozen tail alleles")
    ap.add_argument("--strain-div", type=float, default=0.02, help="SNP divergence of the related strain")
    ap.add_argument("--allele-af", help="comma list: read fraction of each allele of MINS sites (same for every MINS site); default = --af split equally")
    ap.add_argument("--shared-prefix", type=int, default=0, help="MINS alleles share their first N bp")
    ap.add_argument("--allele-divergence", type=float, default=0.0, help="MINS alleles 2..n are copies of allele 1 mutated to this divergence (same element in different strains) instead of unrelated sequences")
    a = ap.parse_args()
    set_read_model(a.read_model, allow_ontq=True)
    rng = random.Random(a.seed)
    # Inserted sequence is drawn from a SEPARATE, namespaced stream: add_repeats.py builds its repeat units
    # with the same rand_seq and used to be seeded with the same number, so both scripts emitted the same
    # bases wherever the two streams stood at the same offset (grid v2: a 100 kb insertion payload contained
    # 22,497 bases identical to an injected inverted-repeat feature). `check_novel` below turns the property
    # every simulated insertion must have - absent from the reference - into a verified one.
    seq_rng = random.Random(f"payload-{a.seed}")
    # The READS are a separate, namespaced stream too, keyed by the whole case and not by the seed alone.
    # With one stream the 20 AF x depth cases of a seed were NESTED, not independent samples: the per-read draws
    # ran in the same order, so the d10 reads.fq was a byte-exact prefix of the d30 one and the carriers of AF 0.1
    # (the reads whose `u` fell below it) were a subset of those of AF 0.2 and 0.3. One unlucky locus then failed
    # in a whole block of the grid at once and looked like a systematic defect: grid v3 seed 2 drew ONE read
    # carrying the 5 kb replacement at 336263 where nine were expected, and that single draw produced 13 of the
    # non-TP records of the whole grid (2026-09-19). The genome, its repeats and the events stay keyed by the seed
    # alone, so a seed still means one layout.
    read_rng = random.Random(f"reads-{a.seed}-{a.af}-{a.depth}-{a.events}-{a.strain_af}-{a.chimera_rate}-{a.allele_af}")
    # The related genome's reads come from their OWN stream, so the HOST reads of a case are identical whether the
    # relative is present or not: "with and without the relative" has to be a paired comparison, or the two cases
    # differ by a fresh draw of carriers as well (the nested-sample trap of round 8, in the other direction).
    rel_rng_reads = random.Random(f"relreads-{a.seed}-{a.relative_depth}-{a.relative_div}-{a.depth}-{a.events}")
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    name, ref = read_fasta(a.ref)
    L = len(ref)
    ref_idx = _ref_index(ref)      # every inserted sequence is verified against it
    events = []
    for e in a.events.split(","):
        if not e.strip() or e.strip().upper() == "NONE":
            continue
        f = e.split(":")
        if f[0] == "REP":
            events.append(("REP", int(f[1]), int(f[2])))   # delete f[1] bp, insert f[2] bp
        elif f[0] == "MINS":
            events.append(("MINS", 0, [int(x) for x in f[1:]]))   # several inserted sequences at one position
        elif f[0] in TWO_ALLELE:
            spec = (int(f[1]), int(f[2]) if len(f) > 2 else 0)      # CLUSTER:k has one number
            fp, ins_len = _two_allele_layout(f[0], *spec)
            events.append((f[0], fp, ins_len, spec))   # footprint on the reference, novel bp (per allele for CLUSTER), the spec
        else:
            events.append((f[0], int(f[1])))
    n_alleles = max([len(ev[2]) for ev in events if ev[0] == "MINS"] + [len(_two_allele_ops(ev[0], ev[3])) for ev in events if ev[0] in TWO_ALLELE], default=1)
    if a.allele_af:
        allele_af = [float(x) for x in a.allele_af.split(",")]
        if len(allele_af) != n_alleles:
            raise SystemExit(f"--allele-af needs {n_alleles} values")
        a.af = sum(allele_af)          # total donor fraction = sum over alleles
    else:
        allele_af = [a.af / n_alleles] * n_alleles
    # place events on the reference in random order, non-overlapping: each event occupies [start, start+del_size)
    # on the reference, and consecutive events are separated by at least min_gap
    rng.shuffle(events)
    footprint = sum(ev[1] for ev in events if ev[0] in ("DEL", "REP", "INV") + TWO_ALLELE)
    free = L - 2 * a.edge - footprint - (len(events) - 1) * a.min_gap
    if free < 0:
        raise SystemExit(f"events do not fit: need {footprint + (len(events)-1)*a.min_gap + 2*a.edge} bp, reference is {L} bp")
    cuts = sorted(rng.randrange(0, free + 1) for _ in range(len(events))) if events else []
    positions = []
    cur = a.edge; prev_cut = 0
    for ev, cut in zip(events, cuts):
        cur += cut - prev_cut; prev_cut = cut
        positions.append(cur)
        cur += (ev[1] if ev[0] in ("DEL", "REP", "INV") + TWO_ALLELE else 0) + a.min_gap
    truth = []
    # inserted / inverted sequences are drawn once so every donor shares the regular events
    payload = {}
    for k, (ev, p) in enumerate(zip(events, positions)):
        t = ev[0]
        if t == "INS":
            payload[k] = _novel_seq(ev[1], seq_rng, ref_idx, f"INS at {p}")
        elif t == "REP":
            payload[k] = _novel_seq(ev[2], seq_rng, ref_idx, f"REP at {p}")
        elif t == "CLUSTER":
            payload[k] = [_novel_seq(n, seq_rng, ref_idx, f"CLUSTER allele {j + 1} at {p}") if n else "" for j, n in enumerate(ev[2])]
        elif t == "MREP":
            payload[k] = [_novel_seq(ev[2], seq_rng, ref_idx, f"MREP allele {j + 1} at {p}") for j in range(2)]
        elif t in TWO_ALLELE:
            payload[k] = _novel_seq(ev[2], seq_rng, ref_idx, f"{t} at {p}") if ev[2] else ""
        elif t == "MINS":
            if a.allele_divergence > 0:
                base = _novel_seq(ev[2][0], seq_rng, ref_idx, f"MINS at {p}")
                d = a.allele_divergence
                payload[k] = [base] + [mutate_hifi(base[:sz], rng, sub=d * 0.8, ins=d * 0.1, dele=d * 0.1) for sz in ev[2][1:]]
            else:
                pre = rand_seq(a.shared_prefix, gc=0.5, rng=seq_rng) if a.shared_prefix else ""
                payload[k] = [pre + _novel_seq(max(sz - len(pre), 0), seq_rng, ref_idx, f"MINS at {p}", prefix=pre)
                              for sz in ev[2]]

    def build_donor(allele_idx, src=None, pay=None):
        """The events applied to `src` (the reference by default) with `pay` as the inserted sequences."""
        src = ref if src is None else src
        pay = payload if pay is None else pay
        parts = []; cur = 0
        for k, (ev, p) in enumerate(zip(events, positions)):
            t, size = ev[0], ev[1]
            parts.append(src[cur:p])
            if t == "INS":
                parts.append(pay[k]); cur = p
            elif t == "MINS":
                seqs = pay[k]
                parts.append(seqs[allele_idx % len(seqs)]); cur = p
            elif t == "DEL":
                cur = p + size
            elif t == "REP":
                parts.append(pay[k]); cur = p + size
            elif t in TWO_ALLELE:
                ops = _two_allele_ops(t, ev[3])
                if allele_idx >= len(ops):          # this donor carries the reference at this site
                    parts.append(src[p:p + size]); cur = p + size
                else:
                    o, dl, with_x = ops[allele_idx]
                    x = (pay[k][allele_idx] if t in ("CLUSTER", "MREP") else pay[k]) if with_x else ""
                    parts.append(src[p:p + o]); parts.append(x); cur = p + o + dl
            elif t == "INV":
                parts.append(src[p:p + size].translate(RC)[::-1]); cur = p + size
            else:
                raise SystemExit("unknown event type " + t)
        parts.append(src[cur:])
        return "".join(parts)

    donors = [build_donor(i) for i in range(n_alleles)]
    donor = donors[0]
    # A related genome on its own contig. In the 2026-09-15 mapping (dropped 2026-11-04) `finddel map` kept a read's
    # secondary alignments on OTHER contigs above the identity cutoff, so every relative of a contig contributed
    # clipped reads to it that left the breakpoint into THEIR OWN genome (826 of the 983 extension seeds at susan's
    # insertions of >= 10 kb that stayed lower bounds, 2026-09-20). Mapped to one genome alone the relative's reads
    # are competing primaries that the analysis identity cutoff drops. The relative carries its own insertions at
    # the same positions: independent draws, so they are not the truth payloads and (being random over 1e4 bases)
    # are not in the reference either.
    relatives = []
    if a.relative_depth > 0:
        for r_ in range(max(1, a.relatives)):
            rel_rng = random.Random(f"relative-{a.seed}-{a.relative_div}-{r_}")
            rel_ref = "".join(rel_rng.choice("ACGT".replace(b, "")) if rel_rng.random() < a.relative_div and b in "ACGT"
                              else b for b in ref)
            rel_pay = {}
            for k, ev in enumerate(events):
                if ev[0] == "INS":
                    rel_pay[k] = rand_seq(ev[1], rng=rel_rng)
                elif ev[0] == "CLUSTER":
                    rel_pay[k] = [rand_seq(n, rng=rel_rng) if n else "" for n in ev[2]]
                elif ev[0] == "MREP":
                    rel_pay[k] = [rand_seq(ev[2], rng=rel_rng) for _ in range(2)]
                elif ev[0] == "REP" or ev[0] in TWO_ALLELE:
                    rel_pay[k] = rand_seq(ev[2], rng=rel_rng)
                elif ev[0] == "MINS":
                    rel_pay[k] = [rand_seq(sz, rng=rel_rng) for sz in ev[2]]
            relatives.append(build_donor(0, src=rel_ref, pay=rel_pay))
        with open(out / "ref_multi.fa", "w") as fh:
            for nm, sq in [(name, ref)] + [(f"{name}_rel{i + 1}", r_) for i, r_ in enumerate(relatives)]:
                fh.write(f">{nm}\n"); [fh.write(sq[i:i + 80] + "\n") for i in range(0, len(sq), 80)]
    for k, (ev, p) in enumerate(zip(events, positions)):
        t, size = ev[0], ev[1]
        if t == "INS":
            truth.append((name, p, p, "INS", size, size, payload[k], "", a.af))          # 1-based: p = base before the insertion
        elif t == "MINS":
            for j, sq in enumerate(payload[k]):
                truth.append((name, p, p, "INS", len(sq), len(sq), sq, f"{j + 1}/{len(payload[k])}", allele_af[j]))
        elif t == "DEL":
            truth.append((name, p + 1, p + size, "DEL", size, 0, "", "", a.af))   # 1-based closed
        elif t == "REP":
            truth.append((name, p + 1, p + size, "REP", size, ev[2], payload[k], "", a.af))
        elif t in TWO_ALLELE:
            ops = _two_allele_ops(t, ev[3])
            for j, (o, dl, with_x) in enumerate(ops):
                x = ((payload[k][j] if t in ("CLUSTER", "MREP") else payload[k]) if with_x else "")
                al = f"{j + 1}/{len(ops)}"
                if dl and x:
                    truth.append((name, p + o + 1, p + o + dl, "REP", dl, len(x), x, al, allele_af[j]))
                elif dl:
                    truth.append((name, p + o + 1, p + o + dl, "DEL", dl, 0, "", al, allele_af[j]))
                else:
                    truth.append((name, p + o, p + o, "INS", len(x), len(x), x, al, allele_af[j]))
        elif t == "INV":
            truth.append((name, p + 1, p + size, "INV", size, 0, "", "", a.af))
    if a.alt_contigs:
        # donor coordinates of each event: walk the events in reference order and keep the running offset
        with open(a.alt_contigs, "w") as fh:
            fh.write(f">{name}\n"); [fh.write(ref[i:i+80] + "\n") for i in range(0, L, 80)]
            off = 0; k = 0
            for k_, (ev, p) in enumerate(zip(events, positions)):
                t, size = ev[0], ev[1]
                if t in TWO_ALLELE:
                    raise SystemExit("--alt-contigs does not support two-allele sites")
                if t == "MINS":
                    size = len(payload[k_][0])
                d_start = p + off                                   # donor coordinate of the event start
                d_len = size if t == "INV" else (ev[2] if t == "REP" else (size if t in ("INS", "MINS") else 0))
                seg = donor[max(0, d_start - a.alt_flank): d_start + d_len + a.alt_flank]
                k += 1; fh.write(f">{name}_alt{k}_{t}\n"); [fh.write(seg[i:i+80] + "\n") for i in range(0, len(seg), 80)]
                off += (d_len - (size if t in ("DEL", "REP", "INV") else 0)) if t != "INV" else 0
    with open(out / "donor.fa", "w") as fh:
        for di, dn in enumerate(donors):
            fh.write(f">{name}_donor{di + 1 if len(donors) > 1 else ''}\n"); [fh.write(dn[i:i+80] + "\n") for i in range(0, len(dn), 80)]
    with open(out / "truth.tsv", "w") as fh:
        fh.write("contig\tstart\tend\ttype\tsize\tins_size\taf\tseq\tallele\n")
        for c, s, e, t, sz, isz, sq, al, af_ in truth:
            fh.write(f"{c}\t{s}\t{e}\t{t}\t{sz}\t{isz}\t{af_}\t{sq}\t{al}\n")
    # read lengths
    if a.read_lengths:
        lens = [int(x) for x in open(a.read_lengths) if x.strip()]
    elif _ONTQ is not None:
        lens = _ONTQ.lengths                  # the measured read lengths of the ONT profile (other models: the lognormal below)
    else:
        lens = None
    total = int(a.depth * L)
    made = 0; n = 0; n_chim = 0; n_strain = 0
    strain = None
    if a.strain_af > 0:
        # a related strain: the reference with SNPs at rate strain_div, no structural difference
        strain = list(ref)
        for i in range(len(strain)):
            if rng.random() < a.strain_div:
                strain[i] = rng.choice("ACGT".replace(strain[i], ""))
        strain = "".join(strain)

    def fragment(rl, src):
        s = read_rng.randrange(0, len(src) - rl)
        r = mutate_hifi(src[s:s + rl], read_rng)
        return r.translate(RC)[::-1] if read_rng.random() < 0.5 else r

    def fragment_q(rl, src, rng):
        """(sequence, quality string) of one ontq fragment; paired: errors from their own stream, strand from `rng`."""
        s = rng.randrange(0, len(src) - rl)
        erng = random.Random(rng.getrandbits(64)) if _PAIRED else rng
        return _ONTQ.read(src[s:s + rl], erng, rng.random() < 0.5)

    def write_read(fq, tag, n, r, q, rng):
        if q is None:
            q = '~' * len(r)
        else:
            erng = random.Random(rng.getrandbits(64)) if _PAIRED else rng
            r, q = _ONTQ.add_ends(r, q, erng)
        fq.write(f"@{tag}{n}\n{r}\n+\n{q}\n")
        return len(r)

    with open(out / "reads.fq", "w") as fq:
        while made < total:
            rl = read_rng.choice(lens) if lens else max(500, int(read_rng.lognormvariate(8.9, 0.45)))
            if strain is not None and read_rng.random() < a.strain_af:
                src = strain; tag = "strain"; n_strain += 1
            else:
                u = read_rng.random()
                if u < a.af:
                    # donor genome by allele weight (regular events sit in every donor)
                    acc = 0.0; idx = len(donors) - 1
                    for j, w in enumerate(allele_af):
                        acc += w
                        if u < acc:
                            idx = j; break
                    src = donors[idx]; tag = "sim" if len(donors) == 1 else f"al{idx + 1}_"
                else:
                    src = ref; tag = "sim"
            if rl >= len(src): continue
            if a.chimera_rate > 0 and read_rng.random() < a.chimera_rate and rl >= 1000:
                cut = read_rng.randrange(300, rl - 300)
                if _ONTQ is not None:
                    (r1, q1), (r2, q2) = fragment_q(cut, src, read_rng), fragment_q(rl - cut, src, read_rng)
                    r, q = r1 + r2, q1 + q2
                else:
                    r = fragment(cut, src) + fragment(rl - cut, src); q = None
                tag = "chimera"; n_chim += 1
            elif _ONTQ is not None:
                r, q = fragment_q(rl, src, read_rng)
            else:
                r = fragment(rl, src); q = None
            n += 1
            made += write_read(fq, tag, n, r, q, read_rng)
        made_rel = 0; n_rel = 0
        while relatives and made_rel < int(a.relative_depth * L):
            rl = rel_rng_reads.choice(lens) if lens else max(500, int(rel_rng_reads.lognormvariate(8.9, 0.45)))
            src_ = relatives[rel_rng_reads.randrange(len(relatives))]
            if rl >= len(src_):
                continue
            if _ONTQ is not None:
                r, q = fragment_q(rl, src_, rel_rng_reads)
            else:
                st_ = rel_rng_reads.randrange(0, len(src_) - rl)
                r = mutate_hifi(src_[st_:st_ + rl], rel_rng_reads)
                if rel_rng_reads.random() < 0.5:
                    r = r.translate(RC)[::-1]
                q = None
            n += 1; n_rel += 1
            made_rel += write_read(fq, "rel", n, r, q, rel_rng_reads)
    print(f"inserted sequences verified absent from the reference "
          f"({sum(1 for v in payload.values() if v)} payload draw(s), minimap2 asm20, min block 300 bp)")
    print(f"reference {L} bp, donor {len(donor)} bp ({len(donors)} donor genome{'s' if len(donors) > 1 else ''}), {len(truth)} truth rows, {n} reads, {made/L:.1f}x, {n_chim} chimeric, {n_strain} related-strain reads")
    if relatives:
        print(f"{len(relatives)} related genome(s) at divergence {a.relative_div}, {n_rel} reads "
              f"({made_rel/L:.1f}x extra in total), each with its own insertions at the same positions; "
              f"mapping reference {out / 'ref_multi.fa'}")
    for c, s, e, t, sz, isz, _, al, af_ in truth: print(f"  {t}\t{s}\t{e}\tdel={sz}\tins={isz}" + (f"\tallele {al} af {af_}" if al else ""))


if __name__ == "__main__":
    main()
