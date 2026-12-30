#!/usr/bin/env python
"""Cassette order of single reads at three integrons: the source data of bench/plot_integron_haplotypes.py.
(shuai 2026-12-09: verify the cassette shuffling candidates of bench/integron_shuffling.py read by read and draw them
as gene maps.)

Question: when a record inserts a cassette beside intI, is that cassette new to the genome or a copy of a cassette
the same array holds farther away (IntI excises a cassette as a circle, attC x attC, and puts it back at attI)? The
records answer per event; the reads answer per cell: one HiFi read that spans the head of the array gives the order of
the cassettes in one cell.

Method (per case = genome, integron, core interval the reads must span)
  cuts      the array is cut into cassette units at the recombination point of every attC IntegronFinder called (the
            end of the attC away from its ORF: pos_beg of an attC on the minus strand, pos_end on the plus strand), at
            attI (the breakpoint most reads share between intI and the first cassette) and at every other breakpoint
            that >= 2 reads share and that is > SNAP bp from an attC (a cassette boundary the attC model did not
            find; flagged `read_breakpoint`). Units are numbered from attI outward.
  reads     primary alignments of <genome>.nc.bam; CIGAR insertions / deletions >= MIN_EVENT bp inside the integron
            (+- 500 bp), breakpoints snapped to a cut within SNAP bp (left-alignment moves them by a few bp).
  pieces    an inserted sequence is mapped to its own genome (mappy, map-hifi, all hits) and covered greedily by its
            longest hits: a hit inside this integron is a `copy` of the unit(s) it covers, a hit elsewhere is
            `elsewhere` / `other_integron`, a stretch >= MIN_EVENT bp without a hit is `new`. New pieces are grouped
            across reads (same length within 10 %, edit distance <= 5 %), searched for attC (cmsearch, attc_4.cm) and
            for genes (pyrodigal meta).
  alleles   a read that spans the core gives one allele = the order of the pieces from attI outward to the end of the
            core. Reads with the same order are one allele; its drawn lengths are those of its first read.
  genes     ORFs of the array as IntegronFinder (prodigal) called them; names = best Pfam 36 domain (hmmsearch
            --cut_ga); no name = no domain.

Output (DIR = /groups/banfield/projects/multienv/findel/bench/figures/integron_haplotypes, copied to bench/figures/)
  integron_haplotypes_source_data.csv          one row per drawn piece of every allele (x in bp from attI)
  integron_haplotypes_features_source_data.csv genes and attC sites inside the pieces
  integron_haplotypes_reads_source_data.csv    one row per read: span, events, allele
  integron_haplotypes_events.tsv               every distinct event of the array with its read count
  integron_haplotypes_summary.txt              key numbers

usage (env finddel: pysam, mappy, edlib, pyrodigal):
  python bench/integron_haplotypes_data.py [--work W] [--release D] [--out DIR]
"""
import argparse
import collections
import csv
import os
import subprocess

import edlib
import mappy
import pyrodigal
import pysam

F = "/groups/banfield/projects/multienv/findel"
W_DEFAULT = f"{F}/integron_shuffling/2026-12-08"
RELEASE_DEFAULT = f"{F}/release/complete_indels_2026-11-24"
OUT_DEFAULT = f"{F}/bench/figures/integron_haplotypes"
CMSEARCH = f"{F}/envs/integron_finder/bin/cmsearch"
ATTC_CM = f"{F}/envs/integron_finder/lib/python3.15/site-packages/integron_finder/data/Models/attc_4.cm"
HMMSEARCH = "/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmsearch"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"

MIN_EVENT = 50      # bp, smallest insertion / deletion read from a CIGAR
SNAP = 15           # bp, a breakpoint this close to a cut is that cut
PAD = 500           # bp around the integron in which events are read
WEAK_BITS = 7.0     # bits, a weak attC-like site of the filter-free CM search

# core = the interval (1-based, closed) a read must span to give an allele: attI and the first cassettes
CASES = [
    dict(panel="a", genome="a2o_ana_348_C", integron="integron_01", core=(2948400, 2952950)),
    dict(panel="b", genome="soil_2_363_C", integron="integron_02", core=(860700, 861600)),
    dict(panel="c", genome="pomona_2_347_C", integron="integron_01", core=(1275200, 1277400)),
]

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
BASES = "TCAG"
CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(a, b, c) for a in BASES for b in BASES for c in BASES],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def revcomp(s):
    return s.translate(COMP)[::-1]


def translate(nt):
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3)).rstrip("*")


def tsv(fn):
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(fn):
    seqs, name = {}, None
    for line in open(fn):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


class Array:
    """One integron: its elements, the side of intI, the cuts and the cassette units."""

    def __init__(self, case, elements, integrons):
        self.genome, self.name = case["genome"], case["integron"]
        el = [e for e in elements if e["genome_id"] == self.genome and e["integron"] == self.name]
        self.contig = el[0]["replicon"]
        self.attc = sorted((int(e["pos_beg"]), int(e["pos_end"]), int(e["strand"])) for e in el
                           if e["type_elt"] == "attC")
        prot = [(int(e["pos_beg"]), int(e["pos_end"]), int(e["strand"]), e["element"], e["annotation"]) for e in el
                if e["type_elt"] == "protein"]
        self.orfs = sorted(p for p in prot if p[4] != "intI")
        inti = [p for p in prot if p[4] == "intI"]
        assert len(inti) == 1, "one intI per case"
        self.inti = inti[0]
        self.start = min(int(e["pos_beg"]) for e in el)
        self.end = max(int(e["pos_end"]) for e in el)
        rest = [p for p in self.attc] + [p for p in self.orfs]
        # d = +1: the array lies to the right of intI
        self.d = 1 if min(r[0] for r in rest) > self.inti[0] else -1
        self.inti_near = self.inti[1] if self.d == 1 else self.inti[0]
        # a cut c = the cut between base c and base c + 1
        self.attc_cuts = sorted((b - 1 if st == 1 else a) for a, b, st in self.attc)
        # the other integrons of the genome; one that wraps the origin (start > end) is two intervals
        self.others = []
        for i in integrons:
            if i["genome_id"] == self.genome and i["integron"] != self.name:
                st, en = int(i["start"]), int(i["end"])
                for lo, hi in ([(st, en)] if st <= en else [(st, 10 ** 12), (1, en)]):
                    self.others.append((lo, hi, i["integron"]))
        self.cuts, self.attI, self.extra = None, None, []

    def set_cuts(self, breakpoints):
        """breakpoints: Counter of cut positions seen in reads (not snapped)."""
        lo, hi = sorted((self.inti_near, self.inti_near + self.d * 600))
        first = min((c for c in self.attc_cuts), key=lambda c: abs(c - self.inti_near))
        cand = collections.Counter()
        for c, n in breakpoints.items():
            if lo <= c <= hi and abs(c - first) > SNAP:
                cand[c] += n
        merged = self.merge(cand)
        self.attI = max(merged, key=merged.get) if merged else (self.inti_near - 1 if self.d == 1 else self.inti_near)
        cuts = set(self.attc_cuts) | {self.attI}
        for c, n in sorted(self.merge(breakpoints).items(), key=lambda x: -x[1]):
            if n >= 2 and self.start - PAD <= c <= self.end + PAD and all(abs(c - k) > SNAP for k in cuts):
                if (c - self.attI) * self.d > 0:
                    cuts.add(c)
                    self.extra.append(c)
        self.cuts = sorted(cuts)
        # units: between consecutive cuts on the array side of attI, numbered from attI
        side = [c for c in self.cuts if (c - self.attI) * self.d >= 0]
        side.sort(key=lambda c: abs(c - self.attI))
        self.units = {}
        for k in range(1, len(side)):
            a, b = sorted((side[k - 1], side[k]))
            self.units[k] = (a + 1, b)

    @staticmethod
    def merge(counter):
        """Positions within SNAP bp are one breakpoint, at the position most reads give."""
        out = collections.Counter()
        for c in sorted(counter, key=lambda c: -counter[c]):
            near = [k for k in out if abs(k - c) <= SNAP]
            out[near[0] if near else c] += counter[c]
        return out

    def snap(self, c):
        k = min(self.cuts, key=lambda x: abs(x - c))
        return k if abs(k - c) <= SNAP else c

    def unit_of(self, pos):
        for k, (a, b) in self.units.items():
            if a <= pos <= b:
                return k
        return 0

    def split(self, s, e):
        """[s, e] cut at the unit boundaries -> [(s, e, unit)], unit 0 = outside the cassette units."""
        out, cur = [], s
        for c in self.cuts:
            if cur <= c < e:
                out.append((cur, c, self.unit_of(cur)))
                cur = c + 1
        out.append((cur, e, self.unit_of(cur)))
        return out

    def x(self, pos_cut):
        """Array coordinate of a cut: bp from attI, positive into the array."""
        return (pos_cut - self.attI) * self.d


def read_events(r, arr):
    """[(type, cut_left, cut_right, length, inserted sequence)] of one primary read inside the integron window."""
    ev, pos, q = [], r.reference_start, 0
    seq = r.query_sequence
    for op, n in r.cigartuples:
        if op in (1, 2) and n >= MIN_EVENT and arr.start - PAD <= pos <= arr.end + PAD:
            if op == 1:
                ev.append(("INS", pos, pos, n, seq[q:q + n]))
            else:
                ev.append(("DEL", pos, pos + n, n, ""))
        if op in (0, 7, 8):
            pos += n
            q += n
        elif op in (2, 3):
            pos += n
        elif op in (1, 4):
            q += n
    return ev


def piece(kind, n, unit=0, s=0, e=0, strand=1, identity=1.0, record="", same=""):
    """One stretch of an allele. strand = +1: oriented as in the genome; s, e = its source interval in the genome."""
    return dict(kind=kind, n=n, unit=unit, s=s, e=e, strand=strand, identity=identity, record=record, same=same)


def decompose(seq, aligner, arr):
    """Inserted sequence -> its pieces in the order of the read.

    A cassette may sit in the array more than once: of the hits that cover the same stretch equally well (>= 98 % of
    the matches) the one nearest attI is the source, and `same` lists the units of all of them."""
    L = len(seq)
    hits = []
    for h in aligner.map(seq):
        inside = h.ctg == arr.contig and h.r_en > arr.start and h.r_st < arr.end
        hits.append((h.mlen, inside, h))
    hits.sort(key=lambda t: (-t[0], not t[1]))
    covered = [False] * L
    out = []
    for mlen, inside, h in hits:
        free = [i for i in range(h.q_st, h.q_en) if not covered[i]]
        if len(free) < MIN_EVENT or len(free) < 0.5 * (h.q_en - h.q_st):
            continue
        same = []
        if inside:
            eq = [g for m, ins, g in hits if ins and m >= 0.98 * mlen
                  and min(g.q_en, h.q_en) - max(g.q_st, h.q_st) >= 0.9 * (h.q_en - h.q_st)]
            eq.sort(key=lambda g: arr.unit_of((g.r_st + g.r_en) // 2) or 10 ** 6)
            same = [arr.unit_of((g.r_st + g.r_en) // 2) for g in eq]
            h = eq[0]
            free = [i for i in range(h.q_st, h.q_en) if not covered[i]]
            if len(free) < MIN_EVENT:
                continue
        qa, qb = free[0], free[-1] + 1
        for i in range(qa, qb):
            covered[i] = True
        # reference interval of the kept query stretch (linear inside the hit)
        f = (h.r_en - h.r_st) / max(1, h.q_en - h.q_st)
        if h.strand == 1:
            ra, rb = h.r_st + (qa - h.q_st) * f, h.r_st + (qb - h.q_st) * f
        else:
            ra, rb = h.r_en - (qb - h.q_st) * f, h.r_en - (qa - h.q_st) * f
        ra, rb = int(round(ra)) + 1, int(round(rb))
        ident = round(h.mlen / h.blen, 4)
        if inside:
            parts = [p for p in arr.split(ra, rb) if p[1] - p[0] + 1 >= 20]
            if h.strand == -1:
                parts = parts[::-1]
            cur = qa
            for s, e, u in parts:
                n = int(round((e - s + 1) / f))
                out.append((cur, piece("copy" if u else "copy_outside_units", min(qb, cur + n) - cur, u, s, e,
                                       h.strand, ident,
                                       same=";".join(map(str, same)) if len(parts) == 1 and len(same) > 1 else "")))
                cur += n
        else:
            other = h.ctg == arr.contig and any(h.r_en > a and h.r_st < b for a, b, _ in arr.others)
            out.append((qa, piece("other_integron" if other else "elsewhere", qb - qa, 0, ra, rb, h.strand, ident)))
    i = 0
    while i < L:
        if covered[i]:
            i += 1
            continue
        j = i
        while j < L and not covered[j]:
            j += 1
        if j - i >= MIN_EVENT:
            out.append((i, dict(piece("new", j - i, identity=0), seq=seq[i:j])))
        i = j
    return [p for _, p in sorted(out, key=lambda t: t[0])]


class NewPieces:
    """Clusters of the sequences that map nowhere in the genome."""

    def __init__(self):
        self.reps, self.count = [], collections.Counter()

    def add(self, seq):
        for k, r in enumerate(self.reps):
            a, b = sorted((len(seq), len(r)))
            if a < 0.9 * b:
                continue
            if edlib.align(seq, r, mode="NW", task="distance", k=int(0.05 * b))["editDistance"] != -1:
                self.count[k] += 1
                return k
        self.reps.append(seq)
        self.count[len(self.reps) - 1] += 1
        return len(self.reps) - 1


def run_case(case, a, elements, integrons, genomes, records):
    arr = Array(case, elements, integrons)
    g = genomes[case["genome"]]
    fasta = g["genome_fasta"]
    bam = fasta[:-3] + ".nc.bam"
    ref = read_fasta(fasta)[arr.contig]
    lo, hi = case["core"]
    reads = []
    with pysam.AlignmentFile(bam) as b:
        for r in b.fetch(arr.contig, max(0, arr.start - PAD), arr.end + PAD):
            if r.is_secondary or r.is_supplementary or r.is_unmapped:
                continue
            reads.append((r.query_name, r.reference_start + 1, r.reference_end, read_events(r, arr)))
    bp = collections.Counter()
    for _, _, _, ev in reads:
        for t, c1, c2, n, s in ev:
            bp[c1] += 1
            if t == "DEL":
                bp[c2] += 1
    arr.set_cuts(bp)
    aligner = mappy.Aligner(fasta, preset="map-hifi", best_n=50)
    new = NewPieces()
    recs = [r for r in records if r["genome_id"] == case["genome"] and r["integron"] == case["integron"]]

    def record_of(t, c1, c2, n):
        for r in recs:
            if r["type"] != t:
                continue
            if t == "INS" and abs(int(r["start"]) - c1) <= 20 and abs(int(r["inserted_bp"]) - n) <= 0.05 * n:
                return r
            if t == "DEL" and abs(int(r["start"]) - 1 - c1) <= 20 and abs(int(r["removed_bp"]) - n) <= 0.05 * n:
                return r
        return None

    read_rows, alleles, events = [], collections.OrderedDict(), collections.Counter()
    for name, rs, re_, ev in reads:
        snapped = [(t, arr.snap(c1), arr.snap(c2), n, s) for t, c1, c2, n, s in ev]
        for t, c1, c2, n, s in snapped:
            events[(t, c1, c2, int(round(n, -1)))] += 1
        spans = rs <= lo and re_ >= hi
        key = ""
        if spans:
            # walk the core on the reference, apply the events of this read
            pieces, cur = [], lo
            for t, c1, c2, n, s in sorted(e for e in snapped if lo - 1 <= e[1] and e[2] <= hi):
                if c1 >= cur:
                    pieces += [piece("ref", y - x + 1, u, x, y) for x, y, u in arr.split(cur, c1)]
                rec = record_of(t, c1, c2, n)
                rid = rec["record_uid"].split("|")[1] if rec else ""
                if t == "INS":
                    for p in decompose(s, aligner, arr):
                        if p["kind"] == "new":
                            p["unit"] = new.add(p.pop("seq")) + 1
                        p["record"] = rid
                        pieces.append(p)
                    cur = c1 + 1
                else:
                    pieces.append(piece("deleted", 0, 0, c1 + 1, c2, record=rid))
                    cur = c2 + 1
            if cur <= hi:
                pieces += [piece("ref", y - x + 1, u, x, y) for x, y, u in arr.split(cur, hi)]
            if arr.d == -1:
                pieces = pieces[::-1]
            # the allele = the pieces from attI outward (what lies on the intI side of attI is the same in all)
            body = [p for p in pieces
                    if not (p["kind"] == "ref" and p["unit"] == 0 and (p["s"] - arr.attI) * arr.d <= 0)]
            key = " ".join(piece_label(p, arr) for p in body)
            alleles.setdefault(key, []).append((name, body))
        read_rows.append([case["panel"], case["genome"], case["integron"], name, rs, re_, int(spans),
                          ";".join(f"{t}:{c1}:{n}" for t, c1, c2, n, s in snapped), key])
    return arr, ref, read_rows, alleles, events, new, recs


def piece_label(p, arr):
    kind, u = p["kind"], p["unit"]
    if kind in ("ref", "copy"):
        a, b = arr.units.get(u, (0, 0))
        part = "" if u == 0 or (p["e"] - p["s"] + 1) >= 0.9 * (b - a + 1) else "part"
        if kind == "copy":
            return f"+{u}{part}"
        return f"{u}{part}" if u else "flank"
    if kind == "deleted":
        return "del(" + ",".join(str(x[2]) for x in arr.split(p["s"], p["e"]) if x[2]) + ")"
    if kind == "new":
        return f"+new{u}"
    return f"+{kind}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", default=W_DEFAULT)
    ap.add_argument("--release", default=RELEASE_DEFAULT)
    ap.add_argument("--out", default=OUT_DEFAULT)
    a = ap.parse_args()
    os.makedirs(f"{a.out}/work", exist_ok=True)
    elements = tsv(f"{a.work}/integron_elements.tsv")
    integrons = tsv(f"{a.work}/integrons.tsv")
    records = tsv(f"{a.work}/cassette_records.tsv")
    genomes = {g["genome_id"]: g for g in tsv(f"{a.release}/genomes.tsv")}

    piece_rows, feat_rows, read_rows, event_rows, summary = [], [], [], [], []
    proteins, new_fa = {}, {}
    cases = []
    for case in CASES:
        arr, ref, rr, alleles, events, new, recs = run_case(case, a, elements, integrons, genomes, records)
        read_rows += rr
        cases.append((case, arr, ref, rr, alleles, events, new, recs))
        for st, en, strand, tag, ann in arr.orfs + [arr.inti]:
            nt = ref[st - 1:en]
            proteins[tag] = translate(revcomp(nt) if strand == -1 else nt)
        for k, s in enumerate(new.reps):
            new_fa[f"{case['panel']}_new{k + 1}"] = s

    # genes of the new pieces, attC in the new pieces, weak attC-like sites, Pfam names of every protein
    finder = pyrodigal.GeneFinder(meta=True)
    new_genes = collections.defaultdict(list)
    for name, s in new_fa.items():
        for k, gene in enumerate(finder.find_genes(s.encode())):
            tag = f"{name}_orf{k + 1}"
            new_genes[name].append((gene.begin, gene.end, gene.strand, tag))
            proteins[tag] = gene.translate().rstrip("*")
    W = f"{a.out}/work"
    with open(f"{W}/new_pieces.fna", "w") as fo:
        for name, s in new_fa.items():
            fo.write(f">{name}\n{s}\n")
    with open(f"{W}/regions.fna", "w") as fo:
        for name, s in new_fa.items():
            fo.write(f">{name}\n{s}\n")
        for case, arr, ref, *_ in cases:
            fo.write(f">{case['panel']}_region\n{ref[max(0, arr.start - PAD - 1):arr.end + PAD]}\n")
    with open(f"{W}/proteins.faa", "w") as fo:
        for name, s in proteins.items():
            fo.write(f">{name}\n{s}\n")

    def cm_hits(fasta, tbl, extra):
        subprocess.run([CMSEARCH, "--cpu", "4", *extra, "--tblout", tbl, ATTC_CM, fasta], check=True,
                       stdout=subprocess.DEVNULL)
        hits = collections.defaultdict(list)
        for line in open(tbl):
            if not line.startswith("#"):
                f = line.split()
                s, e = sorted((int(f[7]), int(f[8])))
                hits[f[0]].append((s, e, 1 if f[9] == "+" else -1, float(f[14])))
        return hits

    new_attc = cm_hits(f"{W}/new_pieces.fna", f"{W}/new_attc.tbl", ["-Z", "6", "-E", "1"]) if new_fa else {}
    # weak attC-like sites: the full CM search without the HMM filters, >= WEAK_BITS bits, on the strand of the
    # array's attC sites, where no attC is called
    sens = cm_hits(f"{W}/regions.fna", f"{W}/weak_attc.tbl", ["--max", "-Z", "0.01", "-E", "10"])
    subprocess.run([HMMSEARCH, "--cut_ga", "--cpu", "8", "--domtblout", f"{W}/pfam.domtbl", PFAM, f"{W}/proteins.faa"],
                   check=True, stdout=subprocess.DEVNULL)
    pfam = {}
    for line in open(f"{W}/pfam.domtbl"):
        if not line.startswith("#"):
            f = line.split()
            if f[0] not in pfam or float(f[13]) > pfam[f[0]][1]:
                pfam[f[0]] = (f[3], float(f[13]))

    def weak_of(name, strand, called, offset=0):
        out = []
        for s, e, st, bits in sens.get(name, []):
            s, e = s + offset, e + offset
            if st == strand and bits >= WEAK_BITS and not any(e >= c[0] and s <= c[1] for c in called):
                out.append((s, e, st))
        return out

    for case, arr, ref, rr, alleles, events, new, recs in cases:
        P = case["panel"]
        astr = 1 if sum(c[2] for c in arr.attc) > 0 else -1
        arr.weak = weak_of(f"{P}_region", astr, arr.attc, max(0, arr.start - PAD - 1))
        n_span = sum(len(v) for v in alleles.values())
        ref_key = next((k for k in alleles if "+" not in k and "del" not in k), None)
        order = sorted(alleles, key=lambda k: (k != ref_key, -len(alleles[k])))
        summary.append(f"panel {P}: {case['genome']} {case['integron']}, {len(arr.attc)} attC, "
                       f"{arr.end - arr.start + 1} bp, attI cut after {arr.attI}, array "
                       f"{'right' if arr.d == 1 else 'left'} of intI, cuts from read breakpoints {arr.extra} "
                       f"(weak attC within {SNAP + 10} bp: "
                       f"{[int(any(abs((w[1] if astr == 1 else w[0]) - c) <= SNAP + 10 for w in arr.weak)) for c in arr.extra]}); "
                       f"reads spanning the core {case['core'][0]}-{case['core'][1]}: {n_span}, alleles {len(alleles)}")

        def native(u):
            """Reads that span unit u at its own place in the array, and how many of them lack it."""
            ua, ub = arr.units[u]
            span = lost = 0
            for r in rr:
                if int(r[4]) <= ua - 50 and int(r[5]) >= ub + 50:
                    span += 1
                    for ev in filter(None, r[7].split(";")):
                        t, c1, n = ev.split(":")
                        if t == "DEL" and int(c1) + 1 <= ua + SNAP and int(c1) + int(n) >= ub - SNAP:
                            lost += 1
                            break
            return span, lost

        g = recs[0] if recs else {}
        const = [P, case["genome"], case["integron"], g.get("phylum", ""), g.get("genus", ""), len(arr.attc)]
        for row, key in enumerate(order):
            members = alleles[key]
            name, body = members[0]
            summary.append(f"  allele {row} n={len(members)}: {key}")
            # the intI gene, the same in every row
            x_inti = sorted((arr.x(arr.inti[0] - 1), arr.x(arr.inti[1])))
            piece_rows.append(const + [row, key, len(members), n_span, -1, x_inti[0], x_inti[1], "intI", 0,
                                       arr.inti[0], arr.inti[1], 1, 1.0, "", "", "", "", ""])
            feat_rows.append([P, row, -1, "intI", x_inti[0], x_inti[1], arr.inti[2] * arr.d, arr.inti[3],
                              pfam.get(arr.inti[3], ("",))[0]])
            x = 0
            for i, p in enumerate(body):
                kind, n, s, e, st = p["kind"], p["n"], p["s"], p["e"], p["strand"]
                rec = next((r for r in recs if r["record_uid"].endswith("|" + p["record"])), None) \
                    if p["record"] else None
                nat = native(p["unit"]) if kind == "copy" else ("", "")
                piece_rows.append(const + [row, key, len(members), n_span, i, x, x + n, kind, p["unit"], s, e, st,
                                           p["identity"], p["record"], rec["af"] if rec else "", p["same"], *nat])
                if kind == "copy":
                    summary.append(f"    copy of unit {p['unit']} ({s}-{e}, identity {p['identity']}, same sequence "
                                   f"in units [{p['same'] or p['unit']}]): its own place is spanned by {nat[0]} "
                                   f"reads, {nat[1]} of them lack it")
                if kind in ("ref", "copy", "copy_outside_units"):
                    Lp = e - s + 1

                    def tx(ga, gb):
                        """Genome interval inside [s, e] -> x interval of this row."""
                        oa, ob = ga - s, gb - s + 1
                        if st * arr.d == -1:
                            oa, ob = Lp - ob, Lp - oa
                        return x + round(oa * n / Lp), x + round(ob * n / Lp)

                    for ftype, items, least in (("orf", arr.orfs, 30), ("attC", arr.attc, 20),
                                                ("attC_weak", arr.weak, 20)):
                        for it in items:
                            ga, gb = max(it[0], s), min(it[1], e)
                            if gb - ga + 1 >= least:
                                xa, xb = tx(ga, gb)
                                tag = it[3] if ftype == "orf" else ""
                                feat_rows.append([P, row, i, ftype, xa, xb, it[2] * st * arr.d, tag,
                                                  pfam.get(tag, ("",))[0]])
                elif kind == "new":
                    nm = f"{P}_new{p['unit']}"
                    Ln = len(new_fa[nm])

                    def tn(qa, qb):
                        oa, ob = (qa - 1, qb) if arr.d == 1 else (Ln - qb, Ln - qa + 1)
                        return x + round(oa * n / Ln), x + round(ob * n / Ln)

                    called = new_attc.get(nm, [])
                    for oa, ob, ostr, tag in new_genes[nm]:
                        feat_rows.append([P, row, i, "orf", *tn(oa, ob), ostr * arr.d, tag, pfam.get(tag, ("",))[0]])
                    for ftype, items in (("attC", [c for c in called if c[2] == astr]),
                                         ("attC_weak", weak_of(nm, astr, called))):
                        for ca, cb, cst in [c[:3] for c in items]:
                            feat_rows.append([P, row, i, ftype, *tn(ca, cb), cst * arr.d, "", ""])
                x += n
        for (t, c1, c2, n), k in sorted(events.items(), key=lambda kv: kv[0][1]):
            event_rows.append([P, case["genome"], case["integron"], t, c1, c2, n, k,
                               int(any(abs(c1 - c) <= SNAP for c in arr.attc_cuts + [arr.attI])),
                               int(t == "INS" or any(abs(c2 - c) <= SNAP for c in arr.attc_cuts + [arr.attI]))])
        for k, s in enumerate(new.reps):
            nm = f"{P}_new{k + 1}"
            summary.append(f"  {nm}: {len(s)} bp, {new.count[k]} reads, attC {len(new_attc.get(nm, []))}, weak "
                           f"attC-like {len(weak_of(nm, astr, new_attc.get(nm, [])))}, genes "
                           + ", ".join(pfam.get(t[3], ("no domain",))[0] for t in new_genes[nm]))

    def out(fn, header, rows, delim=","):
        with open(f"{a.out}/{fn}", "w", newline="") as fo:
            w = csv.writer(fo, delimiter=delim)
            w.writerow(header)
            w.writerows(rows)
        print(f"{a.out}/{fn}: {len(rows)} rows")

    out("integron_haplotypes_source_data.csv",
        ["panel", "genome_id", "integron", "phylum", "genus", "n_attC", "row", "allele", "n_reads", "n_spanning_reads",
         "piece", "x_start", "x_end", "kind", "unit", "src_start", "src_end", "strand", "identity", "finddel_record",
         "af", "units_same_sequence", "reads_spanning_source_unit", "of_them_lacking_it"], piece_rows)
    out("integron_haplotypes_features_source_data.csv",
        ["panel", "row", "piece", "feature", "x_start", "x_end", "strand", "locus", "pfam"], feat_rows)
    out("integron_haplotypes_reads_source_data.csv",
        ["panel", "genome_id", "integron", "read", "ref_start", "ref_end", "spans_core", "events", "allele"], read_rows)
    out("integron_haplotypes_events.tsv",
        ["panel", "genome_id", "integron", "type", "cut_left", "cut_right", "length_bp", "n_reads",
         "left_at_attC_or_attI", "right_at_attC_or_attI"], event_rows, "\t")
    with open(f"{a.out}/integron_haplotypes_summary.txt", "w") as fo:
        fo.write("\n".join(summary) + "\n")
    print("\n".join(summary))


if __name__ == "__main__":
    main()
