#!/usr/bin/env python3
"""Stratified IS polymorphisms on a REAL genome: half of the events INSIDE giant genes, half outside (2026-11-20).

Question (Omnitrophota giant-gene round): real Finddel IS InDels are depleted in genes >= 2,000 aa (1 of 139 transposase-only
sites against 13.4 expected). Is that a detection effect? This simulator measures Finddel's recall for IS insertions and IS
deletions placed inside giant genes against the same events placed elsewhere in the same genome.

Design (population model of bench/simulate_is_family.py --cells, reused function by function; that script is untouched):
  * backbone = a real genome FASTA (the sequence is kept as it is: its real IS copies and its giant genes' own repeats are the
    realistic background); the analysed contig is renamed to --name;
  * IS families = REAL IS sequences (--is-fasta, e.g. the 1,297 / 1,320 / 2,016 bp transposase-only events of the real calls);
    each inserted copy is a family consensus mutated by a divergence uniform in [0, --is-div], random strand;
  * four classes of events, each with its own count: IS insertions (a copy present in some cells only) and IS deletions (a copy
    present in the reference, absent in some cells), each INSIDE a gene >= --giant-aa (position uniform over the giant-gene bp,
    so internally repeated parts are sampled in proportion to their length) or OUTSIDE every gene >= --giant-aa
    (>= --outside-margin bp from it). An IS deletion needs a copy in the reference: the copy is inserted into the backbone at
    the sampled position (inside a giant gene for the giant stratum) and the carrier cells lack it. Events are >= --min-spacing bp apart;
  * K equal-frequency cells, every event carried by m cells, m uniform in [round(lo*K), round(hi*K)] (AF = m / K, 0.1-0.3);
  * reads: the population at --depth with the susan read lengths, plus --foreign novel genomes (150 kb) carrying the families
    (single copy, tandem pair, inverted pair each, host-copy-like at <= 0.3 % divergence) at --foreign-depth (as the stress test).
Outputs in --out (1-based closed coordinates of the NEW reference; INS start = end = the base before the insertion):
  ref.fa (the contig Finddel gets as --ref), contig.txt, reads.fq, truth.tsv (the standard columns + family, cells, stratum, gene,
  gene_aa, gene_len, rel_pos, ev_kind, orig_pos), repeats.tsv (the inserted IS copies), cells.fa, layout.tsv, genome.fa, giant_genes.tsv.
Usage: python bench/simulate_giant_is.py --genome-fa G.fa --contig-in HEADER --name ID --genes genes_ID.tsv --is-fasta real_IS.fa
         --out DIR --depth 92 --seed 1 --read-lengths susan_read_lengths.txt [--n-ins-giant 15 --n-del-giant 15 --n-ins-out 15 --n-del-out 15]
Strata labels in truth.tsv: giant (>= --giant-aa, any), and per event gene_aa so that >= 5,000 / >= 10,000 aa are subsets of `giant`."""
from __future__ import annotations

import argparse
import bisect
import os
import random
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from simulate import add_read_model_arg, mutate_hifi, rand_seq, set_read_model  # noqa: E402
from simulate_is_family import _assign_cells, apply_edits, build_family_genome, rc  # noqa: E402
from simulate_repeat_insertions import mutate, write_fasta  # noqa: E402


def read_fasta_named(path, wanted):
    name, seq = None, []
    for l in open(path):
        if l.startswith(">"):
            if name == wanted:
                break
            name = l[1:].split()[0]; seq = []
        elif name == wanted:
            seq.append(l.strip())
    if name != wanted:
        raise SystemExit(f"{wanted} not in {path}")
    return "".join(seq).upper()


def read_families(path):
    fams, name = [], None
    for l in open(path):
        if l.startswith(">"):
            name = l[1:].split()[0]; fams.append([name, []])
        else:
            fams[-1][1].append(l.strip())
    return [(n, "".join(s).upper()) for n, s in fams]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome-fa", required=True)
    ap.add_argument("--contig-in", required=True, help="sequence name in --genome-fa")
    ap.add_argument("--name", required=True, help="contig name of the analysed reference (the genome id)")
    ap.add_argument("--genes", required=True, help="genes_<id>.tsv: gid start end strand aa partial (1-based closed)")
    ap.add_argument("--is-fasta", required=True, help="the IS family consensus sequences (names IS_<len>)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--depth", type=float, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--read-lengths")
    ap.add_argument("--giant-aa", type=int, default=2000)
    ap.add_argument("--n-ins-giant", type=int, default=15)
    ap.add_argument("--n-del-giant", type=int, default=15)
    ap.add_argument("--n-ins-out", type=int, default=15)
    ap.add_argument("--n-del-out", type=int, default=15)
    ap.add_argument("--min-spacing", type=int, default=1500, help="min distance between two events' positions")
    ap.add_argument("--edge", type=int, default=5000, help="min distance of an event from the contig ends")
    ap.add_argument("--outside-margin", type=int, default=500, help="an 'outside' event lies >= this far from every giant gene")
    ap.add_argument("--is-div", type=float, default=0.015)
    ap.add_argument("--cells", type=int, default=10)
    ap.add_argument("--cell-af", default="0.1,0.3")
    ap.add_argument("--foreign", type=int, default=3)
    ap.add_argument("--foreign-len", type=int, default=150000)
    ap.add_argument("--foreign-depth", type=float, default=20.0)
    ap.add_argument("--foreign-div", type=float, default=0.003)
    add_read_model_arg(ap)
    a = ap.parse_args()
    set_read_model(a.read_model)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    base = read_fasta_named(a.genome_fa, a.contig_in)
    L0 = len(base)
    families = read_families(a.is_fasta)
    fam_seq = dict(families)
    rng = random.Random(f"giantis-layout-{a.seed}-{a.name}")

    # ---- genes
    genes = []
    for i, l in enumerate(open(a.genes)):
        if i == 0:
            continue
        f = l.rstrip("\n").split("\t")
        genes.append((int(f[1]), int(f[2]), int(f[4]), f[0], f[3]))
    giant = sorted(g for g in genes if g[2] >= a.giant_aa)
    giant_pos = []                 # cumulative bp for uniform sampling: INS positions s..e-1 (base before the insertion, both flanks in the gene)
    tot = 0
    for s, e, aa, gid, st in giant:
        tot += max(0, e - s); giant_pos.append(tot)
    if tot == 0:
        raise SystemExit("no giant gene")
    all_genes_sorted = sorted(giant)

    def in_giant(p, margin=0):
        for s, e, *_ in giant:
            if s - margin <= p <= e + margin:
                return True
        return False

    def sample_giant():
        for _ in range(100000):
            u = rng.randrange(tot)
            k = bisect.bisect_right(giant_pos, u)
            s, e, aa, gid, st = giant[k]
            off = u - (giant_pos[k - 1] if k else 0)
            p = s + off                                  # 1-based base before the insertion, s <= p < e
            return p, (s, e, aa, gid, st)

    def sample_out():
        while True:
            p = rng.randrange(a.edge, L0 - a.edge)
            if not in_giant(p, a.outside_margin):
                return p, None

    # ---- positions (ORIGINAL coordinates): ins_giant, del_giant, ins_out, del_out, >= min_spacing apart
    plan = ([("INS", "giant")] * a.n_ins_giant + [("DEL", "giant")] * a.n_del_giant
            + [("INS", "out")] * a.n_ins_out + [("DEL", "out")] * a.n_del_out)
    placed = []
    sites = []
    for kind, stratum in plan:
        for _ in range(100000):
            p, g = sample_giant() if stratum == "giant" else sample_out()
            if a.edge <= p <= L0 - a.edge and all(abs(p - q) >= a.min_spacing for q in placed):
                break
        else:
            raise SystemExit("cannot place the events")
        placed.append(p)
        sites.append((p, kind, stratum, g))
    sites.sort()
    # gene of every site, also the outside ones (any gene, for the record) and the relative position along the gene
    def gene_of(p):
        for s, e, aa, gid, st in genes:
            if s <= p <= e:
                return (s, e, aa, gid, st)
        return None

    # ---- the new reference: IS-deletion copies are inserted into the backbone (reference carries them)
    items = []
    ev_meta = []
    copy_of = {}
    for p, kind, stratum, g in sites:
        fam = rng.choice(families)[0]
        pay = mutate(fam_seq[fam], rng.uniform(0, a.is_div), rng)
        if rng.random() < 0.5:
            pay = rc(pay)
        copy_of[p] = (fam, pay)
        if kind == "DEL":
            items.append((p, pay))                         # inserted after base p (0-based index p)
    new_seq, cur, rows = [], 0, []
    for p, pay in sorted(items):
        new_seq.append(base[cur:p]); st_ = sum(map(len, new_seq)) + 1
        new_seq.append(pay); rows.append((p, st_, st_ + len(pay) - 1)); cur = p
    new_seq.append(base[cur:])
    ref = "".join(new_seq)
    ins_added = sorted((p, len(pay)) for p, pay in items)

    def shift(p):          # base index p (1-based base before the position) in original coords -> new coords
        return p + sum(n for q, n in ins_added if q < p)
    del_of = {p: (s_, e_) for p, s_, e_ in rows}
    events = []
    meta = {}
    for p, kind, stratum, g in sites:
        fam, pay = copy_of[p]
        g_any = g if g else gene_of(p)
        if kind == "DEL":
            s_, e_ = del_of[p]
            ev = ("DEL", s_, e_, "", fam, "is_del")
        else:
            q = shift(p)
            ev = ("INS", q, q, pay, fam, "is_ins")
        events.append(ev)
        if g_any:
            s, e, aa, gid, st = g_any
            rel = (p - s) / max(1, e - s)
            if st == "-":
                rel = 1 - rel
            meta[ev[:3]] = (stratum, gid, aa, e - s + 1, round(rel, 3), p)
        else:
            meta[ev[:3]] = (stratum, ".", 0, 0, -1, p)
    L = len(ref)
    # ---- cells
    lo_af, hi_af = (float(x) for x in a.cell_af.split(","))
    m_lo, m_hi = max(1, round(lo_af * a.cells)), max(1, round(hi_af * a.cells))
    ev_cells, cell_events = _assign_cells(events, a.cells, m_lo, m_hi, rng)
    cell_seq = [apply_edits(ref, [(s, e) for k, s, e, *_ in cell_events[c] if k == "DEL"],
                            [(s, pay) for k, s, e, pay, *_ in cell_events[c] if k == "INS"]) for c in range(a.cells)]
    # ---- foreign genomes carrying the families (consensus sources, mutated <= foreign_div)
    sources = {fam: [seq] for fam, seq in families}
    foreign = []
    for g in range(a.foreign):
        frng = random.Random(f"giantis-foreign-{a.seed}-{g}")
        fb = rand_seq(a.foreign_len, gc=0.5, rng=frng)
        gap = min(15000, (a.foreign_len - 20000) // (3 * len(families) + 1) // 2)
        fseq, fcopies = build_family_genome(fb, families, 1, frng, a.foreign_div, min_gap=gap, edge=10000,
                                            tandem_spacer=frng.randint(0, 500), sources=sources)
        foreign.append((f"foreign{g + 1}", fseq, fcopies))
    # ---- outputs
    write_fasta(out / "ref.fa", [(a.name, ref)])
    (out / "contig.txt").write_text(a.name + "\n")
    write_fasta(out / "genome.fa", [(a.name, ref)] + [(n, s) for n, s, _ in foreign])
    write_fasta(out / "cells.fa", [(f"cell{c}", cell_seq[c]) for c in range(a.cells)])
    with open(out / "giant_genes.tsv", "w") as fh:
        fh.write("gid\tstart\tend\tstrand\taa\n")
        for s, e, aa, gid, st in giant:
            fh.write(f"{gid}\t{s}\t{e}\t{st}\t{aa}\t(original backbone coordinates)\n")
    with open(out / "truth.tsv", "w") as fh:
        fh.write("contig\tstart\tend\ttype\tsize\tins_size\taf\tseq\tallele\tfamily\tcells\tstratum\tgene\tgene_aa\tgene_len\trel_pos\tev_kind\torig_pos\n")
        crow = []
        for (k, s, e, pay, fam, src), cl in zip(events, ev_cells):
            sz = len(pay) if k == "INS" else e - s + 1
            m = meta[(k, s, e)]
            crow.append((s, e, k, sz, len(pay), pay, fam, ",".join(map(str, cl)), len(cl) / a.cells, m, src))
        for s, e, t, sz, isz, sq, fam, cl, af, m, src in sorted(crow):
            fh.write(f"{a.name}\t{s}\t{e}\t{t}\t{sz}\t{isz}\t{af:.2f}\t{sq}\t\t{fam}\t{cl}\t{m[0]}\t{m[1]}\t{m[2]}\t{m[3]}\t{m[4]}\t{src}\t{m[5]}\n")
    with open(out / "repeats.tsv", "w") as fh:
        fh.write("contig\tstart\tend\tlength\tkind\tfamily\tunit\tcopies\tdivergence\tstrand\tnote\n")
        for k, s, e, pay, fam, src in events:
            if k == "DEL":
                fh.write(f"{a.name}\t{s}\t{e}\t{e - s + 1}\tIS\t{fam}\t{len(fam_seq[fam])}\t.\t.\t.\tsimulated IS copy absent in some cells (true DEL)\n")
    with open(out / "layout.tsv", "w") as fh:
        fh.write("sequence\tstart\tend\tstrand\tarrangement\tdivergence\tstatus\tfamily\n")
        for n, _, fc in foreign:
            for s, e, st, kind, d, fam in fc:
                fh.write(f"{n}\t{s}\t{e}\t{'+' if st == 1 else '-'}\t{kind}\t{d}\tforeign\t{fam}\n")
    # ---- reads
    lens = [int(x) for x in open(a.read_lengths) if x.strip()] if a.read_lengths else None
    read_rng = random.Random(f"giantis-reads-{a.seed}-{a.name}-{a.depth}")
    frn_rng = random.Random(f"giantis-foreign-reads-{a.seed}-{a.foreign_depth}-{a.foreign}")

    def fragment(rl, src, r_):
        s = r_.randrange(0, len(src) - rl)
        r = mutate_hifi(src[s:s + rl], r_)
        return rc(r) if r_.random() < 0.5 else r

    def draw_len(r_):
        return r_.choice(lens) if lens else max(500, int(r_.lognormvariate(8.9, 0.45)))
    n = made = n_foreign = 0
    with open(out / "reads.fq", "w") as fq:
        total = int(a.depth * L)
        while made < total:
            rl = draw_len(read_rng)
            c = read_rng.randrange(a.cells); src = cell_seq[c]
            if rl >= len(src):
                continue
            r = fragment(rl, src, read_rng); n += 1; made += len(r)
            fq.write(f"@sim{n}_c{c}\n{r}\n+\n{'~' * len(r)}\n")
        for fname, fseq, _ in foreign:
            tot_ = int(a.foreign_depth * len(fseq)); got = 0
            while got < tot_:
                rl = draw_len(frn_rng)
                if rl >= len(fseq):
                    continue
                r = fragment(rl, fseq, frn_rng); n += 1; n_foreign += 1; got += len(r)
                fq.write(f"@{fname}_{n}\n{r}\n+\n{'~' * len(r)}\n")
    import collections
    cnt = collections.Counter((m[0], k) for (k, s, e), m in meta.items())
    print(f"{a.name}: backbone {L0} bp -> reference {L} bp, {len(events)} events {dict(cnt)}, {len(giant)} giant genes ({tot} bp scanned), "
          f"depth {a.depth}x ({n - n_foreign} host reads, {n_foreign} foreign), cells {a.cells}, families {[(f, len(s)) for f, s in families]}")


if __name__ == "__main__":
    main()
