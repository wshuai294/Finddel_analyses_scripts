#!/usr/bin/env python
"""Orthologs of the giant genes (>= 2,000 aa) of the seven complete Omnitrophota genomes: when orthologous giant genes
differ in length, is the difference made of repeat-unit copy number at the same arrays, or of something else?

Usage (env finddel: numpy, mappy; diamond, blastp, tblastn, trf on PATH or via the options):
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omni_complete_giant_orthologs.py \
        --out /groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-12-07_complete/orthologs --threads 4

Steps (every table is rewritten into --out; searches are cached in --out/work, --force redoes them):
 0. Genomes, gene tables (pyrodigal, bench/omnitrophota_giant_indels.py) and proteins of the seven complete genomes. The
    gene of susan2_1189_C that the contig origin splits (g01830 + g00001) is rebuilt as ONE gene `g01830+g00001`.
 1. diamond blastp all proteins vs all proteins (very-sensitive, no masking, every HSP). Per protein pair the best
    collinear HSP chain; its summed bit score is the pair score. Reciprocal best hits (RBH) per genome pair.
 2. Candidate = RBH of a giant gene in another genome (partner not truncated). The two proteins are aligned with
    blastp (-subject, e 1e-3, SEG off, composition-based statistics on = blastp default), collinear chain, overlaps
    trimmed on the alignment columns, HSPs split at gap runs >= 30 aa. Ortholog pair = the aligned segments cover
    >= 50 % of the SHORTER protein. Tier `full_length` when the alignment (first to last aligned segment) spans >= 50 %
    of BOTH proteins, `partial` when it spans less of the longer one (the partner matches one part of the giant
    gene; unaligned extra array units inside the span do not make a pair partial). Synteny support = RBH of the 5 genes on
    each side that lie within 10 genes of the partner. tblastn of every giant protein against the other genomes looks
    for counterparts split over several adjacent genes (collinear HSPs, genomic gaps <= 20 kb).
 3. Per pair every unaligned stretch pair between consecutive aligned segments is a candidate block; blocks >= 30 aa
    are listed and classified with TRF (2 7 7 80 10 50 2000) on the gene nucleotides and with the copies of the extra
    sequence (blastp of the block against both proteins, e 1e-5):
       array_copy_number   >= 50 % of the block in a TRF array (unit >= 9 nt), or >= 50 % of it has a copy ADJACENT to
                           it (same protein) or to its insertion point (the other protein); also at a terminus
       terminal            other difference at the N or C terminus (extension, or fusion with a neighbour)
       dispersed_repeat    >= 50 % of it has a copy in either protein, none adjacent
       replacement         both proteins have >= 30 unaligned aa there, of similar length (ratio <= 1.5), no array
       unique_insertion    none of the above
    Pairs >= 80 % identical are also aligned at the nucleotide level (minimap2 asm20 through mappy): every indel
    >= 30 nt, its TRF array, and the identity of the extra sequence to the sequence next to it (edlib).
    Internal repeats of a protein = off-diagonal blastp hits of its 200 aa windows (step 100) against the whole
    protein (BLAST drops HSPs that the identity HSP envelops, so the protein cannot simply be aligned to itself).
 4. Summary per pair and over pairs; the arrays that vary within populations (Finddel records) against the blocks.
 5. The same with the non-truncated genes of the linear Omnitrophota contigs as partners (secondary set, separate
    files `secondary_*`, never mixed into the complete-genome numbers).

Coordinates: protein positions 1-based closed (aa); gene nucleotide positions 1-based in the gene sense; genome
positions 1-based closed.
"""
import argparse
import collections
import csv
import math
import os
import subprocess
import sys

import numpy as np

B = '/groups/banfield/projects/multienv/findel/'
G20 = B + 'omnitrophota_giant/2026-11-20/'
LIN = B + 'omnitrophota_giant/2026-11-23_linear/'
LIN2 = B + 'omnitrophota_giant/2026-11-24_giant_hunt_linear/genes/'
VCF = B + 'release/complete_indels_2026-11-24/vcf/mine/%s.findel.vcf'
COMPLETE = ['soil_2_450_C', 'soil_2_2063_C', 'susan2_163_C', 'susan2_1096_C', 'susan_543_C', 'susan2_1189_C',
            'susan2_1125_C']
GENUS = {'soil_2_450_C': 'VGKK01', 'soil_2_2063_C': 'Gygaellales (no genus)', 'susan2_163_C': 'FEN-1322',
         'susan2_1096_C': 'FEN-1322', 'susan2_1125_C': 'UBA6249', 'susan2_1189_C': 'JAJYOP01',
         'susan_543_C': 'JAJYOP01'}
EXPECT_GE2000 = {'soil_2_450_C': 4, 'soil_2_2063_C': 2, 'susan2_163_C': 15, 'susan2_1096_C': 7, 'susan_543_C': 3,
                 'susan2_1189_C': 4, 'susan2_1125_C': 5}
SAME_STRAIN = {'susan_543_C', 'susan2_1189_C'}
JOIN = ('susan2_1189_C', 'g01830', 'g00001', 'g01830+g00001')   # one gene split by the contig origin
# population InDels that are copy-number changes of a tandem array inside a giant gene (Finddel records, VCF INFO
# TANDEM_REPEAT / TR_CLASS; susan_543_C INS_1 has no tag: the array is taken from this script's TRF at POS)
POP = [('susan_543_C', 'findel_INS_1'), ('susan2_1189_C', 'findel_INS_1_a2'), ('susan2_1096_C', 'findel_INS_92'),
       ('susan2_1125_C', 'findel_INS_61'), ('susan2_1125_C', 'findel_INS_62_a1'), ('susan2_163_C', 'findel_INS_30'),
       ('susan2_163_C', 'findel_DEL_53')]
MIN_AA = 2000
MIN_BLOCK = 30
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
csv.field_size_limit(10 ** 9)


def rc(s):
    return s[::-1].translate(COMP)


def read_fa(p):
    d, name, buf = collections.OrderedDict(), None, []
    for l in open(p):
        if l[0] == '>':
            if name is not None:
                d[name] = ''.join(buf)
            name, buf = l[1:].split()[0], []
        else:
            buf.append(l.strip())
    if name is not None:
        d[name] = ''.join(buf)
    return d


def write_fa(p, items):
    with open(p, 'w') as f:
        for n, s in items:
            f.write('>%s\n' % n)
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + '\n')


def wtsv(p, rows, cols):
    with open(p, 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, '') for c in cols])


def run(cmd, log, **kw):
    log.write(cmd + '\n')
    log.flush()
    subprocess.run(cmd, shell=True, check=True, **kw)


def run_many(cmds, n, log):
    """Run shell commands, at most n at a time."""
    live = []
    for c in cmds:
        log.write(c + '\n')
        log.flush()
        live.append(subprocess.Popen(c, shell=True))
        while len(live) >= n:
            live = [p for p in live if p.poll() is None]
            if len(live) >= n:
                live[0].wait()
    for p in live:
        p.wait()


class Gene(object):
    __slots__ = ('genome', 'gid', 'start', 'end', 'strand', 'aa', 'partial', 'idx', 'parts')

    @property
    def pid(self):
        return self.genome + '|' + self.gid


class Genome(object):
    """One contig: sequence, genes in genome order, proteins. `circular` decides how neighbours wrap."""

    def __init__(self, gid, fasta, genes_tsv, prot, circular):
        self.gid, self.fasta, self.circular = gid, fasta, circular
        self.seq = list(read_fa(fasta).values())[0].upper()
        self.genes = []
        for r in csv.DictReader(open(genes_tsv), delimiter='\t'):
            g = Gene()
            g.genome, g.gid, g.start, g.end = gid, r['gid'], int(r['start']), int(r['end'])
            g.strand, g.aa, g.partial, g.parts = int(r['strand']), int(r['aa']), int(r['partial']), None
            self.genes.append(g)
        self.prot = prot

    def finish(self):
        self.genes.sort(key=lambda g: (g.start if g.parts is None else g.parts[0][0]))
        for i, g in enumerate(self.genes):
            g.idx = i
        self.by = {g.gid: g for g in self.genes}

    def gene_nt(self, g):
        """Gene nucleotides in the gene sense (stop codon included when the gene has one)."""
        if g.parts:
            s = ''.join(self.seq[a - 1:b] for a, b in g.parts)
        else:
            s = self.seq[g.start - 1:g.end]
        return s if g.strand == 1 else rc(s)

    def to_gene_nt(self, g, pos):
        """Genome position -> 1-based gene-sense nucleotide (None outside the gene)."""
        if g.parts:
            off = 0
            for a, b in g.parts:
                if a <= pos <= b:
                    return off + pos - a + 1
                off += b - a + 1
            return None
        if not g.start <= pos <= g.end:
            return None
        return pos - g.start + 1 if g.strand == 1 else g.end - pos + 1

    def truncated(self, g):
        return bool(g.partial) or (not self.circular and (g.start <= 3 or g.end >= len(self.seq) - 2))

    def dist(self, i, j):
        d = abs(i - j)
        return min(d, len(self.genes) - d) if self.circular else d

    def flank(self, g, side, n=5):
        out = []
        for k in range(1, n + 1):
            i = g.idx + side * k
            if self.circular:
                i %= len(self.genes)
            elif i < 0 or i >= len(self.genes):
                break
            out.append(self.genes[i])
        return out


def load_complete(log):
    prot = read_fa(G20 + 'proteins.faa')
    gen = collections.OrderedDict()
    for g in COMPLETE:
        fa = B + 'batch/%s/genomes/%s/%s.fa' % ('soil' if g.startswith('soil') else 'mine', g, g)
        G = Genome(g, fa, G20 + 'genes_%s.tsv' % g, {k.split('|')[1]: v.rstrip('*') for k, v in prot.items()
                                                    if k.split('|')[0] == g}, True)
        n = sum(1 for x in G.genes if x.aa >= MIN_AA)
        assert n == EXPECT_GE2000[g], (g, n)
        if g == JOIN[0]:
            a = [x for x in G.genes if x.gid == JOIN[1]][0]
            b = [x for x in G.genes if x.gid == JOIN[2]][0]
            assert a.strand == b.strand == 1 and a.end == len(G.seq) and b.start == 1
            j = Gene()
            j.genome, j.gid, j.start, j.end, j.strand = g, JOIN[3], a.start, b.end, 1
            j.aa, j.partial, j.parts = a.aa + b.aa, 0, [(a.start, a.end), (b.start, b.end)]
            G.prot[j.gid] = G.prot.pop(a.gid) + G.prot.pop(b.gid)
            assert len(G.prot[j.gid]) == j.aa == 60734, len(G.prot[j.gid])
            G.genes = [x for x in G.genes if x.gid not in (a.gid, b.gid)] + [j]
        G.finish()
        gen[g] = G
        log.write('# %s: %d genes, %d >= %d aa (table count %d)\n' % (
            g, len(G.genes), sum(1 for x in G.genes if x.aa >= MIN_AA), MIN_AA, EXPECT_GE2000[g]))
    return gen


def load_linear(log):
    """Linear Omnitrophota contigs (secondary partners). Byte-identical copies (`_gg_`) are not in these folders."""
    gen = collections.OrderedDict()
    tax = {}
    for r in csv.DictReader(open(B + 'batch/linear/manifest.tsv'), delimiter='\t'):
        tax[r['genome_id']] = r['classification']
    prot = read_fa(LIN + 'proteins.faa')
    byg = collections.defaultdict(dict)
    for k, v in prot.items():
        byg[k.split('|')[0]][k.split('|')[1]] = v.rstrip('*')
    for d in (LIN, LIN2):
        for f in sorted(os.listdir(d)):
            if not (f.startswith('genes_') and f.endswith('.tsv')):
                continue
            g = f[6:-4]
            fa = B + 'batch/linear/genomes/%s/%s.fa' % (g, g)
            if g in gen or not os.path.exists(fa):
                log.write('# linear %s skipped (%s)\n' % (g, 'duplicate' if g in gen else 'no FASTA'))
                continue
            if d == LIN2:
                for k, v in read_fa(d + 'proteins_%s.faa' % g).items():
                    byg[g][k.split('|')[1]] = v.rstrip('*')
            G = Genome(g, fa, d + f, byg[g], False)
            G.finish()
            G.tax = tax.get(g, '')
            gen[g] = G
    return gen


# ---------------------------------------------------------------- chaining
def chain(h, pen=2.0, cap=3000, maxgap=None):
    """Best collinear chain of HSPs h = [(qs, qe, ss, se, bits, ...)]. Two HSPs may overlap by less than half of the
    shorter one (the later one is then discounted by the overlap); a change of diagonal costs pen * log2(1 + shift)
    bits, so that among equal alternatives the in-register HSP is taken. Returns (score, indices in chain order)."""
    if not h:
        return 0.0, []
    idx = sorted(range(len(h)), key=lambda i: -h[i][4])[:cap]
    idx.sort(key=lambda i: (h[i][0], h[i][2]))
    qs = np.array([h[i][0] for i in idx], float)
    qe = np.array([h[i][1] for i in idx], float)
    ss = np.array([h[i][2] for i in idx], float)
    se = np.array([h[i][3] for i in idx], float)
    sc = np.array([h[i][4] for i in idx], float)
    ln = np.minimum(qe - qs, se - ss) + 1
    dg = ss - qs
    best, prev = sc.copy(), -np.ones(len(idx), int)
    for i in range(1, len(idx)):
        ov = np.maximum(np.maximum(qe[:i] - qs[i] + 1, se[:i] - ss[i] + 1), 0)
        ok = (qs[:i] < qs[i]) & (ss[:i] < ss[i]) & (qe[:i] < qe[i]) & (se[:i] < se[i]) & (ov < 0.5 * ln[i]) & \
             (ov < 0.5 * ln[:i])
        if maxgap is not None:
            ok &= (ss[i] - se[:i]) <= maxgap
        if not ok.any():
            continue
        cand = np.where(ok, best[:i] + sc[i] * (1 - ov / ln[i]) - pen * np.log2(1 + np.abs(dg[:i] - dg[i])), -1e18)
        k = int(cand.argmax())
        if cand[k] > sc[i]:
            best[i], prev[i] = cand[k], k
    k = int(best.argmax())
    score, out = float(best[k]), []
    while k >= 0:
        out.append(idx[k])
        k = int(prev[k])
    return score, out[::-1]


def union_len(iv):
    n, end = 0, 0
    for a, b in sorted(iv):
        if b > end:
            n += b - max(a - 1, end)
            end = b
    return n


def overlap_len(a0, a1, iv):
    """bp of [a0, a1] covered by the union of intervals iv."""
    return union_len([(max(a0, x), min(a1, y)) for x, y in iv if y >= a0 and x <= a1])


# ---------------------------------------------------------------- step 1: all vs all
def diamond_all(tag, qfa, dfa, work, threads, log, force, diamond):
    out = '%s/%s.dmnd.tsv' % (work, tag)
    if force or not os.path.exists(out):
        run('%s makedb --in %s -d %s/%s.db --quiet' % (diamond, dfa, work, tag), log)
        run('%s blastp -q %s -d %s/%s.db -o %s.tmp --very-sensitive -e 1e-5 --max-target-seqs 200 --max-hsps 0 '
            '--masking 0 -p %d --quiet --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore '
            'qlen slen && mv %s.tmp %s' % (diamond, qfa, work, tag, out, threads, out, out), log)
    return out


def pair_scores(path, keep_q=None):
    """diamond table -> {(q, s): (chain score, q cover, s cover, identity, n HSP)} (self pairs dropped)."""
    hs, ql, sl = collections.defaultdict(list), {}, {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == f[1] or (keep_q is not None and f[0] not in keep_q):
            continue
        hs[(f[0], f[1])].append((int(f[4]), int(f[5]), int(f[6]), int(f[7]), float(f[9]), float(f[2]), int(f[3])))
        ql[f[0]], sl[f[1]] = int(f[10]), int(f[11])
    out = {}
    for (q, s), h in hs.items():
        sc, ch = chain(h)
        qa = union_len([(h[i][0], h[i][1]) for i in ch])
        sa = union_len([(h[i][2], h[i][3]) for i in ch])
        idn = sum(h[i][5] * h[i][6] for i in ch) / max(1, sum(h[i][6] for i in ch))
        out[(q, s)] = (sc, qa / ql[q], sa / sl[s], idn, len(ch), qa, sa)
    return out


def best_per_genome(sc):
    """{q: {target genome: (s, score)}} from pair scores."""
    best = collections.defaultdict(dict)
    for (q, s), v in sc.items():
        tg = s.split('|')[0]
        if tg == q.split('|')[0]:
            continue
        if tg not in best[q] or v[0] > best[q][tg][1]:
            best[q][tg] = (s, v[0])
    return best


# ---------------------------------------------------------------- step 3 helpers: pair alignment
def blast_pair(qfa, sfa, out, log, blastp, evalue='1e-3', extra=''):
    run('%s -query %s -subject %s -evalue %s -seg no %s -max_hsps 5000 -outfmt "6 qseqid sseqid qstart qend sstart '
        'send bitscore pident length nident qseq sseq" > %s.tmp && mv %s.tmp %s' % (
            blastp, qfa, sfa, evalue, extra, out, out, out), log)


def read_blast(out):
    rows = []
    for l in open(out):
        f = l.rstrip('\n').split('\t')
        rows.append((int(f[2]), int(f[3]), int(f[4]), int(f[5]), float(f[6]), float(f[7]), int(f[8]), int(f[9]),
                     f[10], f[11], f[0], f[1]))
    return rows


def segments(h, ch):
    """Chain -> aligned segments [(qs, qe, ss, se, n identical, n columns)], overlaps trimmed column by column from the
    head of the later HSP, HSPs split at gap runs >= MIN_BLOCK columns."""
    segs, lq, ls = [], 0, 0
    for i in ch:
        qs, qe, ss, se, _, _, _, _, qa, sa = h[i][:10]
        qp, sp = qs - 1, ss - 1
        cur, gap = None, 0          # cur = [qs, qe, ss, se, nid, ncol]
        for a, b in zip(qa, sa):
            if a != '-':
                qp += 1
            if b != '-':
                sp += 1
            if a == '-' or b == '-':
                gap += 1
                if gap == MIN_BLOCK and cur is not None:
                    segs.append(tuple(cur))
                    cur = None
                continue
            gap = 0
            if qp <= lq or sp <= ls:      # still inside what the previous HSP aligned
                continue
            if cur is None:
                cur = [qp, qp, sp, sp, 0, 0]
            cur[1], cur[3] = qp, sp
            cur[4] += a == b
            cur[5] += 1
        if cur is not None:
            segs.append(tuple(cur))
        if segs:
            lq, ls = segs[-1][1], segs[-1][3]
    return [s for s in segs if s[5] >= 5]


def gap_pairs(segs, qlen, slen):
    """Unaligned stretch pairs between consecutive aligned segments: (where, q0, q1, s0, s1); an empty stretch has
    q1 = q0 - 1."""
    out, pq, ps = [], 0, 0
    for k, s in enumerate(segs):
        out.append(('N_term' if k == 0 else 'internal', pq + 1, s[0] - 1, ps + 1, s[2] - 1))
        pq, ps = s[1], s[3]
    out.append(('C_term', pq + 1, qlen, ps + 1, slen))
    return out


def run_trf(tag, seqs, work, log, trf, force):
    """TRF 2 7 7 80 10 50 2000 on gene nucleotides -> {name: [(start, end, unit, copies, pct match, score)]} with
    redundant records removed (best score first; a record is dropped when > 50 % of it lies in kept records)."""
    fa, out = '%s/%s.trf.fa' % (work, tag), '%s/%s.trf.ngs' % (work, tag)
    if force or not os.path.exists(out):
        write_fa(fa, seqs)
        run('%s %s 2 7 7 80 10 50 2000 -h -ngs > %s.tmp && mv %s.tmp %s' % (trf, fa, out, out, out), log)
    raw, name = collections.defaultdict(list), None
    for l in open(out):
        if l[0] == '@':
            name = l[1:].split()[0]
            continue
        f = l.split()
        if len(f) >= 8:
            raw[name].append((int(f[0]), int(f[1]), int(f[2]), float(f[3]), float(f[5]), int(f[7])))
    res = {}
    for n, rs in raw.items():
        kept = []
        for r in sorted(rs, key=lambda r: -r[5]):
            if overlap_len(r[0], r[1], [(k[0], k[1]) for k in kept]) <= 0.5 * (r[1] - r[0] + 1):
                kept.append(r)
        res[n] = sorted(kept)
    return res


def nt2aa(a, b):
    return (a - 1) // 3 + 1, (b - 1) // 3 + 1


def classify_pair(a, b, A, Bg, work, tag, log, tools, trf_arr, pf, force):
    """Align proteins a (Gene of genome A) and b (Gene of genome Bg); return (pair summary dict, block rows)."""
    pa, pb = A.prot[a.gid], Bg.prot[b.gid]
    qfa, sfa, out = '%s/%s.q.faa' % (work, tag), '%s/%s.s.faa' % (work, tag), '%s/%s.pair.tsv' % (work, tag)
    if force or not os.path.exists(out):
        write_fa(qfa, [('A', pa)])
        write_fa(sfa, [('B', pb)])
        blast_pair(qfa, sfa, out, log, tools['blastp'])
    h = read_blast(out)
    sc, ch = chain(h, cap=4000)
    segs = segments(h, ch)
    nid, ncol = sum(s[4] for s in segs), sum(s[5] for s in segs)
    qa, sa = sum(s[1] - s[0] + 1 for s in segs), sum(s[3] - s[2] + 1 for s in segs)
    S = dict(a=a.pid, b=b.pid, a_aa=len(pa), b_aa=len(pb), len_diff_aa=len(pa) - len(pb),
             len_ratio=round(max(len(pa), len(pb)) / min(len(pa), len(pb)), 4), chain_bits=round(sc, 1),
             n_segments=len(segs), aligned_columns=ncol, identity=round(nid / max(1, ncol), 4),
             a_cov=round(qa / len(pa), 4), b_cov=round(sa / len(pb), 4),
             a_span=round((segs[-1][1] - segs[0][0] + 1) / len(pa), 4) if segs else 0,
             b_span=round((segs[-1][3] - segs[0][2] + 1) / len(pb), 4) if segs else 0)
    # candidate blocks
    cand = []
    for where, q0, q1, s0, s1 in gap_pairs(segs, len(pa), len(pb)):
        gq, gs = q1 - q0 + 1, s1 - s0 + 1
        if max(gq, gs) < MIN_BLOCK:
            continue
        cand.append(dict(where=where, q0=q0, q1=q1, s0=s0, s1=s1, gq=gq, gs=gs))
    # copies of the longer unaligned stretch of every candidate, in both proteins
    if cand:
        bq, both, bout = '%s/%s.blk.faa' % (work, tag), '%s/%s.both.faa' % (work, tag), '%s/%s.blk.tsv' % (work, tag)
        if force or not os.path.exists(bout):
            items = []
            for k, c in enumerate(cand):
                lon = 'A' if c['gq'] >= c['gs'] else 'B'
                seq = pa[c['q0'] - 1:c['q1']] if lon == 'A' else pb[c['s0'] - 1:c['s1']]
                items.append(('%d_%s' % (k, lon), seq))
            write_fa(bq, items)
            write_fa(both, [('A', pa), ('B', pb)])
            blast_pair(bq, both, bout, log, tools['blastp'], evalue='1e-5')
        hits = collections.defaultdict(list)
        for r in read_blast(bout):
            hits[r[10]].append(r)
    arrA = [(nt2aa(t[0], t[1]), t) for t in trf_arr.get(a.pid, []) if t[2] >= 9]
    arrB = [(nt2aa(t[0], t[1]), t) for t in trf_arr.get(b.pid, []) if t[2] >= 9]
    rows = []
    for k, c in enumerate(cand):
        lon = 'A' if c['gq'] >= c['gs'] else 'B'
        x0, x1 = (c['q0'], c['q1']) if lon == 'A' else (c['s0'], c['s1'])
        L, short = x1 - x0 + 1, min(c['gq'], c['gs'])
        ins_pt = c['s0'] if lon == 'A' else c['q0']          # insertion point in the other protein
        arr_own, arr_oth = (arrA, arrB) if lon == 'A' else (arrB, arrA)
        # TRF evidence
        tb, tcov = None, 0
        for (u0, u1), t in arr_own:
            o = max(0, min(x1, u1) - max(x0, u0) + 1)
            if o > tcov:
                tcov, tb = o, t
        trf_frac = overlap_len(x0, x1, [iv for iv, _ in arr_own]) / L
        to = None
        if tb is not None:
            for (u0, u1), t in arr_oth:
                if u0 - tb[2] // 3 <= ins_pt <= u1 + tb[2] // 3 and abs(t[2] - tb[2]) <= 0.1 * tb[2]:
                    if to is None or t[5] > to[5]:
                        to = t
        # copies of the block
        cov_iv, adj_iv, near, best = [], [], None, None
        for r in hits.get('%d_%s' % (k, lon), []):
            bs0, bs1, sid = r[2], r[3], r[11]
            if sid == lon:
                if abs((bs0 - (x0 + r[0] - 1))) <= 2:      # the block on itself
                    continue
                d = 0 if (bs1 >= x0 - 1 and bs0 <= x1 + 1) else min(abs(bs0 - x1), abs(x0 - bs1))
                off = abs(bs0 - (x0 + r[0] - 1))
            else:
                d = 0 if bs0 <= ins_pt <= bs1 else min(abs(bs0 - ins_pt), abs(ins_pt - bs1))
                off = None
            cov_iv.append((r[0], r[1]))
            if d <= max(L, 100):
                adj_iv.append((r[0], r[1]))
                if best is None or r[4] > best[0]:
                    best = (r[4], r[5], off, sid)
            if near is None or d < near:
                near = d
        cov, adj = union_len(cov_iv) / L, union_len(adj_iv) / L
        diff = abs(c['gq'] - c['gs'])
        if (trf_frac >= 0.5 and tb is not None) or adj >= 0.5:
            cls = 'array_copy_number'           # also at a terminus (column `where`)
        elif c['where'] != 'internal':
            cls = 'terminal'
        elif short >= MIN_BLOCK and L / short <= 1.5:
            cls = 'replacement'
        elif cov >= 0.5:
            cls = 'dispersed_repeat'
        else:
            cls = 'unique_insertion'
        ev = []
        if trf_frac >= 0.5 and tb is not None:
            ev.append('TRF')
        if adj >= 0.5:
            ev.append('adjacent_copy')
        elif cov >= 0.5:
            ev.append('dispersed_copy')
        prot_long = a if lon == 'A' else b
        doms = sorted({d for d, u0, u1 in pf.get(prot_long.pid, []) if u1 >= x0 and u0 <= x1})
        rows.append(dict(
            a=a.pid, b=b.pid, block=k + 1, where=c['where'], longer_in=a.pid if lon == 'A' else b.pid,
            a_start=c['q0'], a_end=c['q1'], a_unaligned_aa=c['gq'], b_start=c['s0'], b_end=c['s1'],
            b_unaligned_aa=c['gs'], excess_aa=diff, signed_excess_a_minus_b=c['gq'] - c['gs'],
            length_difference_block='yes' if diff >= MIN_BLOCK else 'no', cls=cls,
            repeat_evidence=';'.join(ev) or '-', trf_frac=round(trf_frac, 3),
            trf_unit_nt=tb[2] if tb is not None and tcov else '', trf_copies_longer=tb[3] if tb is not None and tcov else '',
            trf_pct_match=tb[4] if tb is not None and tcov else '',
            trf_copies_other=to[3] if to is not None else ('0' if tb is not None and tcov else ''),
            copy_cov=round(cov, 3), adjacent_copy_cov=round(adj, 3), nearest_copy_dist_aa='' if near is None else near,
            adjacent_copy_identity='' if best is None else best[1],
            period_aa_from_copy='' if best is None or best[2] is None else best[2],
            pfam_in_block=','.join(doms) if doms else (
                '-' if prot_long.pid in pf or prot_long.aa >= MIN_AA else 'not searched')))
    # per pair accounting (signed: positive = longer in a)
    acc = collections.Counter()
    absacc = collections.Counter()
    for r in rows:
        if r['length_difference_block'] == 'yes':
            acc[r['cls']] += r['signed_excess_a_minus_b']
            absacc[r['cls']] += r['excess_aa']
    for c in ('array_copy_number', 'dispersed_repeat', 'unique_insertion', 'replacement', 'terminal'):
        S['signed_' + c] = acc[c]
        S['abs_' + c] = absacc[c]
    S['n_blocks'] = sum(1 for r in rows if r['length_difference_block'] == 'yes')
    S['n_equal_length_unaligned'] = sum(1 for r in rows if r['length_difference_block'] == 'no')
    S['residual_small_gaps_aa'] = S['len_diff_aa'] - sum(acc.values()) - sum(
        r['signed_excess_a_minus_b'] for r in rows if r['length_difference_block'] == 'no')
    tot = sum(absacc.values())
    S['abs_total_blocks'] = tot
    S['share_array_copy_number'] = round(absacc['array_copy_number'] / tot, 3) if tot else ''
    return S, rows, segs


def nt_compare(a, b, A, Bg, trf_arr):
    """Nucleotide alignment of two near-identical genes (minimap2 asm20 through mappy, collinear hits): every net
    length difference >= 30 nt (CIGAR indels, and the net gap between consecutive hits or at the gene ends), with the
    TRF array at the site and the share of the extra sequence (150 nt chunks, edlib HW, identity >= 0.8) that has a
    copy in the sequence next to it (as long as the event + 50 nt on each side, in either gene)."""
    import edlib
    import mappy
    sa, sb = A.gene_nt(a), Bg.gene_nt(b)
    al = mappy.Aligner(seq=sb, preset='asm20')
    hits = [h for h in al.map(sa) if h.strand == 1]
    _, ch = chain([(h.q_st + 1, h.q_en, h.r_st + 1, h.r_en, float(h.mlen)) for h in hits], pen=0.0)
    ev, cov, nm, blen, pq, pr = [], 0, 0, 0, None, None       # nm / blen without the gaps >= 30 nt
    for i in ch:
        h = hits[i]
        if pq is not None:
            d = (h.q_st - pq) - (h.r_st - pr)       # net extra bases of a between two hits (overlaps included)
            if abs(d) >= MIN_BLOCK:
                ev.append((d, min(pq, h.q_st), min(pr, h.r_st), 'between_hits'))
        cov += h.q_en - h.q_st
        nm += h.NM
        blen += h.blen
        qp, rp = h.q_st, h.r_st
        for ln, op in h.cigar:
            if op == 1:
                if ln >= MIN_BLOCK:
                    ev.append((ln, qp, rp, 'cigar'))
                    nm -= ln
                    blen -= ln
                qp += ln
            elif op == 2:
                if ln >= MIN_BLOCK:
                    ev.append((-ln, qp, rp, 'cigar'))
                    nm -= ln
                    blen -= ln
                rp += ln
            else:
                qp += ln
                rp += ln
        pq, pr = h.q_en, h.r_en
    if ch:
        h0, h1 = hits[ch[0]], hits[ch[-1]]
        d = h0.q_st - h0.r_st
        if abs(d) >= MIN_BLOCK:
            ev.append((d, 0, 0, 'gene_start'))
        d = (len(sa) - h1.q_en) - (len(sb) - h1.r_en)
        if abs(d) >= MIN_BLOCK:
            ev.append((d, h1.q_en, h1.r_en, 'gene_end'))
    rows = []
    for d, qp, rp, how in ev:
        L = abs(d)
        own, seq, p, oth, op_ = (a, sa, qp, sb, rp) if d > 0 else (b, sb, rp, sa, qp)
        x = seq[p:p + L]
        flank = [seq[max(0, p - L - 50):p], seq[p + L:p + 2 * L + 50], oth[max(0, op_ - L - 50):op_ + L + 50]]
        n = ok = 0
        for c0 in range(0, max(1, L - 29), 150):
            c = x[c0:c0 + 150]
            if len(c) < 30:
                continue
            n += 1
            for f in flank:
                if len(f) >= len(c) and edlib.align(c, f, mode='HW', task='distance',
                                                    k=int(0.2 * len(c)))['editDistance'] >= 0:
                    ok += 1
                    break
        arr = [t for t in trf_arr.get(own.pid, []) if t[2] >= 9 and t[0] - t[2] <= p + 1 <= t[1] + t[2]]
        arr = max(arr, key=lambda t: t[5]) if arr else None
        frac = ok / n if n else 0.0
        rows.append(dict(a=a.pid, b=b.pid, how=how, extra_in=own.pid, len_nt=L, mod3=L % 3, a_gene_nt=qp + 1,
                         b_gene_nt=rp + 1, trf_unit_nt=arr[2] if arr else '', trf_copies=arr[3] if arr else '',
                         trf_pct_match=arr[4] if arr else '', units_changed=round(L / arr[2], 2) if arr else '',
                         adjacent_copy_frac=round(frac, 3),
                         cls='array_copy_number' if arr is not None or frac >= 0.5 else (
                             'unaligned_gene_end' if how in ('gene_start', 'gene_end') else 'other_internal')))
    idn = 1 - nm / blen if blen else 0
    return dict(nt_a=len(sa), nt_b=len(sb), nt_len_diff=len(sa) - len(sb), nt_aligned_a=cov,
                nt_identity=round(idn, 5), nt_hits=len(ch), nt_events_ge30=len(rows),
                nt_bp_array_copy_number=sum(r['len_nt'] for r in rows if r['cls'] == 'array_copy_number'),
                nt_bp_other_internal=sum(r['len_nt'] for r in rows if r['cls'] == 'other_internal'),
                nt_bp_unaligned_gene_end=sum(r['len_nt'] for r in rows if r['cls'] == 'unaligned_gene_end')), rows


# ---------------------------------------------------------------- main analysis for one partner set
def analyse(tag, gen, partners, work, log, tools, threads, force, pfam):
    """gen = the complete genomes (queries); partners = dict of Genome objects searched for orthologs (the complete
    genomes themselves for the primary set, the linear contigs for the secondary set)."""
    primary = partners is gen
    giants = [g for G in gen.values() for g in G.genes if g.aa >= MIN_AA]
    # step 1
    qfa = '%s/complete.faa' % work
    write_fa(qfa, [(g.pid, G.prot[g.gid]) for G in gen.values() for g in G.genes])
    if primary:
        f1 = diamond_all('c_vs_c', qfa, qfa, work, threads, log, force, tools['diamond'])
        sc = pair_scores(f1)
        fwd = rev = best_per_genome(sc)
    else:
        pfa = '%s/linear.faa' % work
        write_fa(pfa, [(g.pid, G.prot[g.gid]) for G in partners.values() for g in G.genes])
        f1 = diamond_all('c_vs_l', qfa, pfa, work, threads, log, force, tools['diamond'])
        f2 = diamond_all('l_vs_c', pfa, qfa, work, threads, log, force, tools['diamond'])
        sc = pair_scores(f1)
        fwd, rev = best_per_genome(sc), best_per_genome(pair_scores(f2))

    def rbh(q, tg):
        """Reciprocal best hit of protein q (complete genome) in target genome tg, or None."""
        b = fwd.get(q, {}).get(tg)
        if b is None:
            return None
        back = rev.get(b[0], {}).get(q.split('|')[0])
        return b[0] if back is not None and back[0] == q else None

    # how far apart the genomes are: reciprocal best hits of ALL proteins per genome pair (complete genomes only)
    gpairs = []
    if primary:
        names = list(gen)
        for i, ga in enumerate(names):
            for gb in names[i + 1:]:
                ids = [sc[(g.pid, rbh(g.pid, gb))][3] for g in gen[ga].genes if rbh(g.pid, gb)]
                gpairs.append(dict(genome_a=ga, genus_a=GENUS[ga], genome_b=gb, genus_b=GENUS[gb],
                                   genes_a=len(gen[ga].genes), genes_b=len(gen[gb].genes), n_rbh=len(ids),
                                   median_rbh_identity=round(float(np.median(ids)), 2) if ids else ''))
    # step 2: candidates = reciprocal best hits whose partner is not truncated
    cands, todo = [], []
    for g in giants:
        A = gen[g.genome]
        for tg, P in partners.items():
            if tg == g.genome:
                continue
            b = fwd.get(g.pid, {}).get(tg)
            if b is None:
                continue
            s = P.by[b[0].split('|')[1]]
            v = sc[(g.pid, b[0])]
            back = rev.get(b[0], {}).get(g.genome)
            recip = back is not None and back[0] == g.pid
            trunc = P.truncated(s)
            left = sum(1 for n in A.flank(g, -1) if rbh(n.pid, tg) and
                       P.dist(P.by[rbh(n.pid, tg).split('|')[1]].idx, s.idx) <= 10)
            right = sum(1 for n in A.flank(g, 1) if rbh(n.pid, tg) and
                        P.dist(P.by[rbh(n.pid, tg).split('|')[1]].idx, s.idx) <= 10)
            row = dict(giant=g.pid, giant_aa=g.aa, giant_genus=GENUS[g.genome], partner_genome=tg, best_hit=b[0],
                       best_hit_aa=s.aa, chain_bits_diamond=round(v[0], 1), giant_cov_diamond=round(v[1], 4),
                       partner_cov_diamond=round(v[2], 4), identity_diamond=round(v[3], 2),
                       reciprocal='yes' if recip else 'no', back_best='' if back is None else back[0],
                       partner_truncated='yes' if trunc else 'no', synteny_left=left, synteny_right=right,
                       synteny='both' if left and right else ('one' if left or right else 'none'),
                       same_strain='yes' if {g.genome, tg} == SAME_STRAIN else 'no',
                       partner_taxonomy=GENUS.get(tg, getattr(P, 'tax', '')), ortholog='no', tier='',
                       why_not=';'.join(x for x, c in (('not_reciprocal', not recip),
                                                       ('partner_truncated', trunc)) if c))
            cands.append(row)
            if recip and not trunc:
                todo.append((g, s, row))
    # TRF on the gene nucleotides of every protein that is aligned
    need = collections.OrderedDict()
    for g in giants:
        need[g.pid] = (gen[g.genome], g)
    for g, s, _ in todo:
        need[s.pid] = (partners[s.genome], s)
    trf_arr = run_trf(tag, [(p, G.gene_nt(g)) for p, (G, g) in need.items()], work, log, tools['trf'], force)
    # step 3: pairwise alignment of every candidate (a pair of two giants of complete genomes is aligned once)
    cache, order, pairs = {}, [], []
    for g, s, row in todo:
        key = tuple(sorted((g.pid, s.pid)))
        if key not in cache:
            t = '%s_%s__%s' % (tag, g.pid.replace('|', '.'), s.pid.replace('|', '.'))
            S, rows, segs = classify_pair(g, s, gen[g.genome], partners[s.genome], work, t, log, tools, trf_arr, pfam,
                                          force)
            lo, hi = sorted(((S['a_aa'], S['a_cov']), (S['b_aa'], S['b_cov'])))
            S.update(shorter_cov=lo[1], longer_cov=hi[1], same_strain=row['same_strain'], synteny=row['synteny'],
                     a_genus=GENUS[g.genome], b_taxonomy=row['partner_taxonomy'],
                     partner_set='complete' if primary else 'linear',
                     ortholog='yes' if lo[1] >= 0.5 else 'no',
                     tier='' if lo[1] < 0.5 else ('full_length' if min(S['a_span'], S['b_span']) >= 0.5 else 'partial'))
            cache[key] = (S, rows, segs, g, s)
            order.append(key)
        S = cache[key][0]
        row.update(shorter_cov_pairwise=S['shorter_cov'], longer_cov_pairwise=S['longer_cov'],
                   identity_pairwise=S['identity'], ortholog=S['ortholog'], tier=S['tier'],
                   why_not='' if S['ortholog'] == 'yes' else 'pairwise_shorter_cov_lt_0.5')
        if S['ortholog'] == 'yes':
            pairs.append((g, s, row))
    summ, blocks, ntrows, segd = [], [], [], {}
    for key in order:
        S, rows, segs, g, s = cache[key]
        if S['ortholog'] != 'yes':
            continue
        S['identity_eff'] = S['identity']
        if S['identity'] >= 0.8:
            ns, nr = nt_compare(g, s, gen[g.genome], partners[s.genome], trf_arr)
            S.update(ns)
            ntrows += nr
            # the protein chain can lose identity in an array aligned out of register: when the nucleotide alignment
            # covers >= 90 % of the gene its identity (gaps >= 30 nt left out) is the pair's identity
            if ns['nt_aligned_a'] >= 0.9 * ns['nt_a']:
                S['identity_eff'] = ns['nt_identity']
        summ.append(S)
        blocks += rows
        segd[(S['a'], S['b'])] = segs
    has = {g.pid for g, s, r in pairs}
    return dict(giants=giants, cands=cands, pairs=pairs, nohit=[g for g in giants if g.pid not in has], summ=summ,
                blocks=blocks, trf=trf_arr, ntrows=ntrows, need=need, segs=segd, sc=sc, gpairs=gpairs)


def self_repeat_frac(items, work, tag, log, tools, force, win=200, step=100):
    """Internal repeats of a protein: its 200 aa windows (step 100) against the whole protein (blastp -subject,
    e 1e-5, SEG off), hits on the window's own position dropped (offset < 5 aa). Returns
    {pid: (fraction of the protein in such hits, [(a0, a1)])}."""
    res = {}
    for pid, seq in items:
        t = '%s/%s_selfw_%s' % (work, tag, pid.replace('|', '.'))
        if force or not os.path.exists(t + '.tsv'):
            write_fa(t + '.faa', [('A', seq)])
            write_fa(t + '.win.faa', [('w%d' % i, seq[i:i + win]) for i in range(0, max(1, len(seq) - step), step)])
            blast_pair(t + '.win.faa', t + '.faa', t + '.tsv', log, tools['blastp'], evalue='1e-5')
        iv = []
        for r in read_blast(t + '.tsv'):
            w0 = int(r[10][1:])
            q0, q1 = w0 + r[0], w0 + r[1]
            if abs(r[2] - q0) >= 5:
                iv += [(q0, q1), (r[2], r[3])]
        res[pid] = (union_len(iv) / len(seq), iv)
    return res


def split_check(gen, giants, work, log, tools, threads, force):
    """tblastn of every giant protein against the other complete genomes: does a collinear locus chain cover more of
    the giant than any single gene there, over >= 2 genes (counterpart split into adjacent genes, or unannotated)?
    The contig of susan2_1189_C is rotated by 1 Mb for the search so that its origin-spanning gene is in one piece."""
    ROT = 1000000
    rows, cmds = [], []
    for tg, P in gen.items():
        fa = '%s/tbn_%s.fa' % (work, tg)
        seq = P.seq[ROT:] + P.seq[:ROT] if tg == JOIN[0] else P.seq
        out = '%s/tbn_%s.tsv' % (work, tg)
        if force or not os.path.exists(out):
            write_fa(fa, [(tg, seq)])
            write_fa('%s/tbn_%s.q.faa' % (work, tg), [(g.pid, gen[g.genome].prot[g.gid]) for g in giants
                                                     if g.genome != tg])
            cmds.append('%s -query %s/tbn_%s.q.faa -subject %s -evalue 1e-5 -seg no -db_gencode 11 -max_hsps 2000 '
                        '-outfmt "6 qseqid sseqid qstart qend sstart send bitscore pident length" > %s.tmp && '
                        'mv %s.tmp %s' % (tools['tblastn'], work, tg, fa, out, out, out))
    run_many(cmds, threads, log)
    for tg, P in gen.items():
        qs = [g for g in giants if g.genome != tg]
        out = '%s/tbn_%s.tsv' % (work, tg)
        hs = collections.defaultdict(list)
        for l in open(out):
            f = l.rstrip('\n').split('\t')
            s0, s1 = int(f[4]), int(f[5])
            strand = 1 if s1 >= s0 else -1
            hs[(f[0], strand)].append((int(f[2]), int(f[3]), min(s0, s1), max(s0, s1), float(f[6]), float(f[7])))
        L = len(P.seq)
        for g in qs:
            best = None
            for strand in (1, -1):
                h = hs.get((g.pid, strand), [])
                if not h:
                    continue
                # collinear in the protein and along the strand: flip subject coordinates on the minus strand
                hh = [(a, b, (c if strand == 1 else L - d + 1), (d if strand == 1 else L - c + 1), bits, idn)
                      for a, b, c, d, bits, idn in h]
                score, ch = chain(hh, pen=4.0, maxgap=20000)
                if best is None or score > best[0]:
                    best = (score, strand, [h[i] for i in ch])
            if best is None:
                rows.append(dict(giant=g.pid, giant_aa=g.aa, target_genome=tg, locus_cov=0, note='no tblastn hit'))
                continue
            score, strand, ch = best
            qcov = union_len([(a, b) for a, b, _, _, _, _ in ch]) / g.aa
            unrot = (lambda p: (p + ROT - 1) % L + 1) if tg == JOIN[0] else (lambda p: p)
            per = collections.Counter()
            for a, b, c, d, bits, idn in ch:
                c2, d2 = unrot(c), unrot(d)
                for t in P.genes:
                    if t.strand != strand:
                        continue
                    for p0, p1 in (t.parts or [(t.start, t.end)]):
                        if c2 <= d2:
                            o = max(0, min(d2, p1) - max(c2, p0) + 1)
                        else:                   # HSP across the real origin
                            o = max(0, min(L, p1) - max(c2, p0) + 1) + max(0, min(d2, p1) - max(1, p0) + 1)
                        if o >= 90:
                            per[t.gid] += o // 3
            top = per.most_common()
            big = [(t, n) for t, n in top if n >= 0.1 * g.aa]
            lo, hi = unrot(min(c for _, _, c, _, _, _ in ch)), unrot(max(d for _, _, _, d, _, _ in ch))
            rows.append(dict(giant=g.pid, giant_aa=g.aa, target_genome=tg, strand=strand,
                             locus_start=lo, locus_end=hi, n_hsp=len(ch), chain_bits=round(score, 1),
                             locus_cov=round(qcov, 4), genes_hit=';'.join('%s:%daa:%d' % (
                                 t, P.by[t].aa, n) for t, n in top[:6]),
                             n_genes_ge10pct=len(big),
                             aa_outside_genes=int(sum(b - a + 1 for a, b, _, _, _, _ in ch) - sum(per.values())),
                             note='split_candidate' if len(big) >= 2 else ''))
    return rows


def load_pfam():
    pf = collections.defaultdict(list)
    shift = {}
    for p in (G20 + 'pfam_giant_domains.tsv', LIN + 'pfam_giant_domains.tsv'):
        if not os.path.exists(p):
            continue
        for r in csv.DictReader(open(p), delimiter='\t'):
            pf[r['protein']].append((r['pfam'], int(r['env_from']), int(r['env_to'])))
    # the joined gene: g01830 first (12,256 aa), then g00001
    a, b, j = JOIN[0] + '|' + JOIN[1], JOIN[0] + '|' + JOIN[2], JOIN[0] + '|' + JOIN[3]
    pf[j] = list(pf.pop(a, [])) + [(d, u0 + 12256, u1 + 12256) for d, u0, u1 in pf.pop(b, [])]
    return pf


def pop_arrays(gen, trf_arr, log):
    """Arrays that vary within populations (Finddel copy-number records in giant genes) in protein coordinates."""
    out = []
    for genome, rid in POP:
        G = gen[genome]
        for l in open(VCF % genome):
            f = l.rstrip('\n').split('\t')
            if l[0] == '#' or f[2] != rid:
                continue
            info = dict(kv.split('=', 1) if '=' in kv else (kv, '1') for kv in f[7].split(';'))
            pos = int(f[1])
            gene = [g for g in G.genes if G.to_gene_nt(g, pos) is not None and g.aa >= MIN_AA]
            assert len(gene) == 1, (genome, rid, pos)
            g = gene[0]
            src, a0, a1, unit = '', None, None, None
            tag = info.get('TANDEM_REPEAT') or ''
            trc = info.get('TR_CLASS', '')
            if tag:
                iv, unit = tag.split(',')[0].split(':')[0], int(tag.split(',')[0].split(':')[1])
                a0, a1 = [int(x) for x in iv.split('-')]
                src = 'VCF TANDEM_REPEAT'
            elif trc.startswith('copy_number'):
                iv, unit = trc.split(':')[2], int(trc.split(':')[3])
                a0, a1 = [int(x) for x in iv.split('-')]
                src = 'VCF TR_CLASS'
            if a0 is not None:
                n0, n1 = sorted((G.to_gene_nt(g, a0) or G.to_gene_nt(g, pos), G.to_gene_nt(g, a1) or
                                 G.to_gene_nt(g, pos)))
            # this script's TRF array of the gene at the record (largest unit among arrays within one unit of POS)
            p = G.to_gene_nt(g, pos)
            near = [t for t in trf_arr.get(g.pid, []) if t[0] - t[2] <= p <= t[1] + t[2] and t[2] >= 9]
            t = max(near, key=lambda t: t[5]) if near else None
            if a0 is None and t is not None:
                n0, n1, unit, src = t[0], t[1], t[2], 'this script TRF at POS'
            if a0 is None and t is None:
                n0 = n1 = p
                src = 'no array found at POS'
            out.append(dict(genome=genome, record=rid, gene=g.pid, gene_aa=g.aa, pos=pos, svlen=info.get('SVLEN', ''),
                            array_source=src, array_gene_nt_start=n0, array_gene_nt_end=n1,
                            array_aa_start=nt2aa(n0, n1)[0], array_aa_end=nt2aa(n0, n1)[1], unit_nt=unit or '',
                            trf_here_unit_nt=t[2] if t else '', trf_here_copies=t[3] if t else '',
                            trf_here_pct_match=t[4] if t else '', tr_class=trc))
    return out


def pop_vs_blocks(pop, res, label):
    """For each population-variable array: the ortholog pairs of its gene and the blocks that fall on the array
    (protein blocks; for pairs >= 80 % identical also the nucleotide events within one unit of the array)."""
    rows = []
    for p in pop:
        prs = [s for s in res['summ'] if p['gene'] in (s['a'], s['b'])]
        if not prs:
            rows.append(dict(p, partner_set=label, n_pairs=0, partner='', note='gene has no ortholog pair in this set'))
            continue
        unit = int(p['unit_nt'] or 0)
        pad = max(1, unit // 3)
        for s in prs:
            side = 'a' if s['a'] == p['gene'] else 'b'
            sign = 1 if side == 'a' else -1
            hit = [b for b in res['blocks'] if b['a'] == s['a'] and b['b'] == s['b'] and
                   b[side + '_end'] >= p['array_aa_start'] - pad and b[side + '_start'] <= p['array_aa_end'] + pad]
            ld = [b for b in hit if b['length_difference_block'] == 'yes']
            nte = [e for e in res['ntrows'] if e['a'] == s['a'] and e['b'] == s['b'] and
                   p['array_gene_nt_start'] - unit <= e[side + '_gene_nt'] <= p['array_gene_nt_end'] + unit]
            arr = [b for b in ld if b['cls'] == 'array_copy_number'] or [e for e in nte if e['cls'] ==
                                                                         'array_copy_number']
            if arr:
                note = 'array differs between the genomes'
            elif s['tier'] == 'partial':
                note = 'partial counterpart: the array region of the giant gene has no counterpart (not testable)'
            elif s.get('nt_identity', '') != '':
                note = 'no length difference at the array (nucleotide alignment)' if not nte else \
                    'difference of another class at the array'
            elif any(min(b['a_unaligned_aa'], b['b_unaligned_aa']) >= MIN_BLOCK for b in hit):
                note = 'array lies in a region that does not align between the two proteins (not testable)'
            elif not hit:
                inside = any(x[0 if side == 'a' else 2] <= p['array_aa_start'] and
                             x[1 if side == 'a' else 3] >= p['array_aa_end']
                             for x in res['segs'][(s['a'], s['b'])])
                note = 'no length difference at the array (array inside an aligned segment)' if inside else \
                    'no length difference >= 30 aa at the array'
            else:
                note = 'difference of another class at the array'
            rows.append(dict(p, partner_set=label, n_pairs=len(prs), partner=s['b'] if side == 'a' else s['a'],
                             tier=s['tier'], pair_identity=s['identity'], pair_len_diff_aa=s['len_diff_aa'] * sign,
                             same_strain=s['same_strain'], n_blocks_on_array=len(ld),
                             blocks_on_array=';'.join('%s:%+d aa:%s' % (
                                 b['cls'], b['signed_excess_a_minus_b'] * sign, b['repeat_evidence'])
                                 for b in ld) or '-',
                             equal_length_unaligned_on_array=len(hit) - len(ld),
                             nt_events_on_array=';'.join('%s:%+d nt:unit %s:%s units' % (
                                 e['cls'], e['len_nt'] * (1 if e['extra_in'] == p['gene'] else -1), e['trf_unit_nt'],
                                 e['units_changed']) for e in nte) or '-', note=note))
    return rows


PAIR_COLS = ['partner_set', 'tier', 'a', 'a_aa', 'a_genus', 'b', 'b_aa', 'b_taxonomy', 'same_strain', 'synteny',
             'len_diff_aa', 'len_ratio', 'identity', 'identity_eff', 'a_cov', 'b_cov', 'a_span', 'b_span', 'shorter_cov', 'longer_cov', 'chain_bits',
             'n_segments', 'aligned_columns', 'n_blocks', 'abs_total_blocks', 'abs_array_copy_number',
             'abs_dispersed_repeat', 'abs_unique_insertion', 'abs_replacement', 'abs_terminal',
             'share_array_copy_number', 'signed_array_copy_number', 'signed_dispersed_repeat',
             'signed_unique_insertion', 'signed_replacement', 'signed_terminal', 'n_equal_length_unaligned',
             'residual_small_gaps_aa', 'a_self_repeat_frac', 'b_self_repeat_frac', 'a_aligned_nonrepeat_aa',
             'b_aligned_nonrepeat_aa', 'repeat_only', 'tblastn_locus_cov', 'tblastn_genes_hit', 'tblastn_note',
             'nt_a', 'nt_b', 'nt_len_diff', 'nt_aligned_a', 'nt_identity', 'nt_hits', 'nt_events_ge30',
             'nt_bp_array_copy_number', 'nt_bp_other_internal', 'nt_bp_unaligned_gene_end']
BLOCK_COLS = ['a', 'b', 'block', 'where', 'longer_in', 'a_start', 'a_end', 'a_unaligned_aa', 'b_start', 'b_end',
              'b_unaligned_aa', 'excess_aa', 'signed_excess_a_minus_b', 'length_difference_block', 'cls',
              'repeat_evidence', 'trf_frac', 'trf_unit_nt', 'trf_copies_longer', 'trf_pct_match', 'trf_copies_other',
              'copy_cov', 'adjacent_copy_cov', 'nearest_copy_dist_aa', 'adjacent_copy_identity', 'period_aa_from_copy',
              'pfam_in_block']
CAND_COLS = ['giant', 'giant_aa', 'giant_genus', 'partner_genome', 'partner_taxonomy', 'best_hit', 'best_hit_aa',
             'chain_bits_diamond', 'giant_cov_diamond', 'partner_cov_diamond', 'identity_diamond', 'reciprocal',
             'back_best', 'partner_truncated', 'synteny_left', 'synteny_right', 'synteny', 'same_strain',
             'shorter_cov_pairwise', 'longer_cov_pairwise', 'identity_pairwise', 'ortholog', 'tier', 'why_not']
NT_COLS = ['a', 'b', 'how', 'extra_in', 'len_nt', 'mod3', 'a_gene_nt', 'b_gene_nt', 'trf_unit_nt', 'trf_copies',
           'trf_pct_match', 'units_changed', 'adjacent_copy_frac', 'cls']
POP_COLS = ['genome', 'record', 'gene', 'gene_aa', 'pos', 'svlen', 'tr_class', 'array_source', 'array_gene_nt_start',
            'array_gene_nt_end', 'array_aa_start', 'array_aa_end', 'unit_nt', 'trf_here_unit_nt', 'trf_here_copies',
            'trf_here_pct_match', 'partner_set', 'n_pairs', 'partner', 'tier', 'same_strain', 'pair_identity',
            'pair_len_diff_aa', 'n_blocks_on_array', 'blocks_on_array', 'equal_length_unaligned_on_array',
            'nt_events_on_array', 'note']
GIANT_COLS = ['protein', 'genome', 'genus', 'aa', 'start', 'end', 'strand', 'n_trf_arrays_unit_ge9',
              'trf_frac_unit_ge9', 'self_repeat_frac', 'n_full_length_orthologs', 'full_length_orthologs',
              'n_partial_counterparts', 'partial_counterparts']
NOORTH_COLS = ['protein', 'genus', 'aa', 'self_repeat_frac', 'best_hit_any_genome', 'best_hit_aa',
               'best_hit_giant_cov_diamond', 'best_hit_why_not', 'max_tblastn_locus_cov', 'split_candidates']


def finish(res, gen, partners, work, tag, log, tools, force):
    """Internal repeats of the giant proteins and of the paired proteins, and the repeat-only flag."""
    items = collections.OrderedDict()
    for g in res['giants']:
        items[g.pid] = gen[g.genome].prot[g.gid]
    for S in res['summ']:
        for k in ('a', 'b'):
            G, g = res['need'][S[k]]
            items[S[k]] = G.prot[g.gid]
    sr = self_repeat_frac(list(items.items()), work, tag, log, tools, force)
    for S in res['summ']:
        S['a_self_repeat_frac'], S['b_self_repeat_frac'] = round(sr[S['a']][0], 3), round(sr[S['b']][0], 3)
        # repeat-only: the pair rests on repeats when fewer than 200 aligned aa of either protein lie outside that
        # protein's own internal repeats
        segs = res['segs'][(S['a'], S['b'])]
        na = sum(x[1] - x[0] + 1 - overlap_len(x[0], x[1], sr[S['a']][1]) for x in segs)
        nb = sum(x[3] - x[2] + 1 - overlap_len(x[2], x[3], sr[S['b']][1]) for x in segs)
        S['a_aligned_nonrepeat_aa'], S['b_aligned_nonrepeat_aa'] = na, nb
        S['repeat_only'] = 'yes' if min(na, nb) < 200 else 'no'
    res['self'] = sr
    return res


def summary_rows(res, label):
    """Totals over pairs by tier and class (protein blocks), and the nucleotide events of the >= 80 % pairs."""
    S = res['summ']
    full = [s for s in S if s['tier'] == 'full_length']
    part = [s for s in S if s['tier'] == 'partial']
    if label == 'complete':
        sets = [('same-strain control (susan_543_C / susan2_1189_C)', [s for s in S if s['same_strain'] == 'yes']),
                ('full_length, different strains', [s for s in full if s['same_strain'] != 'yes']),
                ('full_length, different strains, strain counted once (susan_543_C dropped)',
                 [s for s in full if s['same_strain'] != 'yes' and 'susan_543_C|' not in s['a'] + s['b']]),
                ('partial, different strains', [s for s in part if s['same_strain'] != 'yes']),
                ('partial, different strains, strain counted once (susan_543_C dropped)',
                 [s for s in part if s['same_strain'] != 'yes' and 'susan_543_C|' not in s['a'] + s['b']])]
    else:
        sets = [('full_length, identity %s' % n, [s for s in full if lo <= s['identity_eff'] < hi]) for n, lo, hi in (
            ('>= 0.995', 0.995, 2), ('0.90 to 0.995', 0.90, 0.995), ('0.50 to 0.90', 0.5, 0.9), ('< 0.50', 0, 0.5))]
        sets += [('full_length, all', full), ('partial, all', part)]
    rows = []
    for name, ss in sets:
        tot = sum(s['abs_total_blocks'] for s in ss)
        r = dict(partner_set=label, subset=name, n_pairs=len(ss),
                 n_distinct_giant_genes=len({s['a'] for s in ss}),
                 n_pairs_len_diff_ge30=sum(1 for s in ss if abs(s['len_diff_aa']) >= MIN_BLOCK),
                 n_blocks=sum(s['n_blocks'] for s in ss), abs_total_blocks_aa=tot,
                 sum_abs_len_diff_aa=sum(abs(s['len_diff_aa']) for s in ss),
                 median_len_ratio=round(float(np.median([s['len_ratio'] for s in ss])), 4) if ss else '',
                 max_len_ratio=max([s['len_ratio'] for s in ss]) if ss else '',
                 n_repeat_only=sum(1 for s in ss if s.get('repeat_only') == 'yes'))
        for c in ('array_copy_number', 'dispersed_repeat', 'unique_insertion', 'replacement', 'terminal'):
            v = sum(s['abs_' + c] for s in ss)
            r['aa_' + c] = v
            r['share_' + c] = round(v / tot, 3) if tot else ''
            r['pairs_with_' + c] = sum(1 for s in ss if s['abs_' + c] > 0)
        nt = [s for s in ss if s.get('nt_identity', '') != '']
        r.update(nt_pairs=len(nt), nt_pairs_with_event=sum(1 for s in nt if s['nt_events_ge30']),
                 nt_events=sum(s['nt_events_ge30'] for s in nt),
                 nt_bp_array_copy_number=sum(s['nt_bp_array_copy_number'] for s in nt),
                 nt_bp_other_internal=sum(s['nt_bp_other_internal'] for s in nt),
                 nt_bp_unaligned_gene_end=sum(s['nt_bp_unaligned_gene_end'] for s in nt))
        keys = {(s['a'], s['b']) for s in ss}
        ab = [b for b in res['blocks'] if (b['a'], b['b']) in keys and b['cls'] == 'array_copy_number' and
              b['length_difference_block'] == 'yes']
        r.update(aa_array_with_TRF=sum(b['excess_aa'] for b in ab if 'TRF' in b['repeat_evidence']),
                 aa_array_adjacent_copy_only=sum(b['excess_aa'] for b in ab if 'TRF' not in b['repeat_evidence']),
                 aa_array_at_terminus=sum(b['excess_aa'] for b in ab if b['where'] != 'internal'))
        rows.append(r)
    return rows


SUM_COLS = ['partner_set', 'subset', 'n_pairs', 'n_distinct_giant_genes', 'n_pairs_len_diff_ge30', 'median_len_ratio',
            'max_len_ratio', 'sum_abs_len_diff_aa', 'n_repeat_only', 'n_blocks', 'abs_total_blocks_aa'] + [
    p + c for c in ('array_copy_number', 'dispersed_repeat', 'unique_insertion', 'replacement', 'terminal')
    for p in ('aa_', 'share_', 'pairs_with_')] + ['aa_array_with_TRF', 'aa_array_adjacent_copy_only',
                                                  'aa_array_at_terminus', 'nt_pairs', 'nt_pairs_with_event',
                                                  'nt_events', 'nt_bp_array_copy_number', 'nt_bp_other_internal',
                                                  'nt_bp_unaligned_gene_end']


def gene_rows(res, label):
    """Per giant gene: its full-length ortholog pairs with another strain (identity < 0.995 and not the same-strain
    pair), and the aa of the length-difference blocks by class summed over those pairs. Identity = identity_eff
    (the nucleotide identity when the genes align over >= 90 %, else the protein identity)."""
    rows = []
    for g in res['giants']:
        ss = [s for s in res['summ'] if g.pid in (s['a'], s['b']) and s['tier'] == 'full_length']
        near = [s for s in ss if s['same_strain'] == 'yes' or s['identity_eff'] >= 0.995]
        ss = [s for s in ss if s not in near]
        r = dict(partner_set=label, protein=g.pid, aa=g.aa, n_near_identical_pairs=len(near),
                 near_identical_with_difference=sum(1 for s in near if s['n_blocks'] or s.get('nt_events_ge30')),
                 n_pairs_other_strains=len(ss),
                 n_pairs_len_diff_ge30=sum(1 for s in ss if abs(s['len_diff_aa']) >= MIN_BLOCK),
                 min_identity=min([s['identity_eff'] for s in ss]) if ss else '',
                 max_identity=max([s['identity_eff'] for s in ss]) if ss else '',
                 partner_lengths=';'.join(str(s['b_aa'] if s['a'] == g.pid else s['a_aa']) for s in ss) or '-')
        tot = 0
        for c in ('array_copy_number', 'dispersed_repeat', 'unique_insertion', 'replacement', 'terminal'):
            r['aa_' + c] = sum(s['abs_' + c] for s in ss)
            r['pairs_with_' + c] = sum(1 for s in ss if s['abs_' + c] > 0)
            tot += r['aa_' + c]
        r['share_array_copy_number'] = round(r['aa_array_copy_number'] / tot, 3) if tot else ''
        r['largest_class'] = max(('array_copy_number', 'dispersed_repeat', 'unique_insertion', 'replacement',
                                  'terminal'), key=lambda c: r['aa_' + c]) if tot else '-'
        rows.append(r)
    return rows


GENE_COLS = ['partner_set', 'protein', 'aa', 'n_near_identical_pairs', 'near_identical_with_difference',
             'n_pairs_other_strains', 'n_pairs_len_diff_ge30', 'min_identity', 'max_identity', 'partner_lengths',
             'largest_class', 'share_array_copy_number'] + [
    p + c for c in ('array_copy_number', 'dispersed_repeat', 'unique_insertion', 'replacement', 'terminal')
    for p in ('aa_', 'pairs_with_')]


def giant_rows(res):
    rows = []
    for g in res['giants']:
        mine = [(s, r) for x, s, r in res['pairs'] if x is g]
        rows.append(dict(
            protein=g.pid, genome=g.genome, genus=GENUS[g.genome], aa=g.aa, start=g.start, end=g.end, strand=g.strand,
            n_trf_arrays_unit_ge9=sum(1 for t in res['trf'].get(g.pid, []) if t[2] >= 9),
            trf_frac_unit_ge9=round(union_len([(t[0], t[1]) for t in res['trf'].get(g.pid, []) if t[2] >= 9]) / (
                3.0 * g.aa), 4), self_repeat_frac=round(res['self'][g.pid][0], 3),
            n_full_length_orthologs=sum(1 for s, r in mine if r['tier'] == 'full_length'),
            full_length_orthologs=';'.join('%s:%daa' % (s.pid, s.aa) for s, r in mine
                                           if r['tier'] == 'full_length') or '-',
            n_partial_counterparts=sum(1 for s, r in mine if r['tier'] == 'partial'),
            partial_counterparts=';'.join('%s:%daa' % (s.pid, s.aa) for s, r in mine if r['tier'] == 'partial') or '-'))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--force', action='store_true', help='redo the cached searches')
    ap.add_argument('--skip-secondary', action='store_true')
    ap.add_argument('--diamond', default='/shared/software/bin/diamond')
    ap.add_argument('--blastp', default='/shared/software/bin/blastp')
    ap.add_argument('--tblastn', default='/shared/software/bin/tblastn')
    ap.add_argument('--trf', default='/home/shuaiw/miniconda3/envs/finddel/bin/trf')
    a = ap.parse_args()
    work = a.out + '/work'
    os.makedirs(work, exist_ok=True)
    # appended, never truncated: a cached search keeps the command line of the run that made it
    log = open(a.out + '/commands.log', 'a')
    log.write('# run: %s\n' % ' '.join(sys.argv))
    tools = dict(diamond=a.diamond, blastp=a.blastp, tblastn=a.tblastn, trf=a.trf)
    gen = load_complete(log)
    pfam = load_pfam()

    # ---- primary set: the seven complete genomes
    res = analyse('primary', gen, gen, work, log, tools, a.threads, a.force, pfam)
    res = finish(res, gen, gen, work, 'primary', log, tools, a.force)
    giants = res['giants']
    split = split_check(gen, giants, work, log, tools, a.threads, a.force)
    sp = {(r['giant'], r['target_genome']): r for r in split}
    for S in res['summ']:
        r = sp.get((S['a'], S['b'].split('|')[0]), {})
        S.update(tblastn_locus_cov=r.get('locus_cov', ''), tblastn_genes_hit=r.get('genes_hit', ''),
                 tblastn_note=r.get('note', ''))
    wtsv(a.out + '/giant_genes.tsv', giant_rows(res), GIANT_COLS)
    wtsv(a.out + '/genome_pairs.tsv', res['gpairs'], ['genome_a', 'genus_a', 'genome_b', 'genus_b', 'genes_a',
                                                     'genes_b', 'n_rbh', 'median_rbh_identity'])
    wtsv(a.out + '/best_hits.tsv', res['cands'], CAND_COLS)
    wtsv(a.out + '/ortholog_pairs.tsv', res['summ'], PAIR_COLS)
    wtsv(a.out + '/blocks.tsv', res['blocks'], BLOCK_COLS)
    wtsv(a.out + '/nt_indels.tsv', res['ntrows'], NT_COLS)
    wtsv(a.out + '/pair_summary.tsv', summary_rows(res, 'complete'), SUM_COLS)
    wtsv(a.out + '/gene_summary.tsv', gene_rows(res, 'complete'), GENE_COLS)
    wtsv(a.out + '/trf_arrays.tsv', [dict(protein=p, gene_nt_start=t[0], gene_nt_end=t[1], unit_nt=t[2], copies=t[3],
                                          pct_match=t[4], score=t[5], aa_start=nt2aa(t[0], t[1])[0],
                                          aa_end=nt2aa(t[0], t[1])[1]) for p, ts in res['trf'].items() for t in ts],
         ['protein', 'gene_nt_start', 'gene_nt_end', 'aa_start', 'aa_end', 'unit_nt', 'copies', 'pct_match', 'score'])
    wtsv(a.out + '/split_check.tsv', split, ['giant', 'giant_aa', 'target_genome', 'strand', 'locus_start',
                                             'locus_end', 'n_hsp', 'chain_bits', 'locus_cov', 'genes_hit',
                                             'n_genes_ge10pct', 'aa_outside_genes', 'note'])
    best_locus = collections.defaultdict(float)
    for r in split:
        best_locus[r['giant']] = max(best_locus[r['giant']], float(r['locus_cov'] or 0))
    byg = collections.defaultdict(list)
    for r in res['cands']:
        byg[r['giant']].append(r)
    rows = []
    for g in res['nohit']:
        top = max(byg[g.pid], key=lambda r: r['chain_bits_diamond']) if byg[g.pid] else None
        rows.append(dict(
            protein=g.pid, genus=GENUS[g.genome], aa=g.aa, self_repeat_frac=round(res['self'][g.pid][0], 3),
            best_hit_any_genome=top['best_hit'] if top else '-', best_hit_aa=top['best_hit_aa'] if top else '',
            best_hit_giant_cov_diamond=top['giant_cov_diamond'] if top else '',
            best_hit_why_not=top['why_not'] if top else 'no diamond hit in another complete genome',
            max_tblastn_locus_cov=round(best_locus[g.pid], 4),
            split_candidates=';'.join('%s:%s' % (r['target_genome'], r['genes_hit']) for r in split
                                      if r['giant'] == g.pid and r.get('note') == 'split_candidate') or '-'))
    wtsv(a.out + '/no_ortholog.tsv', rows, NOORTH_COLS)
    # giant genes of ONE genome that resemble each other (paralogs; diamond chains of step 1, both directions)
    gp = {g.pid: g for g in giants}
    rows = []
    for (q, t), v in sorted(res['sc'].items()):
        if q in gp and t in gp and q < t and q.split('|')[0] == t.split('|')[0]:
            w = res['sc'].get((t, q), v)
            cs = max(v[1], w[2]) if gp[q].aa <= gp[t].aa else max(v[2], w[1])
            rows.append(dict(genome=q.split('|')[0], a=q, a_aa=gp[q].aa, b=t, b_aa=gp[t].aa,
                             chain_bits=round(max(v[0], w[0]), 1), a_cov=round(max(v[1], w[2]), 4),
                             b_cov=round(max(v[2], w[1]), 4), shorter_cov=round(cs, 4), identity=round(v[3], 2)))
    wtsv(a.out + '/giant_paralogs.tsv', rows, ['genome', 'a', 'a_aa', 'b', 'b_aa', 'chain_bits', 'a_cov', 'b_cov',
                                              'shorter_cov', 'identity'])
    # the same block analysis for the paralog pairs whose diamond chain covers >= 50 % of the shorter gene (extra
    # tables: two giant genes of one genome, not orthologs)
    psum, pblk = [], []
    for r in rows:
        if r['shorter_cov'] < 0.5:
            continue
        ga, gb = gp[r['a']], gp[r['b']]
        t = 'paralog_%s__%s' % (ga.pid.replace('|', '.'), gb.gid)
        S, brow, segs = classify_pair(ga, gb, gen[ga.genome], gen[gb.genome], work, t, log, tools, res['trf'], pfam,
                                      a.force)
        lo, hi = sorted(((S['a_aa'], S['a_cov']), (S['b_aa'], S['b_cov'])))
        S.update(shorter_cov=lo[1], longer_cov=hi[1], partner_set='paralogs in one genome', a_genus=GENUS[ga.genome],
                 identity_eff=S['identity'],
                 b_taxonomy=GENUS[gb.genome], same_strain='same genome', synteny='',
                 tier='full_length' if min(S['a_span'], S['b_span']) >= 0.5 else 'partial',
                 a_self_repeat_frac=round(res['self'][ga.pid][0], 3),
                 b_self_repeat_frac=round(res['self'][gb.pid][0], 3))
        psum.append(S)
        pblk += brow
    wtsv(a.out + '/paralog_pairs.tsv', psum, PAIR_COLS)
    wtsv(a.out + '/paralog_blocks.tsv', pblk, BLOCK_COLS)
    pop = pop_arrays(gen, res['trf'], log)
    poprows = pop_vs_blocks(pop, res, 'complete')

    # ---- secondary set: linear contigs as partners
    if not a.skip_secondary:
        lin = load_linear(log)
        log.write('# linear partner genomes: %d\n' % len(lin))
        sec = analyse('secondary', gen, lin, work, log, tools, a.threads, a.force, pfam)
        sec = finish(sec, gen, lin, work, 'secondary', log, tools, a.force)
        wtsv(a.out + '/secondary_giant_genes.tsv', giant_rows(sec), GIANT_COLS)
        wtsv(a.out + '/secondary_best_hits.tsv', sec['cands'], CAND_COLS)
        wtsv(a.out + '/secondary_ortholog_pairs.tsv', sec['summ'], PAIR_COLS)
        wtsv(a.out + '/secondary_blocks.tsv', sec['blocks'], BLOCK_COLS)
        wtsv(a.out + '/secondary_nt_indels.tsv', sec['ntrows'], NT_COLS)
        wtsv(a.out + '/secondary_trf_arrays.tsv', [dict(
            protein=p, gene_nt_start=t[0], gene_nt_end=t[1], unit_nt=t[2], copies=t[3], pct_match=t[4], score=t[5],
            aa_start=nt2aa(t[0], t[1])[0], aa_end=nt2aa(t[0], t[1])[1]) for p, ts in sec['trf'].items() for t in ts],
             ['protein', 'gene_nt_start', 'gene_nt_end', 'aa_start', 'aa_end', 'unit_nt', 'copies', 'pct_match',
              'score'])
        wtsv(a.out + '/secondary_pair_summary.tsv', summary_rows(sec, 'linear'), SUM_COLS)
        wtsv(a.out + '/secondary_gene_summary.tsv', gene_rows(sec, 'linear'), GENE_COLS)
        wtsv(a.out + '/secondary_no_ortholog.tsv', [dict(protein=g.pid, aa=g.aa) for g in sec['nohit']],
             ['protein', 'aa'])
        poprows += pop_vs_blocks(pop, sec, 'linear')
    wtsv(a.out + '/population_arrays.tsv', poprows, POP_COLS)
    log.close()


if __name__ == '__main__':
    main()
