#!/usr/bin/env python
"""Internal repeat architecture of the genes >= 2,000 aa of the seven complete (circular) Omnitrophota genomes, against
the ordinary genes (300 to 1,999 aa) of the same genomes, and the Finddel InDels of the giant genes placed on the arrays.

Steps (all tables are regenerated into --out; coordinates 1-based closed, reported on the ORIGINAL contig; a feature
that crosses the contig origin has start > end and wraps_origin = 1):
  trf      Tandem Repeats Finder on every genome (2 7 7 80 10 50 2000 -h -ngs). susan2_1189_C is rotated first so that
           its origin-split gene g01830 + g00001 (12,256 + 48,478 = 60,734 aa) is one interval. Redundant records of one
           locus are grouped (a record joins the locus of a better-scoring record that it overlaps by > 50 % of the
           shorter one); the locus representative is the best-scoring record, replaced by the member of the smallest
           period when that period divides the representative's (ratio within 5 % of an integer >= 2), covers >= 80 %
           of its span and matches no more than 5 points worse. -> arrays.tsv (every record; resolved = 1 for the
           representatives), array_units.tsv (pairwise identity of the units of every representative with unit >= 9 bp).
  selfaln  blastp of every gene >= 300 aa against itself (-evalue 1e-5 -seg no -comp_based_stats 0; sensitivity:
           -comp_based_stats 2). A whole protein against itself returns ONLY the identity HSP (blastp drops every HSP
           whose query and subject ranges lie inside a better one, and the identity HSP covers everything), so the
           query is cut into 200 aa windows in two tilings (starts 0, 200, .. and 100, 300, ..) and every window is
           searched against the whole protein. Off-diagonal HSPs = offset |sstart - qstart| >= 10 aa. Repeats whose
           copies all lie inside one window in both tilings (total extent < 100 aa) stay invisible here and are left
           to TRF. blastn (megablast, >= 95 %) of the giant genes against themselves (whole gene; megablast keeps
           shifted diagonals). -> self_repeats.tsv (one row per kept HSP of the genes >= 2,000 aa),
           work/selfaln_summary.tsv (every gene).
  tables   genes_repeat.tsv (every gene >= 300 aa), giant_genes_summary.tsv (the genes >= 2,000 aa),
           array_unit_pairs.tsv (array units >= 100 bp of the giant genes that are >= 80 % identical to each other).
  indels   every complete INS / DEL / REP record of the five VCFs with a breakpoint inside a gene >= 2,000 aa, placed on
           the arrays -> indel_arrays.tsv.
  stats    (needs scipy: run this step with the sv_bench python) -> tests.tsv.

Usage:
  /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omni_complete_repeat_architecture.py --out DIR --threads 4 \
        --step trf,selfaln,tables,indels
  /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/omni_complete_repeat_architecture.py --out DIR --step stats

Definitions. trf_frac = fraction of the gene's bp inside the union of ALL TRF records; trf3_frac = the same for records
whose period is a multiple of 3 and >= 9 bp. self_repeat_frac = fraction of the protein inside the union of the query
and subject intervals of the off-diagonal blastp HSPs (self_repeat_frac_nonoverlap: only HSPs whose query and subject
intervals do not overlap). Copy depth c(i) of a residue = 1 + the number of off-diagonal HSPs of its window that cover
it as query (the larger value of the two tilings); the non-repeat core = sum over residues of 1 / c(i), that is every
repeat family collapsed to one unit. core_aa_combined takes, per base, the largest of the protein copy depth, the copy
number of the TRF representative covering it and the nucleotide (>= 95 %) copy depth.
"""
import argparse
import csv
import gzip
import math
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

B = '/groups/banfield/projects/multienv/findel/'
G20 = B + 'omnitrophota_giant/2026-11-20/'
VCF = B + 'release/complete_indels_2026-11-24/vcf/mine/%s.findel.vcf'
GENOMES = ['soil_2_450_C', 'soil_2_2063_C', 'susan2_163_C', 'susan2_1096_C', 'susan_543_C', 'susan2_1189_C',
           'susan2_1125_C']
EXPECT_GE2000 = {'soil_2_450_C': 4, 'soil_2_2063_C': 2, 'susan2_163_C': 15, 'susan2_1096_C': 7, 'susan_543_C': 3,
                 'susan2_1189_C': 4, 'susan2_1125_C': 5}
VCF_GENOMES = ['susan2_163_C', 'susan2_1096_C', 'susan2_1125_C', 'susan2_1189_C', 'susan_543_C']
SAME_STRAIN_DROP = 'susan_543_C'  # the same strain as susan2_1189_C: dropped when the strain is counted once
JOIN = {'susan2_1189_C': ('g01830', 'g00001')}  # origin-split gene: (part at the contig end, part at the start)
TRF = '/home/shuaiw/miniconda3/envs/finddel/bin/trf'
TRF_ARGS = ['2', '7', '7', '80', '10', '50', '2000', '-h', '-ngs']
BLASTP = '/shared/software/bin/blastp'
BLASTN = '/shared/software/bin/blastn'
GIANT = 2000
ORD_MIN = 300
WIN = 200  # aa: window of the protein self-alignment (two tilings, offset WIN / 2)
MIN_OFFSET = 10  # aa (protein) / bp x 3 (nucleotide): smaller offsets are low-complexity runs, left to TRF
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
csv.field_size_limit(10 ** 9)


def rc(s):
    return s[::-1].translate(COMP)


def fasta_path(g):
    return B + 'batch/%s/genomes/%s/%s.fa' % ('soil' if g.startswith('soil') else 'mine', g, g)


def read_fa(p):
    name, seq = None, []
    for l in open(p):
        if l[0] == '>':
            if name is not None:
                break
            name = l[1:].split()[0]
        else:
            seq.append(l.strip())
    return name, ''.join(seq).upper()


def read_proteins():
    d, k = {}, None
    for l in open(G20 + 'proteins.faa'):
        if l[0] == '>':
            k = l[1:].strip().split()[0]
            d[k] = []
        else:
            d[k].append(l.strip())
    return {k: ''.join(v).rstrip('*') for k, v in d.items()}


_b = 'TCAG'
_aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: _aas[i] for i, (a, b, c) in enumerate((x, y, z) for x in _b for y in _b for z in _b)}


def translate(nt):
    return ''.join(CODON.get(nt[i:i + 3], 'X') for i in range(0, len(nt) - 2, 3))


class Genome:
    """One circular contig in ANALYSIS coordinates (rotated by R when a giant gene crosses the origin)."""

    def __init__(self, g, prot):
        self.g = g
        self.contig, seq = read_fa(fasta_path(g))
        self.L = len(seq)
        rows = list(csv.DictReader(open(G20 + 'genes_%s.tsv' % g), delimiter='\t'))
        for r in rows:
            for k in ('start', 'end', 'strand', 'aa', 'partial'):
                r[k] = int(r[k])
        n_ge = sum(r['aa'] >= GIANT for r in rows)
        assert n_ge == EXPECT_GE2000[g], (g, n_ge)
        self.n_table_rows_ge2000 = n_ge
        self.R = 1
        if g in JOIN:  # rotate at the intergenic gap midpoint nearest L / 2
            srt = sorted(rows, key=lambda r: r['start'])
            best = None
            for a, b in zip(srt, srt[1:]):
                if b['start'] - a['end'] - 1 >= 200:
                    mid = (a['end'] + b['start']) // 2
                    if best is None or abs(mid - self.L / 2) < abs(best - self.L / 2):
                        best = mid
            self.R = best
        self.seq = seq[self.R - 1:] + seq[:self.R - 1]
        self.genes = []
        self.partial_dropped = []
        by = {r['gid']: r for r in rows}
        joined = set()
        if g in JOIN:
            a, b = by[JOIN[g][0]], by[JOIN[g][1]]
            assert a['strand'] == b['strand'] == 1 and a['end'] == self.L and b['start'] == 1
            s, e = self.a(a['start']), self.a(b['end'])
            p = prot['%s|%s' % (g, a['gid'])] + prot['%s|%s' % (g, b['gid'])]
            nt = self.seq[s - 1:e]
            assert translate(nt).rstrip('*')[1:] == p[1:], 'joined gene does not translate to the two proteins'
            self.genes.append(dict(gid=a['gid'] + '+' + b['gid'], start=s, end=e, strand=1, aa=len(p), partial=0,
                                   protein=p, joined=1))
            joined = {a['gid'], b['gid']}
        for r in rows:
            if r['gid'] in joined:
                continue
            if r['partial']:
                self.partial_dropped.append((r['gid'], r['aa']))
                continue
            p = prot['%s|%s' % (g, r['gid'])]
            assert len(p) == r['aa'], (g, r['gid'], len(p), r['aa'])
            self.genes.append(dict(gid=r['gid'], start=self.a(r['start']), end=self.a(r['end']), strand=r['strand'],
                                   aa=r['aa'], partial=0, protein=p, joined=0))
            assert self.genes[-1]['start'] <= self.genes[-1]['end']
        self.genes.sort(key=lambda r: r['start'])

    def a(self, orig):  # original -> analysis coordinate
        return (orig - self.R) % self.L + 1

    def o(self, ana):  # analysis -> original coordinate
        return (ana + self.R - 2) % self.L + 1

    def gene_nt(self, gn):
        s = self.seq[gn['start'] - 1:gn['end']]
        return s if gn['strand'] == 1 else rc(s)


def load(prot=None):
    prot = prot or read_proteins()
    return {g: Genome(g, prot) for g in GENOMES}


# ---------------------------------------------------------------- TRF
def run_trf(G, work):
    fa = os.path.join(work, G.g + '.rot.fa')
    with open(fa, 'w') as f:
        f.write('>%s\n' % G.g)
        for i in range(0, G.L, 80):
            f.write(G.seq[i:i + 80] + '\n')
    out = subprocess.run([TRF, fa] + TRF_ARGS, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, cwd=work).stdout
    recs = []
    for l in out.decode().splitlines():
        f = l.split(' ')
        if l.startswith('@') or len(f) < 15:
            continue
        recs.append(dict(start=int(f[0]), end=int(f[1]), period=int(f[2]), copies=float(f[3]), cons_len=int(f[4]),
                         pct_match=int(f[5]), pct_indel=int(f[6]), score=int(f[7]), consensus=f[13]))
    return recs


def resolve(recs):
    """Group redundant records into loci; mark one representative per locus."""
    order = sorted(range(len(recs)), key=lambda i: (-recs[i]['score'], recs[i]['period'], recs[i]['start']))
    loci = []  # list of [top index, members]
    for i in order:
        r = recs[i]
        hit = None
        for lc in loci:
            t = recs[lc[0]]
            ov = min(r['end'], t['end']) - max(r['start'], t['start']) + 1
            if ov > 0.5 * min(r['end'] - r['start'] + 1, t['end'] - t['start'] + 1):
                hit = lc
                break
        if hit is None:
            loci.append([i, [i]])
        else:
            hit[1].append(i)
    for k, (top, mem) in enumerate(sorted(loci, key=lambda lc: recs[lc[0]]['start'])):
        t = recs[top]
        rep = top
        for i in mem:
            r = recs[i]
            ratio = t['period'] / r['period']
            if (round(ratio) >= 2 and abs(ratio - round(ratio)) <= 0.05 * round(ratio)
                    and r['end'] - r['start'] + 1 >= 0.8 * (t['end'] - t['start'] + 1)
                    and r['pct_match'] >= t['pct_match'] - 5 and r['period'] < recs[rep]['period']):
                rep = i
        for i in mem:
            recs[i]['locus'] = k + 1
            recs[i]['resolved'] = int(i == rep)


def split_units(arr_seq, cons):
    """Cut an array into units by aligning the consensus to successive prefixes (edlib SHW)."""
    import edlib
    p = len(cons)
    units, pos = [], 0
    while len(arr_seq) - pos >= 0.5 * p:
        win = arr_seq[pos:pos + int(1.3 * p) + 5]
        if len(win) < 0.8 * p:
            break
        r = edlib.align(cons, win, mode='SHW', task='locations')
        end = min((loc[1] for loc in r['locations']), key=lambda x: abs(x + 1 - p)) + 1
        if end < 0.5 * p:
            break
        units.append(arr_seq[pos:pos + end])
        pos += end
    return units


def unit_identity(units, cap=40):
    import edlib
    if len(units) > cap:  # evenly spaced, deterministic
        units = [units[int(i * (len(units) - 1) / (cap - 1))] for i in range(cap)]
    ids = []
    for i in range(len(units)):
        for j in range(i + 1, len(units)):
            d = edlib.align(units[i], units[j], mode='NW', task='distance')['editDistance']
            ids.append(1 - d / max(len(units[i]), len(units[j])))
    return sorted(ids)


def median(v):
    v = sorted(v)
    n = len(v)
    return float('nan') if not n else (v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2)


def gene_at(G, s, e):
    """Gene holding most of [s, e] (analysis coordinates): (gene, overlap bp)."""
    best, bov = None, 0
    for gn in G.genes:
        if gn['end'] < s:
            continue
        if gn['start'] > e:
            break
        ov = min(e, gn['end']) - max(s, gn['start']) + 1
        if ov > bov:
            best, bov = gn, ov
    return best, bov


def step_trf(GS, out, work):
    rows, urows = [], []
    for g in GENOMES:
        G = GS[g]
        recs = run_trf(G, work)
        resolve(recs)
        nwrap = sum(1 for r in recs if r['start'] <= 1 or r['end'] >= G.L)
        print(g, 'TRF records', len(recs), 'loci', sum(r['resolved'] for r in recs), 'touching the analysis ends',
              nwrap, 'rotation R', G.R, flush=True)
        for i, r in enumerate(sorted(recs, key=lambda r: (r['start'], r['period']))):
            gn, ov = gene_at(G, r['start'], r['end'])
            ln = r['end'] - r['start'] + 1
            so, eo = G.o(r['start']), G.o(r['end'])
            row = dict(genome=g, array_id='%s_T%05d' % (g, i + 1), locus='%s_L%05d' % (g, r['locus']),
                       resolved=r['resolved'], start=so, end=eo, wraps_origin=int(so > eo), length=ln,
                       unit=r['period'], copies=r['copies'], pct_match=r['pct_match'], pct_indel=r['pct_indel'],
                       score=r['score'], unit_mult3=int(r['period'] % 3 == 0),
                       gene=gn['gid'] if gn and ov >= 0.5 * ln else '', gene_aa=gn['aa'] if gn and ov >= 0.5 * ln else '',
                       gene_overlap_bp=ov if gn else 0, consensus=r['consensus'], ana_start=r['start'],
                       ana_end=r['end'])
            rows.append(row)
            if r['resolved'] and r['period'] >= 9:
                units = split_units(G.seq[r['start'] - 1:r['end']], r['consensus'])
                ids = unit_identity(units)
                if ids:
                    urows.append(dict(genome=g, array_id=row['array_id'], unit=r['period'], n_units=len(units),
                                      n_pairs=len(ids), unit_id_median='%.4f' % median(ids),
                                      unit_id_min='%.4f' % ids[0], unit_id_max='%.4f' % ids[-1]))
    write(os.path.join(out, 'arrays.tsv'), rows)
    write(os.path.join(out, 'array_units.tsv'), urows)


# ---------------------------------------------------------------- self-alignment
def blast_self(args):
    kind, key, seq, tmp, cbs = args
    fa = os.path.join(tmp, key.replace('|', '__').replace('+', '_') + '.' + kind + '.fa')
    with open(fa, 'w') as f:
        f.write('>q\n%s\n' % seq)
    fq = fa
    if kind == 'p':
        fq = fa + '.win'
        with open(fq, 'w') as f:  # two tilings of WIN aa windows; a short last window joins the previous one
            for til, off in (('A', 0), ('B', WIN // 2)):
                starts = list(range(off, len(seq), WIN))
                if off:
                    starts = [0] + starts
                for i, st in enumerate(starts):
                    en = starts[i + 1] if i + 1 < len(starts) else len(seq)
                    if len(seq) - en < 30:
                        en = len(seq)
                    if en - st >= 30:
                        f.write('>%s_%d\n%s\n' % (til, st, seq[st:en]))
                    if en == len(seq):
                        break
        cmd = [BLASTP, '-query', fq, '-subject', fa, '-evalue', '1e-5', '-seg', 'no', '-comp_based_stats', str(cbs),
               '-max_hsps', '100000', '-outfmt', '6 qseqid qstart qend sstart send pident length evalue bitscore']
    else:
        cmd = [BLASTN, '-task', 'megablast', '-query', fa, '-subject', fa, '-evalue', '1e-10', '-dust', 'no',
               '-perc_identity', '95', '-max_hsps', '100000',
               '-outfmt', '6 qseqid qstart qend sstart send pident length evalue bitscore']
    out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout.decode()
    os.remove(fa)
    if fq != fa:
        os.remove(fq)
    hsps = []
    for l in out.splitlines():
        f = l.split('\t')
        til, st = (f[0].split('_')[0], int(f[0].split('_')[1])) if kind == 'p' else ('', 0)
        qs, qe, ss, se = int(f[1]) + st, int(f[2]) + st, int(f[3]), int(f[4])
        hsps.append((qs, qe, ss, se, float(f[5]), int(f[6]), float(f[8]), til))
    return kind, key, hsps


def union_len(iv):
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted(iv):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s + 1
    return tot


def summarize_hsps(hsps, n, min_off, windowed):
    """Off-diagonal same-strand HSPs of a self-comparison -> coverage, copy depth, period.
    windowed = True (protein): HSPs come from window queries in two tilings; depth = 1 + HSPs covering the residue
    as query, the larger of the two tilings. windowed = False (nucleotide, whole gene against itself): each HSP once
    (upper triangle), counted on its query and on its subject interval. Returns (dict, kept HSPs, depth array)."""
    import numpy as np
    kept, seen = [], set()
    for qs, qe, ss, se, pid, ln, bits, til in hsps:
        if ss > se:  # minus strand (blastn only): counted by the caller
            continue
        off = ss - qs
        if abs(off) < min_off:
            continue
        if not windowed:
            if off < 0:  # canonical upper triangle
                qs, qe, ss, se = ss, se, qs, qe
            key = (round(qs / 5), round(qe / 5), round(ss / 5), round(se / 5))
            if key in seen:
                continue
            seen.add(key)
        kept.append((qs, qe, ss, se, pid, ln, bits, til))
    iv, iv_no = [], []
    diffs = {t: np.zeros(n + 2) for t in ('A', 'B', '')}
    for qs, qe, ss, se, pid, ln, bits, til in kept:
        diffs[til][qs] += 1
        diffs[til][qe + 1] -= 1
        if not windowed:
            diffs[til][ss] += 1
            diffs[til][se + 1] -= 1
        iv += [(qs, qe), (ss, se)]
        if qe < ss or se < qs:
            iv_no += [(qs, qe), (ss, se)]
    depth = 1 + np.maximum.reduce([np.cumsum(d)[1:n + 1] for d in diffs.values()])
    d = dict(n_hsp=len(kept), frac=union_len(iv) / n, frac_nonoverlap=union_len(iv_no) / n,
             core=float((1.0 / depth).sum()), period='', period_share='', id_median='', id_min='', id_max='')
    if kept:
        # dominant period: aligned length per offset, summed over +-max(2, 1 %) of the offset; the heaviest offset
        # (in a tandem array the weight falls with every further unit of shift, so the heaviest is the unit); a
        # rough indicator only, the TRF unit is the exact one where an array exists
        import bisect
        wt = defaultdict(float)
        for qs, qe, ss, se, pid, ln, bits, til in kept:
            wt[abs(ss - qs)] += ln
        keys = sorted(wt)
        pre = [0.0]
        for k in keys:
            pre.append(pre[-1] + wt[k])
        best_o, best_w = None, -1.0
        for o in keys:
            tol = max(2, int(round(0.01 * o)))
            w = pre[bisect.bisect_right(keys, o + tol)] - pre[bisect.bisect_left(keys, o - tol)]
            if w > best_w:
                best_o, best_w = o, w
        d['period'] = best_o
        d['period_share'] = '%.3f' % (best_w / pre[-1])
        ids = sorted((h[4], h[5]) for h in kept if h[5] >= 30) or sorted((h[4], h[5]) for h in kept)
        tot, acc = sum(w for _, w in ids), 0
        for pid, w in ids:
            acc += w
            if acc >= tot / 2:
                d['id_median'] = pid
                break
        d['id_min'], d['id_max'] = ids[0][0], ids[-1][0]
    return d, kept, depth


def step_selfaln(GS, out, work, threads, tmp):
    import numpy as np
    jobs = []
    for g in GENOMES:
        for gn in GS[g].genes:
            if gn['aa'] >= ORD_MIN:
                key = '%s|%s' % (g, gn['gid'])
                jobs.append(('p', key, gn['protein'], tmp, 0))
                jobs.append(('p2', key, gn['protein'], tmp, 2))
                if gn['aa'] >= GIANT:
                    jobs.append(('n', key, GS[g].gene_nt(gn), tmp, 0))
    jobs = [(('p' if k == 'p2' else k), key, seq, tmp + ('/cbs2' if k == 'p2' else ''), cbs)
            for k, key, seq, tmp, cbs in jobs]
    os.makedirs(tmp + '/cbs2', exist_ok=True)
    print('self-alignment jobs', len(jobs), flush=True)
    res = defaultdict(dict)
    with ThreadPoolExecutor(threads) as ex:
        for i, (job, (kind, key, hsps)) in enumerate(zip(jobs, ex.map(blast_self, jobs))):
            tag = 'p2' if job[4] == 2 else kind
            res[key][tag] = hsps
            if i % 2000 == 0:
                print('  done', i, flush=True)
    aa = {'%s|%s' % (g, gn['gid']): gn['aa'] for g in GENOMES for gn in GS[g].genes}
    srows, hrows = [], []
    depth_dir = os.path.join(work, 'depth')
    os.makedirs(depth_dir, exist_ok=True)
    for key in sorted(res):
        n = aa[key]
        d, kept, depth = summarize_hsps(res[key]['p'], n, MIN_OFFSET, True)
        d2, _, _ = summarize_hsps(res[key]['p2'], n, MIN_OFFSET, True)
        row = dict(gene=key, aa=n, n_offdiag_hsps=d['n_hsp'], self_repeat_frac='%.4f' % d['frac'],
                   self_repeat_frac_nonoverlap='%.4f' % d['frac_nonoverlap'], core_aa='%.1f' % d['core'],
                   dominant_period_aa=d['period'], period_share=d['period_share'], copy_id_median=d['id_median'],
                   copy_id_min=d['id_min'], copy_id_max=d['id_max'], self_repeat_frac_cbs2='%.4f' % d2['frac'],
                   core_aa_cbs2='%.1f' % d2['core'], nt95_frac='', nt95_core_nt='', nt95_n_hsps='',
                   nt95_minus_strand_hsps='')
        if n >= GIANT:
            np.save(os.path.join(depth_dir, key.replace('|', '__') + '.npy'), depth)
            for qs, qe, ss, se, pid, ln, bits, til in kept:
                hrows.append(dict(gene=key, level='protein', tiling=til, q_start=qs, q_end=qe, s_start=ss,
                                  s_end=se, offset=ss - qs, pident=pid, length=ln, bitscore=bits))
            nt = 3 * (n + 1)
            dn, keptn, depth_nt = summarize_hsps(res[key]['n'], nt, 3 * MIN_OFFSET, False)
            np.save(os.path.join(depth_dir, key.replace('|', '__') + '.nt.npy'), depth_nt)
            row.update(nt95_frac='%.4f' % dn['frac'], nt95_core_nt='%.0f' % dn['core'], nt95_n_hsps=dn['n_hsp'],
                       nt95_minus_strand_hsps=sum(1 for h in res[key]['n'] if h[2] > h[3]))
            for qs, qe, ss, se, pid, ln, bits, til in keptn:
                hrows.append(dict(gene=key, level='nucleotide_ge95', tiling='', q_start=qs, q_end=qe, s_start=ss,
                                  s_end=se, offset=ss - qs, pident=pid, length=ln, bitscore=bits))
        srows.append(row)
    write(os.path.join(work, 'selfaln_summary.tsv'), srows)
    write(os.path.join(out, 'self_repeats.tsv'), hrows)


# ---------------------------------------------------------------- tables
def write(p, rows, cols=None):
    cols = cols or (list(rows[0].keys()) if rows else [])
    with open(p, 'w') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    print('wrote', p, len(rows), flush=True)


def rd(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def step_tables(GS, out, work):
    import numpy as np
    arrays = rd(os.path.join(out, 'arrays.tsv'))
    sa = {r['gene']: r for r in rd(os.path.join(work, 'selfaln_summary.tsv'))}
    pf = defaultdict(lambda: defaultdict(int))
    for r in rd(G20 + 'pfam_giant_domains.tsv'):
        pf[r['protein']][r['pfam']] += 1
    byg = defaultdict(list)
    for r in arrays:
        byg[r['genome']].append(r)
    rows = []
    for g in GENOMES:
        G = GS[g]
        ar = sorted(byg[g], key=lambda r: int(r['ana_start']))
        for gn in G.genes:
            if gn['aa'] < ORD_MIN:
                continue
            key = '%s|%s' % (g, gn['gid'])
            s, e = gn['start'], gn['end']
            ln = e - s + 1
            inside = [r for r in ar if int(r['ana_end']) >= s and int(r['ana_start']) <= e]
            clip = lambda r: (max(s, int(r['ana_start'])), min(e, int(r['ana_end'])))
            trf_bp = union_len([clip(r) for r in inside])
            trf3 = [r for r in inside if int(r['unit']) % 3 == 0 and int(r['unit']) >= 9]
            trf3_bp = union_len([clip(r) for r in trf3])
            rep = [r for r in inside if r['resolved'] == '1' and r['gene'] == gn['gid']]
            # TRF collapse: every representative reduced to one unit
            collapsed = ln - sum(max(0, int(r['length']) - int(r['unit'])) for r in rep
                                 if int(r['ana_start']) >= s and int(r['ana_end']) <= e)
            x = sa[key]
            row = dict(genome=g, gid=gn['gid'], start=G.o(s), end=G.o(e), wraps_origin=int(G.o(s) > G.o(e)),
                       strand='+' if gn['strand'] == 1 else '-', aa=gn['aa'],
                       size_class='giant' if gn['aa'] >= GIANT else 'ordinary',
                       same_strain_as_1189=int(g == SAME_STRAIN_DROP), n_arrays=len(rep), trf_bp=trf_bp,
                       trf_frac='%.4f' % (trf_bp / ln), trf3_bp=trf3_bp, trf3_frac='%.4f' % (trf3_bp / ln),
                       largest_unit=max([int(r['unit']) for r in rep], default=0),
                       max_copies=max([float(r['copies']) for r in rep], default=0),
                       trf_collapsed_nt=collapsed, self_repeat_frac=x['self_repeat_frac'],
                       self_repeat_frac_nonoverlap=x['self_repeat_frac_nonoverlap'],
                       self_repeat_frac_cbs2=x['self_repeat_frac_cbs2'], n_offdiag_hsps=x['n_offdiag_hsps'],
                       dominant_period_aa=x['dominant_period_aa'], period_share=x['period_share'],
                       copy_id_median=x['copy_id_median'], copy_id_min=x['copy_id_min'],
                       copy_id_max=x['copy_id_max'], core_aa=x['core_aa'],
                       core_frac='%.4f' % (float(x['core_aa']) / gn['aa']), core_aa_cbs2=x['core_aa_cbs2'],
                       core_aa_combined='', core_frac_combined='', nt95_frac=x['nt95_frac'],
                       nt95_core_nt=x['nt95_core_nt'], n_pfam_families='', top_pfam='', top_pfam_count='',
                       pfam_domains='')
            if gn['aa'] >= GIANT:
                depth = np.load(os.path.join(work, 'depth', key.replace('|', '__') + '.npy'))
                cnt = np.repeat(depth, 3)  # per base of the gene, gene sense, stop codon excluded
                dnt = np.load(os.path.join(work, 'depth', key.replace('|', '__') + '.nt.npy'))
                cnt = np.maximum(cnt, dnt[:len(cnt)])
                for r in rep:
                    a0, a1 = clip(r)
                    c = max(1.0, float(r['copies']))
                    if gn['strand'] == 1:
                        i0, i1 = a0 - s, a1 - s
                    else:
                        i0, i1 = e - a1, e - a0
                    i1 = min(i1, len(cnt) - 1)
                    if i0 <= i1:
                        cnt[i0:i1 + 1] = np.maximum(cnt[i0:i1 + 1], c)
                core = float((1.0 / cnt).sum()) / 3
                keys = [key] if not gn.get('joined') else ['%s|%s' % (g, x_) for x_ in gn['gid'].split('+')]
                fam = defaultdict(int)
                for k in keys:
                    for name, c in pf[k].items():
                        fam[name] += c
                top = max(fam.items(), key=lambda kv: (kv[1], kv[0])) if fam else ('', 0)
                row.update(core_aa_combined='%.1f' % core, core_frac_combined='%.4f' % (core / gn['aa']),
                           n_pfam_families=len(fam), top_pfam=top[0], top_pfam_count=top[1],
                           pfam_domains=', '.join('%s x%d' % (k, v) if v > 1 else k for k, v in
                                                  sorted(fam.items(), key=lambda kv: (-kv[1], kv[0]))))
            rows.append(row)
        print(g, 'origin-split partial genes left out:', G.partial_dropped, flush=True)
    write(os.path.join(out, 'genes_repeat.tsv'), rows)
    giant = sorted([r for r in rows if r['size_class'] == 'giant'], key=lambda r: -r['aa'])
    write(os.path.join(out, 'giant_genes_summary.tsv'), giant)
    # the same unit in different arrays: consensus units (>= 100 bp) of the representatives in giant genes, compared
    # in any rotation and on both strands (edlib HW of one unit in the other doubled); pairs at >= 0.80 are written
    import edlib
    big = [r for r in arrays if r['resolved'] == '1' and r['gene_aa'] and int(r['gene_aa']) >= GIANT
           and int(r['unit']) >= 100]
    prow = []
    for i in range(len(big)):
        for j in range(i + 1, len(big)):
            a, b = sorted((big[i], big[j]), key=lambda r: len(r['consensus']))
            ca, cb = a['consensus'], b['consensus']
            if len(ca) < 0.8 * len(cb):
                continue
            d = min(edlib.align(ca, cb + cb, mode='HW', task='distance')['editDistance'],
                    edlib.align(ca, rc(cb + cb), mode='HW', task='distance')['editDistance'])
            if 1 - d / len(ca) >= 0.80:
                prow.append(dict(array_a=a['array_id'], genome_a=a['genome'], gene_a=a['gene'], unit_a=a['unit'],
                                 copies_a=a['copies'], array_b=b['array_id'], genome_b=b['genome'],
                                 gene_b=b['gene'], unit_b=b['unit'], copies_b=b['copies'], edits=d,
                                 identity='%.4f' % (1 - d / len(ca)),
                                 same_gene=int(a['genome'] == b['genome'] and a['gene'] == b['gene'])))
    write(os.path.join(out, 'array_unit_pairs.tsv'), prow,
          ['array_a', 'genome_a', 'gene_a', 'unit_a', 'copies_a', 'array_b', 'genome_b', 'gene_b', 'unit_b',
           'copies_b', 'edits', 'identity', 'same_gene'])


# ---------------------------------------------------------------- InDels on the arrays
def step_indels(GS, out, work):
    import edlib
    import numpy as np
    arrays = rd(os.path.join(out, 'arrays.tsv'))
    units = {r['array_id']: r for r in rd(os.path.join(out, 'array_units.tsv'))}
    byg = defaultdict(list)
    for r in arrays:
        byg[r['genome']].append(r)
    rows = []
    for g in VCF_GENOMES:
        G = GS[g]
        giants = [gn for gn in G.genes if gn['aa'] >= GIANT]
        for l in open(VCF % g):
            if l[0] == '#':
                continue
            f = l.rstrip('\n').split('\t')
            info = dict(kv.split('=', 1) if '=' in kv else (kv, '1') for kv in f[7].split(';'))
            t = info.get('SVTYPE')
            if t not in ('INS', 'DEL', 'REP') or 'LOWER_BOUND' in f[6] or 'LOWER_BOUND' in info:
                continue
            ref, alt = f[3], f[4]
            pos = int(f[1])
            p = G.a(pos)  # analysis coordinates: p = base before the event, q = first base after it
            symbolic = alt.startswith('<')
            if symbolic:  # long DEL / REP written as <DEL> / <REP>: removed = the reference interval
                q = p + (int(info['END']) - pos) + 1
                if q - 1 > G.L:
                    print('skipped (crosses the analysis origin):', g, f[2], flush=True)
                    continue
                removed, inserted = G.seq[p:q - 1], 'N' * int(info.get('INSLEN', 0))
            else:
                assert ref[0] == alt[0], (g, f[2])
                removed, inserted = ref[1:], alt[1:]
                q = p + len(removed) + 1
                if q - 1 > G.L:
                    print('skipped (crosses the analysis origin):', g, f[2], flush=True)
                    continue
                assert G.seq[p - 1:p - 1 + len(ref)] == ref, (g, f[2])
            hit = [gn for gn in giants if gn['start'] <= p and p + 1 <= gn['end']] + \
                  [gn for gn in giants if removed and gn['start'] <= q - 1 <= gn['end']]
            if not hit:
                continue
            gn = hit[0]
            both = int(gn['start'] <= p and q <= gn['end'] + 1)
            key = '%s|%s' % (g, gn['gid'])
            ev = inserted if t == 'INS' else removed
            evlen = len(ev)
            # arrays touching the breakpoint(s)
            cand = [r for r in byg[g] if int(r['ana_start']) <= p + 1 and int(r['ana_end']) >= p] + \
                   ([r for r in byg[g] if int(r['ana_start']) <= q and int(r['ana_end']) >= q - 1] if removed else [])
            cand = list({r['array_id']: r for r in cand}.values())

            def fit(r):
                k = evlen / int(r['unit'])
                return abs(k - round(k)) / max(1, round(k)) if round(k) >= 1 else 9

            best = None
            if cand:
                good = [r for r in cand if fit(r) <= 0.05]
                pool = good or [r for r in cand if r['resolved'] == '1'] or cand
                best = max(pool, key=lambda r: (int(r['score']), -int(r['unit'])))
                if good:  # the smallest unit that still explains the event
                    best = min(good, key=lambda r: (int(r['unit']), -int(r['score'])))
            depth = np.load(os.path.join(work, 'depth', key.replace('|', '__') + '.npy'))
            codon = ((p - gn['start']) if gn['strand'] == 1 else (gn['end'] - p)) // 3
            codon = min(max(codon, 0), len(depth) - 1)
            # event sequence against the reference just before and just after it (a tandem copy is one of them)
            prev = G.seq[max(0, p - evlen):p]
            nxt = G.seq[q - 1:q - 1 + evlen]
            ed = lambda a, b: edlib.align(a, b, mode='NW', task='distance')['editDistance'] if a and b else ''
            e_prev, e_next = ed(ev, prev), ed(ev, nxt)
            # best copy anywhere in the gene (the removed interval masked)
            gs, ge = gn['start'], gn['end']
            gseq = G.seq[gs - 1:p] + ('N' * len(removed)) + G.seq[q - 1:ge]
            e_gene = edlib.align(ev, gseq, mode='HW', task='distance', k=int(0.5 * evlen))['editDistance'] \
                if 20 <= evlen <= 20000 else -1
            rep_id = ''
            if t == 'REP' and not symbolic and removed and inserted:
                rep_id = '%.4f' % (1 - ed(removed, inserted) / max(len(removed), len(inserted)))
            row = dict(genome=g, record=f[2], type=t, filter=f[6], pos=pos, end=info.get('END', ''),
                       removed_bp=len(removed), inserted_bp=len(inserted), support=info.get('SUPPORT', ''),
                       af=info.get('AF', ''), homlen=info.get('HOMLEN', ''), gene=gn['gid'], gene_aa=gn['aa'],
                       both_breakpoints_in_gene=both, event_aa_position=codon + 1,
                       net_mod3=(len(inserted) - len(removed)) % 3, vcf_tr_class=info.get('TR_CLASS', ''),
                       vcf_tandem_repeat=info.get('TANDEM_REPEAT', ''), in_trf_array=int(bool(cand)),
                       array_id='', array_start='', array_end='', unit='', copies='', trf_pct_match='',
                       unit_explains_event='', event_units='', phase_in_unit='', unit_id_median='', unit_id_min='',
                       unit_id_max='', n_units='', protein_copy_depth_at_site='%.0f' % depth[codon],
                       in_self_repeat=int(depth[codon] >= 2), edits_vs_preceding=e_prev, edits_vs_following=e_next,
                       identity_to_neighbour='', edits_vs_best_copy_in_gene=e_gene if e_gene != -1 else 'not aligned',
                       identity_to_best_copy_in_gene='', event_tiles='', event_tiles_ge98_to_unit='',
                       event_bp_like_unit='', event_tile_identity_min='', rep_removed_vs_inserted_identity=rep_id,
                       symbolic_allele=int(symbolic))
            if evlen and e_prev != '' and e_next != '':
                row['identity_to_neighbour'] = '%.4f' % (1 - min(e_prev, e_next) / evlen)
            elif evlen and (e_prev != '' or e_next != ''):
                row['identity_to_neighbour'] = '%.4f' % (1 - (e_prev if e_prev != '' else e_next) / evlen)
            if e_gene not in (-1, ''):
                row['identity_to_best_copy_in_gene'] = '%.4f' % (1 - e_gene / evlen)
            if best:
                u = units.get(best['array_id'], {})
                k = evlen / int(best['unit'])
                row.update(array_id=best['array_id'], array_start=best['start'], array_end=best['end'],
                           unit=best['unit'], copies=best['copies'], trf_pct_match=best['pct_match'],
                           unit_explains_event=int(fit(best) <= 0.05), event_units='%.2f' % k,
                           phase_in_unit=(p + 1 - int(best['ana_start'])) % int(best['unit']),
                           unit_id_median=u.get('unit_id_median', ''), unit_id_min=u.get('unit_id_min', ''),
                           unit_id_max=u.get('unit_id_max', ''), n_units=u.get('n_units', ''))
                # the event sequence in 100 bp tiles against the array unit (any phase): which part of the event is
                # a copy of the unit, and how exact
                cons = best['consensus']
                tl = min(100, evlen)
                tiles = [ev[k:k + tl] for k in range(0, evlen - tl + 1, tl)] if tl >= 20 and 'N' not in ev else []
                if tiles:
                    tgt = cons * (int(3 * tl / len(cons)) + 3)
                    tid = [1 - edlib.align(x, tgt, mode='HW', task='distance')['editDistance'] / len(x)
                           for x in tiles]
                    row.update(event_tiles=len(tid), event_tiles_ge98_to_unit=sum(x >= 0.98 for x in tid),
                               event_bp_like_unit=sum(len(x) for x, y in zip(tiles, tid) if y >= 0.98),
                               event_tile_identity_min='%.3f' % min(tid))
                if not u and int(best['unit']) >= 9:  # a non-representative record: compute its units here
                    us = split_units(G.seq[int(best['ana_start']) - 1:int(best['ana_end'])], best['consensus'])
                    ids = unit_identity(us)
                    if ids:
                        row.update(unit_id_median='%.4f' % median(ids), unit_id_min='%.4f' % ids[0],
                                   unit_id_max='%.4f' % ids[-1], n_units=len(us))
            rows.append(row)
    write(os.path.join(out, 'indel_arrays.tsv'), rows)


# ---------------------------------------------------------------- statistics (scipy)
def step_stats(out):
    from scipy import stats
    genes = rd(os.path.join(out, 'genes_repeat.tsv'))
    T = []

    def add(test, scope, **kw):
        T.append(dict(test=test, scope=scope, **kw))

    def med(v):
        return '%.4f' % median(v) if v else ''

    scopes = [('pooled_7_genomes', lambda r: True),
              ('pooled_strain_once', lambda r: r['genome'] != SAME_STRAIN_DROP)] + \
             [(g, (lambda g_: (lambda r: r['genome'] == g_))(g)) for g in GENOMES]
    for metric in ('trf_frac', 'trf3_frac', 'self_repeat_frac', 'self_repeat_frac_nonoverlap',
                   'self_repeat_frac_cbs2'):
        for scope, ok in scopes:
            a = [float(r[metric]) for r in genes if ok(r) and r['size_class'] == 'giant']
            b = [float(r[metric]) for r in genes if ok(r) and r['size_class'] == 'ordinary']
            if len(a) >= 2 and len(b) >= 2:
                u = stats.mannwhitneyu(a, b, alternative='two-sided')
                add('a_giant_vs_ordinary_mannwhitney', scope, metric=metric, n1=len(a), n2=len(b), median1=med(a),
                    median2=med(b), statistic='%.1f' % u.statistic, p='%.3g' % u.pvalue,
                    note='n1 = genes >= 2,000 aa, n2 = genes of 300 to 1,999 aa; frac_nonzero %.3f vs %.3f' % (
                        sum(x > 0 for x in a) / len(a), sum(x > 0 for x in b) / len(b)))
            x = [int(r['aa']) for r in genes if ok(r)]
            y = [float(r[metric]) for r in genes if ok(r)]
            if len(x) >= 10:
                s = stats.spearmanr(x, y)
                add('b_length_vs_repeat_spearman', scope, metric=metric, n1=len(x), n2='', median1='', median2='',
                    statistic='%.4f' % s.correlation, p='%.3g' % s.pvalue, note='all genes >= 300 aa')
    # a2: repeat density per bp (length-independent): bp in arrays / bp of genes, aa in self-repeats / aa of genes
    for metric, num, den in (('trf_bp_per_gene_bp', lambda r: int(r['trf_bp']), lambda r: 3 * (int(r['aa']) + 1)),
                             ('trf3_bp_per_gene_bp', lambda r: int(r['trf3_bp']), lambda r: 3 * (int(r['aa']) + 1)),
                             ('self_repeat_aa_per_aa', lambda r: float(r['self_repeat_frac']) * int(r['aa']),
                              lambda r: int(r['aa']))):
        per = {}
        for scope, ok in scopes:
            gi = [r for r in genes if ok(r) and r['size_class'] == 'giant']
            od = [r for r in genes if ok(r) and r['size_class'] == 'ordinary']
            dg = sum(num(r) for r in gi) / sum(den(r) for r in gi)
            do = sum(num(r) for r in od) / sum(den(r) for r in od)
            per[scope] = (dg, do)
            note = 'density in genes >= 2,000 aa (median1) vs genes of 300 to 1,999 aa (median2); statistic = ratio'
            p = ''
            if scope.startswith('pooled'):
                gs = [g for g in GENOMES if not (scope == 'pooled_strain_once' and g == SAME_STRAIN_DROP)]
                k = 0
                for g in gs:
                    a_ = [r for r in genes if r['genome'] == g and r['size_class'] == 'giant']
                    b_ = [r for r in genes if r['genome'] == g and r['size_class'] == 'ordinary']
                    k += sum(num(r) for r in a_) / sum(den(r) for r in a_) > sum(num(r) for r in b_) / sum(
                        den(r) for r in b_)
                p = '%.3g' % stats.binomtest(k, len(gs), 0.5, alternative='two-sided').pvalue
                note += '; p = sign test over genomes (%d of %d genomes with the higher density in the giant genes)' \
                        % (k, len(gs))
            add('a2_repeat_density', scope, metric=metric, n1=len(gi), n2=len(od), median1='%.4f' % dg,
                median2='%.4f' % do, statistic='%.2f' % (dg / do) if do else 'inf', p=p, note=note)
    for scope, ok in scopes[:2]:
        gi = [r for r in genes if ok(r) and r['size_class'] == 'giant']
        for col, lab in (('core_aa', 'protein self-alignment'), ('core_aa_combined', 'self-alignment + TRF'),
                         ('core_aa_cbs2', 'self-alignment, comp_based_stats 2')):
            core = [float(r[col]) for r in gi]
            frac = [float(r[col]) / int(r['aa']) for r in gi]
            g10 = [r for r in gi if int(r['aa']) >= 10000]
            add('c_non_repeat_core', scope, metric=col, n1=len(gi), n2=len(g10), median1=med(frac),
                median2=med([float(r[col]) / int(r['aa']) for r in g10]),
                statistic='core >= 2000 aa: %d of %d; genes >= 10,000 aa with core >= 10,000 aa: %d of %d' % (
                    sum(c >= 2000 for c in core), len(gi), sum(float(r[col]) >= 10000 for r in g10), len(g10)),
                p='', note='%s; median1 = median core fraction of the genes >= 2,000 aa, median2 = of the genes '
                           '>= 10,000 aa; total aa %d, total core %.0f' % (lab, sum(int(r['aa']) for r in gi),
                                                                          sum(core)))
    # d: unit identity of the arrays that carry an InDel against the other arrays of giant genes (unit >= 9 bp)
    arrays = {r['array_id']: r for r in rd(os.path.join(out, 'arrays.tsv'))}
    units = {r['array_id']: r for r in rd(os.path.join(out, 'array_units.tsv'))}
    ind = rd(os.path.join(out, 'indel_arrays.tsv'))
    for scope, drop in (('pooled_5_vcf_genomes', None), ('pooled_strain_once', SAME_STRAIN_DROP)):
        for sel, lab in ((lambda r: r['unit_explains_event'] == '1', 'events that are whole units of the array'),
                         (lambda r: r['in_trf_array'] == '1', 'all events inside a TRF array')):
            ev_loci, ev_pm = {}, {}
            for r in ind:
                if r['genome'] == drop or not sel(r) or not r['array_id'] or int(r['unit']) < 9 \
                        or not r['unit_id_median']:
                    continue
                ev_loci[arrays[r['array_id']]['locus']] = float(r['unit_id_median'])
                ev_pm[arrays[r['array_id']]['locus']] = float(r['trf_pct_match']) / 100
            oth = [(a, r) for a, r in arrays.items()
                   if r['resolved'] == '1' and a in units and r['gene_aa'] and int(r['gene_aa']) >= GIANT
                   and r['genome'] != drop and r['genome'] in VCF_GENOMES and r['locus'] not in ev_loci]
            for metric, a, other in (('median pairwise unit identity', list(ev_loci.values()),
                                      [float(units[a_]['unit_id_median']) for a_, r in oth]),
                                     ('TRF percent match', list(ev_pm.values()),
                                      [float(r['pct_match']) / 100 for a_, r in oth])):
                if len(a) >= 1 and len(other) >= 2:
                    u = stats.mannwhitneyu(a, other, alternative='two-sided')
                    add('d_event_arrays_vs_other_arrays_unit_identity', scope, metric=metric, n1=len(a),
                        n2=len(other), median1=med(a), median2=med(other), statistic='%.1f' % u.statistic,
                        p='%.3g' % u.pvalue,
                        note=lab + '; n1 = array loci with an event, n2 = other resolved arrays (unit >= 9 bp) in '
                                   'genes >= 2,000 aa of the five genomes with InDels')
    write(os.path.join(out, 'tests.tsv'), T, ['test', 'scope', 'metric', 'n1', 'n2', 'median1', 'median2',
                                               'statistic', 'p', 'note'])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--step', default='trf,selfaln,tables,indels')
    ap.add_argument('--tmp', default=None, help='scratch folder for the per-gene FASTA files (default: a temp dir)')
    a = ap.parse_args()
    out = a.out.rstrip('/')
    work = os.path.join(out, 'work')
    os.makedirs(work, exist_ok=True)
    steps = a.step.split(',')
    if steps == ['stats']:
        step_stats(out)
        return
    GS = load()
    for g in GENOMES:
        print(g, 'genes', len(GS[g].genes), 'table rows >= 2,000 aa', GS[g].n_table_rows_ge2000, 'genes >= 2,000 aa',
              sum(gn['aa'] >= GIANT for gn in GS[g].genes), flush=True)
    if 'trf' in steps:
        step_trf(GS, out, work)
    if 'selfaln' in steps:
        with tempfile.TemporaryDirectory(dir=a.tmp) as tmp:
            step_selfaln(GS, out, work, a.threads, tmp)
    if 'tables' in steps:
        step_tables(GS, out, work)
    if 'indels' in steps:
        step_indels(GS, out, work)
    if 'stats' in steps:
        step_stats(out)


if __name__ == '__main__':
    main()
