#!/usr/bin/env python
"""Do InDels inside the giant genes (>= 2,000 aa) of the complete Omnitrophota genomes keep the reading frame?

Two independent event sets on the five complete genomes that have InDels
(susan2_163_C, susan2_1096_C, susan2_1125_C, susan2_1189_C, susan_543_C):

  Part A  every complete (not LOWER_BOUND) INS / DEL / REP record of the Finddel VCFs, any length.
  Part B  an independent scan of CIGAR insertions / deletions of 30 to 499 bp in the one-genome BAMs
          (primary alignments, MAPQ >= 20, read identity >= 0.995 with every gap >= 30 bp excluded,
          clusters of >= 2 ZMWs).

For every event that lies inside ONE gene (INS: the insertion point is between two bases of the gene; DEL / REP: the
removed interval lies within the gene) the alternative gene is built (reference with the event applied, 30 kb of
downstream sequence kept so that a shifted frame can be followed) and translated from the native start codon:
  in_frame            net length change divisible by 3 and the ORF ends at the native stop (alt aa = ref aa + net / 3)
  in_frame_new_stop   divisible by 3, a stop appears earlier
  in_frame_stop_lost  divisible by 3, the native stop is gone
  frameshift          not divisible by 3
  start_lost          the removed interval touches the start codon
A gene cut by the contig origin (pyrodigal: partial first and last gene on one strand) is joined when the joined
sequence is one clean ORF (susan2_1189_C g01830 + g00001 = 60,734 aa).

Flags per event: tandem_unit (the event sequence is a whole number of units of a TRF array at the site: TRF 4.09
parameters 2 7 7 80 10 50 2000, edlib infix alignment of the event against k + 2 consensus units, <= 20 % edits),
tandem_adjacent (the event sequence equals the reference sequence right beside it at >= 0.90), low_complexity (unit
< 6 bp), dispersed_copies (other loci of the genome holding the event sequence, mappy), mobile (>= 500 bp records:
the mobile-element class of the depletion figure, 225 of 248 sites), dependent (a record whose listed reads are all
reads of a better supported record of the same site).

Tests (tests.tsv; every row carries its counts): 1 in-frame fraction in giant genes against 1/3 (exact one-sided
binomial); 2 giant against ordinary genes (Fisher exact, two-sided); 3 events per Mb of coding sequence, giant
against ordinary genes (exact conditional test of two Poisson rates, Clopper-Pearson interval of the ratio); 4 the
same with susan_543_C dropped (same strain as susan2_1189_C) and with events of >= 3 reads only.

Coordinates: 1-based closed; an insertion sits after its position (= VCF POS); pysam values get +1 once.

Usage (env finddel: pysam, mappy, edlib; trf on PATH or --trf):
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omni_complete_frame_test.py \
        --out /groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-12-07_complete/frame_test --threads 4
"""
import argparse
import collections
import csv
import math
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import edlib
import mappy
import pysam

B = '/groups/banfield/projects/multienv/findel/'
GENOMES = ['susan2_163_C', 'susan2_1096_C', 'susan2_1125_C', 'susan2_1189_C', 'susan_543_C']
FASTA = B + 'batch/mine/genomes/{g}/{g}.fa'
BAM = B + 'batch/mine/genomes/{g}/{g}.nc.bam'
VCF = B + 'release/complete_indels_2026-11-24/vcf/mine/{g}.findel.vcf'
GENES = B + 'omnitrophota_giant/2026-11-20/genes_{g}.tsv'
RECORDS = B + 'omnitrophota_giant/2026-11-20/records.tsv'
SITES = B + 'omnitrophota_giant/2026-11-20/sites.tsv'
MESITES = B + 'bench/figures/omnitrophota_giant_depletion/source_data/omnitrophota_giant_depletion_source_data_sites.csv'
TRF_BIN = '/home/shuaiw/miniconda3/envs/finddel/bin/trf'
TRF_PARAMS = ['2', '7', '7', '80', '10', '50', '2000']

GIANT_AA = 2000          # a giant gene
FLANK = 30000            # downstream sequence kept to follow a shifted frame
B_MIN, B_MAX = 30, 499   # Part B size range
B_IDENT = 0.995          # Part B read identity (gaps >= 30 bp excluded)
B_MAPQ = 20
B_POS, B_LEN = 10, 5     # Part B clustering: position within 10 bp, length within 5 bp
B_MIN_ZMW = 2
SITE_BP = 30             # Part A: breakpoints within 30 bp = one site
SAME_STRAIN_DROP = 'susan_543_C'

COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
_b = 'TCAG'
_aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: _aas[i] for i, (a, b, c) in enumerate((x, y, z) for x in _b for y in _b for z in _b)}

# the frame calls of earlier, separate analyses that this script must reproduce
SANITY = [('susan_543_C', 'findel_INS_1', 'in_frame', 1554, 61252),
          ('susan2_1189_C', 'findel_INS_1_a2', 'in_frame', 6099, 62767),
          ('susan2_1125_C', 'findel_INS_61', 'in_frame', 570, 16500),
          ('susan2_1125_C', 'findel_REP_63', 'frameshift', -1564, 15537),
          ('susan2_1125_C', 'findel_DEL_64', 'frameshift', -33194, 4151),
          ('susan2_1096_C', 'findel_INS_92', 'in_frame', 384, 26569),
          ('susan2_1096_C', 'findel_INS_88', 'in_frame', 363, 15378),
          ('susan2_1125_C', 'findel_INS_62_a1', 'in_frame', 126, 16352)]


def rc(s):
    return s[::-1].translate(COMP)


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line[0] == '>':
            name = line[1:].split()[0]
        else:
            seq.append(line.strip())
    return name, ''.join(seq).upper()


def orf_aa(nt):
    """codons from the first codon to the first stop (stop excluded); -1 when no stop is reached."""
    for i in range(0, len(nt) - 2, 3):
        if CODON.get(nt[i:i + 3], 'X') == '*':
            return i // 3
    return -1


class Genome:
    def __init__(self, g):
        self.g = g
        self.contig, self.seq = read_fasta(FASTA.format(g=g))
        self.L = len(self.seq)
        self.seq3 = self.seq * 3
        self.genes = []
        self.notes = []
        self.load_genes()

    def sub(self, a, b):
        """circular substring, 1-based closed, a > -L, b <= 2L."""
        if b < a:
            return ''
        return self.seq3[self.L + a - 1:self.L + b]

    def load_genes(self):
        rows = list(csv.DictReader(open(GENES.format(g=self.g)), delimiter='\t'))
        gs = [dict(gid=r['gid'], start=int(r['start']), end=int(r['end']), strand=int(r['strand']), aa=int(r['aa']),
                   partial=int(r['partial']), joined=0) for r in rows]
        first, last = gs[0], gs[-1]
        if (first['partial'] and last['partial'] and first['strand'] == last['strand'] and first['start'] <= 3
                and last['end'] >= self.L - 2):
            nt = self.sub(last['start'], self.L + first['end'])
            if first['strand'] < 0:
                nt = rc(nt)
            n = orf_aa(nt)
            if len(nt) % 3 == 0 and n == len(nt) // 3 - 1:
                j = dict(gid=last['gid'] + '+' + first['gid'], start=last['start'], end=self.L + first['end'],
                         strand=first['strand'], aa=n, partial=0, joined=1)
                gs = gs[1:-1] + [j]
                self.notes.append('joined across the origin: %s (%d aa)' % (j['gid'], n))
            else:
                self.notes.append('origin genes %s / %s NOT joined (no clean ORF)' % (last['gid'], first['gid']))
        self.genes = gs
        # reference check: every complete gene translates to its listed length
        bad = 0
        for q in gs:
            if q['partial']:
                continue
            nt = self.sub(q['start'], q['end'])
            if q['strand'] < 0:
                nt = rc(nt)
            if orf_aa(nt) != q['aa']:
                bad += 1
        self.notes.append('complete genes whose reference translation differs from the table: %d' % bad)
        self.cds_bp = {'giant': 0, 'ordinary': 0}
        cov = bytearray(self.L)
        for q in gs:
            k = 'giant' if q['aa'] >= GIANT_AA else 'ordinary'
            self.cds_bp[k] += q['end'] - q['start'] + 1
            for a, b in ((q['start'], min(q['end'], self.L)), (1, q['end'] - self.L)):
                if b >= a:
                    cov[a - 1:b] = b'\x01' * (b - a + 1)
        self.intergenic_bp = self.L - sum(cov)

    def locate(self, lo, hi, point):
        """gene context of an event. point: insertion after base lo (hi = lo + 1); else removed interval lo..hi.
        Returns (location, gene or None, n genes containing it)."""
        inside, touch = [], 0
        for q in self.genes:
            for sh in (0, self.L):
                a, b = lo + sh, hi + sh
                if point:
                    if q['start'] <= a and b <= q['end']:
                        inside.append((q, sh))
                else:
                    if q['start'] <= a and b <= q['end']:
                        inside.append((q, sh))
                    elif a <= q['end'] and b >= q['start']:
                        touch += 1
        if inside:
            q, sh = max(inside, key=lambda x: x[0]['aa'])
            return ('giant' if q['aa'] >= GIANT_AA else 'ordinary'), (q, sh), len(inside)
        return ('multi' if touch else 'intergenic'), None, 0

    def frame(self, q, sh, left, right, ins):
        """left = last kept base before the event, right = first kept base after it (contig coordinates), ins = the
        inserted sequence. Returns (class, net, ref_aa, alt_aa)."""
        left, right = left + sh, right + sh
        removed = right - left - 1
        net = len(ins) - removed
        if q['partial']:
            return 'partial_gene', net, q['aa'], ''
        w0, w1 = q['start'] - FLANK, q['end'] + FLANK
        alt = self.sub(w0, left) + ins + self.sub(right, w1)
        ref = self.sub(w0, w1)
        if q['strand'] < 0:
            alt, ref = rc(alt), rc(ref)
        ref_aa = orf_aa(ref[FLANK:])
        if removed:
            s, e = left + 1, right - 1
            c0, c1 = (q['start'], q['start'] + 2) if q['strand'] > 0 else (q['end'] - 2, q['end'])
            if s <= c1 and e >= c0:
                return 'start_lost', net, ref_aa, ''
        alt_aa = orf_aa(alt[FLANK:])
        if net % 3:
            return 'frameshift', net, ref_aa, alt_aa
        exp = ref_aa + net // 3
        if alt_aa == exp:
            return 'in_frame', net, ref_aa, alt_aa
        if alt_aa != -1 and alt_aa < exp:
            return 'in_frame_new_stop', net, ref_aa, alt_aa
        return 'in_frame_stop_lost', net, ref_aa, alt_aa


# ---------------------------------------------------------------- TRF
def run_trf(gen, outdir, trf_bin):
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, gen.g + '.trf.ngs')
    if not (os.path.exists(out) and os.path.getsize(out) > 0):
        with open(out + '.tmp', 'w') as fh:
            p = subprocess.run([trf_bin, FASTA.format(g=gen.g)] + TRF_PARAMS + ['-h', '-ngs'], stdout=fh,
                               stderr=subprocess.DEVNULL, cwd=outdir)
        os.replace(out + '.tmp', out)
    recs = []
    for line in open(out):
        if line[0] == '@':
            continue
        f = line.split()
        if len(f) < 15:
            continue
        recs.append(dict(start=int(f[0]), end=int(f[1]), period=int(f[2]), copies=float(f[3]), unit=int(f[4]),
                         pmatch=int(f[5]), score=int(f[7]), cons=f[13].upper()))
    recs.sort(key=lambda r: (r['start'], r['end']))
    # array regions = union of overlapping TRF records
    regions = []
    for r in recs:
        if regions and r['start'] <= regions[-1][1]:
            regions[-1][1] = max(regions[-1][1], r['end'])
        else:
            regions.append([r['start'], r['end']])
    return recs, regions


def region_of(regions, lo, hi):
    for i, (a, b) in enumerate(regions):
        if a - 5 <= hi and b + 5 >= lo:
            return i
    return -1


def tandem_eval(S, lo, hi, recs):
    """is S a whole number of units of a TRF array at lo..hi? Returns dict or None."""
    if not S:
        return None
    n = len(S)
    best = []
    for r in recs:
        if r['start'] - 5 > hi:
            break
        if r['end'] + 5 < lo:
            continue
        u = r['unit']
        k = int(round(n / u))
        if k < 1 or abs(n - k * u) > max(0.1 * u, 0.03 * n):
            continue
        ed = edlib.align(S, r['cons'] * (k + 2), mode='HW', task='distance')['editDistance']
        if ed <= 0.2 * n:
            best.append((ed, u, k, r))
    if not best:
        return None
    m = min(b[0] for b in best)
    ed, u, k, r = min((b for b in best if b[0] <= m + 0.02 * n), key=lambda b: (b[1], b[0]))
    return dict(unit=u, units_changed=k, edits=ed, array='%d-%d' % (r['start'], r['end']),
                array_copies=r['copies'], array_pmatch=r['pmatch'])


def adjacent_identity(gen, S, left, right):
    """identity of the event sequence to the reference sequence right beside it (tandem copy), best of both sides."""
    n = len(S)
    if not n or n > 20000:
        return ''
    best = 0.0
    for other in (gen.sub(left - n + 1, left), gen.sub(right, right + n - 1)):
        r = edlib.align(S, other, mode='NW', task='distance', k=int(0.3 * n) + 1)
        if r['editDistance'] >= 0:
            best = max(best, 1 - r['editDistance'] / n)
    return round(best, 4)


def dispersed(gen, aligners, S, lo, hi, regions):
    """other loci of the genome that hold the event sequence (>= 80 % of it at >= 90 % identity)."""
    n = len(S)
    if n < 30 or n > 20000:
        return ''
    zlo, zhi = lo - 2 * n - 50, hi + 2 * n + 50
    i = region_of(regions, lo, hi)
    if i >= 0:
        zlo, zhi = min(zlo, regions[i][0]), max(zhi, regions[i][1])
    al = aligners['sr'] if n < 200 else aligners['asm20']
    loci = []
    for h in al.map(S):
        if h.q_en - h.q_st < 0.8 * n or h.mlen / max(1, h.blen) < 0.9:
            continue
        a, b = h.r_st + 1, h.r_en
        if a <= zhi and b >= zlo:
            continue
        if any(a <= y and b >= x for x, y in loci):
            continue
        loci.append((a, b))
    return len(loci)


def annotate_event(gen, recs, regions, aligners, typ, left, right, ins):
    """shared annotation of one event: location, frame, tandem flags."""
    removed = right - left - 1
    point = removed == 0
    loc, gq, ncont = gen.locate(left if point else left + 1, right if point else right - 1, point)
    d = dict(location=loc, gene='', gene_aa='', gene_strand='', n_genes_containing=ncont, frame_class='', net_bp=len(ins) - removed,
             ref_aa='', alt_aa='', aa_change='', gene_pos_aa='')
    if gq:
        q, sh = gq
        fc, net, ref_aa, alt_aa = gen.frame(q, sh, left, right, ins)
        d.update(gene=q['gid'], gene_aa=q['aa'], gene_strand='+' if q['strand'] > 0 else '-', frame_class=fc,
                 ref_aa=ref_aa, alt_aa=alt_aa)
        if alt_aa not in ('', -1):
            d['aa_change'] = alt_aa - ref_aa
        p = left + sh
        d['gene_pos_aa'] = ((p - q['start']) if q['strand'] > 0 else (q['end'] - p)) // 3 + 1
    # tandem flags on the event sequence (INS: inserted; DEL: removed; REP: none)
    S = ins if typ == 'INS' else (gen.sub(left + 1, right - 1) if typ == 'DEL' else '')
    t = tandem_eval(S, left, right, recs) if S and len(S) <= 20000 else None
    adj = adjacent_identity(gen, S, left, right) if S else ''
    d.update(tandem_unit=1 if t else 0, tr_unit=t['unit'] if t else '', tr_units_changed=t['units_changed'] if t else '',
             tr_edits=t['edits'] if t else '', tr_array=t['array'] if t else '',
             tr_array_copies=t['array_copies'] if t else '', tr_array_pmatch=t['array_pmatch'] if t else '',
             adjacent_identity=adj, tandem_adjacent=1 if (adj != '' and adj >= 0.9) else 0)
    d['tandem'] = 1 if (d['tandem_unit'] or d['tandem_adjacent']) else 0
    d['low_complexity'] = 1 if (t and t['unit'] < 6) else 0
    d['array_region'] = region_of(regions, left, right)
    d['dispersed_copies'] = dispersed(gen, aligners, S if S else ins, left, right, regions) if (S or ins) else ''
    return d


# ---------------------------------------------------------------- Part A
def part_a(gens, trf, aligners):
    known = {r['record_uid']: r for r in csv.DictReader(open(RECORDS), delimiter='\t')}
    rec2site = {}
    for s in csv.DictReader(open(SITES), delimiter='\t'):
        for rid in s['records'].split(','):
            rec2site[s['genome_id'] + '|' + rid] = s['site_id']
    me = {s['site_id']: s['me_class'] for s in csv.DictReader(open(MESITES))}
    rows, mism = [], []
    for g in GENOMES:
        gen = gens[g]
        recs, regions = trf[g]
        for line in open(VCF.format(g=g)):
            if line[0] == '#':
                continue
            f = line.rstrip('\n').split('\t')
            info = dict(kv.split('=', 1) if '=' in kv else (kv, '1') for kv in f[7].split(';'))
            typ = info.get('SVTYPE')
            if typ not in ('INS', 'DEL', 'REP'):
                continue
            if 'LOWER_BOUND' in f[6] or 'LOWER_BOUND' in info:
                continue
            pos, ref, alt = int(f[1]), f[3].upper(), f[4].upper()
            symbolic = alt.startswith('<')
            if symbolic:
                if typ != 'DEL':
                    left, right, ins = pos, int(info['END']) + 1, None      # inserted sequence not in the VCF
                else:
                    left, right, ins = pos, int(info['END']) + 1, ''
            else:
                if ref[0] == alt[0]:
                    left, right, ins = pos, pos + len(ref), alt[1:]
                else:
                    left, right, ins = pos - 1, pos + len(ref), alt
            uid = g + '|' + f[2]
            removed = right - left - 1
            row = dict(record_uid=uid, genome_id=g, record_id=f[2], type=typ, filter=f[6], start=left if removed == 0 else left + 1,
                       end=left if removed == 0 else right - 1, removed_bp=removed, inserted_bp='' if ins is None else len(ins),
                       event_bp=max(removed, 0 if ins is None else len(ins)), support=int(info.get('SUPPORT', 0)), af=info.get('AF', ''),
                       id_median=info.get('ID_MEDIAN', ''), homlen=info.get('HOMLEN', ''), tr_class_vcf=info.get('TR_CLASS', ''),
                       tandem_repeat_vcf=info.get('TANDEM_REPEAT', ''), hap=info.get('HAP', ''), reads=info.get('READS', ''),
                       in_release_table=1 if uid in known else 0)
            k = known.get(uid)
            if k and ins is not None:
                if (int(k['start']), int(k['end']), int(k['removed_bp']), int(k['inserted_bp'])) != (
                        row['start'], row['end'], removed, len(ins)):
                    mism.append(uid)
            if ins is None:
                loc, gq, ncont = gen.locate(left + 1, right - 1, False)
                row.update(location=loc, gene=gq[0]['gid'] if gq else '', gene_aa=gq[0]['aa'] if gq else '',
                           frame_class='no_alt_sequence' if gq else '', tandem=0, tandem_unit=0, tandem_adjacent=0,
                           low_complexity=0, array_region=region_of(regions, left, right), net_bp='')
            else:
                row.update(annotate_event(gen, recs, regions, aligners[g], typ, left, right, ins))
            row['_left'], row['_right'] = left, right
            row['site_id'] = rec2site.get(uid, '')
            rows.append(row)
    # sites: the table's site ids, other records join a site with a breakpoint within 30 bp, else a new site
    for g in GENOMES:
        rs = [r for r in rows if r['genome_id'] == g]
        bps = collections.defaultdict(list)
        for r in rs:
            if r['site_id']:
                bps[r['site_id']] += [r['_left'], r['_right'] - 1]
        n = 0
        for r in sorted((r for r in rs if not r['site_id']), key=lambda r: r['_left']):
            hit = [s for s, b in bps.items() if any(abs(x - y) <= SITE_BP for x in (r['_left'], r['_right'] - 1) for y in b)]
            if hit:
                r['site_id'] = hit[0]
            else:
                n += 1
                r['site_id'] = '%s_N%03d' % (g, n)
            bps[r['site_id']] += [r['_left'], r['_right'] - 1]
    for r in rows:
        mc = me.get(r['site_id'], 'not_in_table')
        r['me_class'] = mc
        r['mobile'] = 1 if mc not in ('none', 'not_in_table') else 0
    # dependent records: listed reads all carried by a better supported record of the same site
    by_site = collections.defaultdict(list)
    for r in rows:
        by_site[r['site_id']].append(r)
    for rs in by_site.values():
        for r in rs:
            mine = set(r['reads'].split('|')) - {''}
            r['dependent'] = ''
            for o in rs:
                if o is r or not mine:
                    continue
                if mine <= (set(o['reads'].split('|')) - {''}) and (o['support'], o['record_id']) > (r['support'], r['record_id']):
                    r['dependent'] = o['record_id']
    return rows, mism


# ---------------------------------------------------------------- Part B
def scan_bam(gen, recs, regions, aligners):
    bam = pysam.AlignmentFile(BAM.format(g=gen.g))
    rs, re_, gaps, events = [], [], [], []
    n_all = n_ok = 0
    for r in bam.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        n_all += 1
        if r.mapping_quality < B_MAPQ:
            continue
        pos, qpos, cols, big = r.reference_start, 0, 0, []
        for op, l in r.cigartuples:
            if op in (0, 7, 8):
                pos += l
                qpos += l
                cols += l
            elif op == 1:
                if l >= B_MIN:
                    big.append(('INS', pos, pos + 1, l, qpos))
                else:
                    cols += l
                qpos += l
            elif op == 2:
                if l >= B_MIN:
                    big.append(('DEL', pos + 1, pos + l, l, qpos))
                else:
                    cols += l
                pos += l
            elif op == 4:
                qpos += l
            elif op == 3:
                pos += l
        nm = r.get_tag('NM') - sum(b[3] for b in big)
        if cols == 0 or 1 - nm / cols < B_IDENT:
            continue
        n_ok += 1
        idx = len(rs)
        rs.append(r.reference_start + 1)
        re_.append(r.reference_end)
        zmw = '/'.join(r.query_name.split('/')[:2])
        for typ, a, b, l, qp in big:
            gaps.append((idx, a, b))
            if l <= B_MAX:
                seq = r.query_sequence[qp:qp + l].upper() if typ == 'INS' else ''
                events.append(dict(type=typ, pos=a, end=b, len=l, zmw=zmw, read=r.query_name, seq=seq))
    bam.close()
    # tandem status of every event (needed for the array rule of the clustering)
    cache = {}
    for e in events:
        if e['type'] == 'INS':
            key = ('INS', e['pos'], e['seq'])
            left, right, S = e['pos'], e['pos'] + 1, e['seq']
        else:
            key = ('DEL', e['pos'], e['end'])
            left, right, S = e['pos'] - 1, e['end'] + 1, gen.sub(e['pos'], e['end'])
        if key not in cache:
            t = tandem_eval(S, left, right, recs)
            cache[key] = (1 if t else 0, region_of(regions, left, right) if t else -1)
        e['tu'], e['region'] = cache[key]
    # clustering: union-find
    par = list(range(len(events)))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i

    order = sorted(range(len(events)), key=lambda i: (events[i]['type'], events[i]['pos']))
    for x, i in enumerate(order):
        for y in range(x + 1, len(order)):
            j = order[y]
            if events[j]['type'] != events[i]['type'] or events[j]['pos'] - events[i]['pos'] > B_POS:
                break
            if abs(events[j]['len'] - events[i]['len']) <= B_LEN:
                par[find(i)] = find(j)
    grp = collections.defaultdict(list)
    for i, e in enumerate(events):
        if e['tu'] and e['region'] >= 0:
            grp[(e['type'], e['region'])].append(i)
    for idxs in grp.values():
        idxs.sort(key=lambda i: events[i]['len'])
        for a, b in zip(idxs, idxs[1:]):
            if events[b]['len'] - events[a]['len'] <= B_LEN:
                par[find(a)] = find(b)
    cl = collections.defaultdict(list)
    for i in range(len(events)):
        cl[find(i)].append(events[i])
    import numpy as np
    rs_a, re_a = np.array(rs), np.array(re_)
    gaps_sorted = sorted(gaps, key=lambda x: x[1])
    out = []
    for members in cl.values():
        zm = {e['zmw'] for e in members}
        if len(zm) < B_MIN_ZMW:
            continue
        typ = members[0]['type']
        lmode = collections.Counter(e['len'] for e in members).most_common(1)[0][0]
        pmode = collections.Counter(e['pos'] for e in members if e['len'] == lmode).most_common(1)[0][0]
        rep = [e for e in members if e['len'] == lmode and e['pos'] == pmode][0]
        a, b = min(e['pos'] for e in members), max(e['end'] for e in members)
        span = set(np.nonzero((rs_a <= a - 200) & (re_a >= b + 200))[0].tolist())
        withgap = {i for i, x, y in gaps_sorted if x <= b + 50 and y >= a - 50}
        n_ref = len(span - withgap)
        if typ == 'INS':
            left, right, ins = rep['pos'], rep['pos'] + 1, rep['seq']
        else:
            left, right, ins = rep['pos'] - 1, rep['end'] + 1, ''
        row = dict(genome_id=gen.g, type=typ, pos=rep['pos'], end=rep['end'] if typ == 'DEL' else rep['pos'], len=lmode,
                   len_min=min(e['len'] for e in members), len_max=max(e['len'] for e in members), pos_min=a,
                   pos_max=max(e['pos'] for e in members), n_reads=len(members), n_zmw=len(zm), n_ref_reads=n_ref,
                   af=round(len(zm) / (len(zm) + n_ref), 4) if (len(zm) + n_ref) else '', example_read=rep['read'],
                   merged_by_array=1 if len({e['pos'] for e in members}) > 1 and max(e['pos'] for e in members) - a > B_POS else 0)
        row.update(annotate_event(gen, recs, regions, aligners, typ, left, right, ins))
        row['_left'], row['_right'] = left, right
        out.append(row)
    out.sort(key=lambda r: (r['pos'], r['type']))
    for i, r in enumerate(out, 1):
        r['cluster_id'] = '%s|cigar_%s_%d' % (gen.g, r['type'], i)
    stats = dict(genome_id=gen.g, primary_reads=n_all, reads_used=n_ok, cigar_events_30_499=len(events), clusters_ge2zmw=len(out))
    return out, stats


# ---------------------------------------------------------------- statistics (exact, no scipy)
def binom_pmf(k, n, p):
    return math.comb(n, k) * p ** k * (1 - p) ** (n - k)


def binom_sf(k, n, p):
    """P(X >= k)."""
    return sum(binom_pmf(i, n, p) for i in range(k, n + 1))


def binom_two_sided(k, n, p):
    if n == 0:
        return 1.0
    pk = binom_pmf(k, n, p)
    return min(1.0, sum(x for x in (binom_pmf(i, n, p) for i in range(n + 1)) if x <= pk * (1 + 1e-9)))


def clopper(k, n, conf=0.95):
    if n == 0:
        return 0.0, 1.0
    a = (1 - conf) / 2

    def solve(target, upper):
        lo, hi = 0.0, 1.0
        for _ in range(80):
            mid = (lo + hi) / 2
            v = (1 - binom_sf(k + 1, n, mid)) if upper else binom_sf(k, n, mid)   # P(X<=k) or P(X>=k)
            if upper:
                lo, hi = (mid, hi) if v > target else (lo, mid)
            else:
                lo, hi = (lo, mid) if v > target else (mid, hi)
        return (lo + hi) / 2
    low = 0.0 if k == 0 else solve(a, False)
    up = 1.0 if k == n else solve(a, True)
    return low, up


def fisher_two_sided(a, b, c, d):
    """2x2 table [[a, b], [c, d]]."""
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    if n == 0:
        return 1.0

    def pm(x):
        return math.comb(r1, x) * math.comb(r2, c1 - x) / math.comb(n, c1)
    p0 = pm(a)
    return min(1.0, sum(pm(x) for x in range(max(0, c1 - r2), min(r1, c1) + 1) if pm(x) <= p0 * (1 + 1e-9)))


def rate_ratio(k1, t1, k2, t2):
    """two Poisson counts with exposures t1, t2: ratio, exact two-sided P, 95 % interval."""
    n = k1 + k2
    if n == 0 or t1 == 0 or t2 == 0:
        return '', 1.0, '', ''
    p0 = t1 / (t1 + t2)
    P = binom_two_sided(k1, n, p0)
    lo, hi = clopper(k1, n)
    f = lambda p: (p / (1 - p)) * t2 / t1 if p < 1 else float('inf')
    rr = (k1 / t1) / (k2 / t2) if k2 else float('inf')
    return rr, P, f(lo), f(hi)


def fmt(x):
    if x == '' or x is None:
        return ''
    if isinstance(x, float):
        if x == float('inf'):
            return 'inf'
        return '%.3g' % x
    return str(x)


def write_tsv(path, rows, cols):
    with open(path, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            fh.write('\t'.join(fmt(r.get(c, '')) if isinstance(r.get(c, ''), float) and c not in (
                'adjacent_identity', 'af', 'tr_array_copies') else str(r.get(c, '')) for c in cols) + '\n')


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--trf', default=TRF_BIN)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    gens = {g: Genome(g) for g in GENOMES}
    with ThreadPoolExecutor(max_workers=min(a.threads, len(GENOMES))) as ex:
        res = list(ex.map(lambda g: run_trf(gens[g], os.path.join(a.out, 'trf'), a.trf), GENOMES))
    trf = dict(zip(GENOMES, res))
    aligners = {g: dict(asm20=mappy.Aligner(FASTA.format(g=g), preset='asm20', best_n=100),
                        sr=mappy.Aligner(FASTA.format(g=g), preset='sr', best_n=100)) for g in GENOMES}

    # ---- Part A
    A, mism = part_a(gens, trf, aligners)
    colsA = ['record_uid', 'genome_id', 'record_id', 'site_id', 'type', 'filter', 'start', 'end', 'removed_bp', 'inserted_bp',
             'event_bp', 'net_bp', 'support', 'af', 'id_median', 'homlen', 'in_release_table', 'me_class', 'mobile', 'dependent',
             'location', 'gene', 'gene_aa', 'gene_strand', 'gene_pos_aa', 'n_genes_containing', 'frame_class', 'ref_aa', 'alt_aa',
             'aa_change', 'tandem', 'tandem_unit', 'tr_unit', 'tr_units_changed', 'tr_edits', 'tr_array', 'tr_array_copies',
             'tr_array_pmatch', 'adjacent_identity', 'tandem_adjacent', 'low_complexity', 'dispersed_copies', 'tr_class_vcf',
             'tandem_repeat_vcf', 'hap', 'in_partB']
    # ---- Part B
    Bc, bstats = [], []
    for g in GENOMES:
        out, st = scan_bam(gens[g], trf[g][0], trf[g][1], aligners[g])
        Bc += out
        bstats.append(st)
    # match B clusters to A records
    for r in A:
        r['in_partB'] = ''
    for c in Bc:
        c['finddel_record'] = ''
        for r in A:
            if r['genome_id'] != c['genome_id'] or r['type'] != c['type'] or r['inserted_bp'] == '':
                continue
            ln = r['inserted_bp'] if r['type'] == 'INS' else r['removed_bp']
            if abs(ln - c['len']) > B_LEN:
                continue
            same_array = c['array_region'] >= 0 and c['array_region'] == r.get('array_region', -1) and c['tandem'] and r.get('tandem')
            if abs(r['_left'] - c['_left']) <= B_POS or same_array:
                c['finddel_record'] = r['record_id']
                r['in_partB'] = c['cluster_id']
                break
    colsB = ['cluster_id', 'site_id', 'site_mobile', 'site_me_class', 'genome_id', 'type', 'pos', 'end', 'len', 'len_min', 'len_max', 'pos_min', 'pos_max', 'n_reads',
             'n_zmw', 'n_ref_reads', 'af', 'merged_by_array', 'finddel_record', 'location', 'gene', 'gene_aa', 'gene_strand',
             'gene_pos_aa', 'n_genes_containing', 'frame_class', 'net_bp', 'ref_aa', 'alt_aa', 'aa_change', 'tandem', 'tandem_unit',
             'tr_unit', 'tr_units_changed', 'tr_edits', 'tr_array', 'tr_array_copies', 'tr_array_pmatch', 'adjacent_identity',
             'tandem_adjacent', 'low_complexity', 'dispersed_copies', 'example_read']
    write_tsv(os.path.join(a.out, 'partA_records.tsv'), A, colsA)
    write_tsv(os.path.join(a.out, 'partB_scan_stats.tsv'), bstats, ['genome_id', 'primary_reads', 'reads_used', 'cigar_events_30_499',
                                                                    'clusters_ge2zmw'])

    # ---- sanity
    byuid = {r['record_uid']: r for r in A}
    san, ok_all = [], True
    for g, rid, cls, net, alt in SANITY:
        r = byuid.get(g + '|' + rid)
        ok = bool(r) and r['frame_class'] == cls and r['net_bp'] == net and r['alt_aa'] == alt
        ok_all &= ok
        san.append(dict(record_uid=g + '|' + rid, expected='%s net %d alt %d aa' % (cls, net, alt),
                        found='%s net %s alt %s aa' % (r['frame_class'], r['net_bp'], r['alt_aa']) if r else 'record not found',
                        reproduced='yes' if ok else 'NO'))
    san.append(dict(record_uid='records.tsv coordinates', expected='265 records agree', found='%d of %d in the table, %d disagree%s' % (
        sum(r['in_release_table'] for r in A), 265, len(mism), (': ' + ','.join(mism)) if mism else ''),
        reproduced='yes' if (not mism and sum(r['in_release_table'] for r in A) == 265) else 'NO'))
    for g in GENOMES:
        san.append(dict(record_uid=g + ' genes', expected='', found='; '.join(gens[g].notes), reproduced=''))
    write_tsv(os.path.join(a.out, 'sanity.tsv'), san, ['record_uid', 'expected', 'found', 'reproduced'])

    # ---- union sites: every Part A record and Part B cluster is a member of ONE site. A cluster takes the site of its
    # Finddel record; a cluster without one joins a Part A site of the same genome with a breakpoint within 30 bp (or in
    # the same tandem array region when both are tandem-unit events), else clusters group among themselves by that rule.
    # The representative of a site is its best supported member (reads; a Finddel record wins a tie).
    members = collections.defaultdict(list)
    for r in A:
        members[r['site_id']].append(dict(kind='A', id=r['record_id'], genome_id=r['genome_id'], type=r['type'], pos=r['start'],
                                          end=r['end'], event_bp=r['event_bp'], net_bp=r['net_bp'], reads=r['support'], af=r['af'],
                                          location=r['location'], gene=r['gene'], gene_aa=r['gene_aa'], frame_class=r['frame_class'],
                                          alt_aa=r.get('alt_aa', ''), aa_change=r.get('aa_change', ''), tandem=r['tandem'],
                                          tandem_unit=r['tandem_unit'], tr_unit=r.get('tr_unit', ''),
                                          tr_units_changed=r.get('tr_units_changed', ''), low_complexity=r['low_complexity'],
                                          dispersed_copies=r.get('dispersed_copies', ''), dependent=r['dependent'],
                                          left=r['_left'], right=r['_right'], region=r.get('array_region', -1),
                                          mobile=r['mobile'], me_class=r['me_class']))
    rec_site = {(r['genome_id'], r['record_id']): r['site_id'] for r in A}
    nb = collections.Counter()
    for c in Bc:
        m = dict(kind='B', id=c['cluster_id'].split('|')[1], genome_id=c['genome_id'], type=c['type'], pos=c['pos'], end=c['end'],
                 event_bp=c['len'], net_bp=c['net_bp'], reads=c['n_zmw'], af=c['af'], location=c['location'], gene=c['gene'],
                 gene_aa=c['gene_aa'], frame_class=c['frame_class'], alt_aa=c['alt_aa'], aa_change=c['aa_change'],
                 tandem=c['tandem'], tandem_unit=c['tandem_unit'], tr_unit=c['tr_unit'], tr_units_changed=c['tr_units_changed'],
                 low_complexity=c['low_complexity'], dispersed_copies=c['dispersed_copies'], dependent='', left=c['_left'],
                 right=c['_right'], region=c['array_region'], mobile=0, me_class='not_in_table')
        sid = rec_site.get((c['genome_id'], c['finddel_record'])) if c['finddel_record'] else None
        if sid is None:
            for s2, ms in members.items():
                if ms[0]['genome_id'] != c['genome_id']:
                    continue
                if any(min(abs(m['left'] - o['left']), abs(m['right'] - o['right'])) <= SITE_BP or (
                        m['tandem_unit'] and o['tandem'] and m['region'] >= 0 and m['region'] == o['region']) for o in ms):
                    sid = s2
                    break
        if sid is None:
            nb[c['genome_id']] += 1
            sid = '%s_B%03d' % (c['genome_id'], nb[c['genome_id']])
        c['site_id'] = sid
        members[sid].append(m)
    U = []
    for sid, ms in members.items():
        indep = [m for m in ms if not m['dependent']] or ms
        rep = max(indep, key=lambda m: (int(m['reads']), m['kind'] == 'A', int(m['event_bp'])))
        classes = sorted({m['frame_class'] for m in indep if m['frame_class']})
        kinds = {m['kind'] for m in ms}
        mob = max(m['mobile'] for m in ms)
        U.append(dict(unit_id=sid, source='A+B' if len(kinds) == 2 else kinds.pop(), genome_id=rep['genome_id'],
                      records=','.join(m['id'] for m in ms), rep=rep['id'], type=rep['type'], pos=rep['pos'], end=rep['end'],
                      event_bp=rep['event_bp'], net_bp=rep['net_bp'], reads=rep['reads'], af=rep['af'], mobile=mob,
                      me_class=[m['me_class'] for m in ms if m['mobile'] == mob][0], location=rep['location'], gene=rep['gene'],
                      gene_aa=rep['gene_aa'], frame_class=rep['frame_class'], alt_aa=rep['alt_aa'], aa_change=rep['aa_change'],
                      tandem=rep['tandem'], tandem_unit=rep['tandem_unit'], tr_unit=rep['tr_unit'],
                      tr_units_changed=rep['tr_units_changed'], low_complexity=rep['low_complexity'],
                      dispersed_copies=rep['dispersed_copies'], n_alleles=len(indep),
                      mixed_frame_classes='|'.join(classes) if len(classes) > 1 else '',
                      size_class='ge500' if int(rep['event_bp']) >= 500 else 'lt500'))
    site_mob = {u['unit_id']: (u['mobile'], u['me_class']) for u in U}
    for c in Bc:      # a cluster at a mobile-element site of Part A is a view of that element, not an independent event
        c['site_mobile'], c['site_me_class'] = site_mob[c['site_id']]
    write_tsv(os.path.join(a.out, 'partB_clusters.tsv'), Bc, colsB)
    U.sort(key=lambda u: (GENOMES.index(u['genome_id']), u['pos']))
    colsU = ['unit_id', 'source', 'genome_id', 'records', 'rep', 'type', 'pos', 'end', 'event_bp', 'net_bp', 'reads', 'af', 'mobile',
             'me_class', 'location', 'gene', 'gene_aa', 'frame_class', 'alt_aa', 'aa_change', 'tandem', 'tr_unit', 'tr_units_changed',
             'tandem_unit', 'low_complexity', 'dispersed_copies', 'n_alleles', 'mixed_frame_classes', 'size_class']
    write_tsv(os.path.join(a.out, 'union_sites.tsv'), U, colsU)

    # ---- event sets for the tests (uniform dicts)
    def unitA_records():
        return [dict(genome_id=r['genome_id'], location=r['location'], frame_class=r['frame_class'], mobile=r['mobile'],
                     tandem=r['tandem'], tandem_unit=r['tandem_unit'], low_complexity=r['low_complexity'], reads=r['support'],
                     event_bp=r['event_bp'], dispersed_copies=r.get('dispersed_copies', '')) for r in A if not r['dependent']]

    def unitA_sites():
        out = []       # Part A alone: its sites with the best supported independent RECORD as representative
        bs = collections.defaultdict(list)
        for r in A:
            bs[r['site_id']].append(r)
        for rs in bs.values():
            ind = [r for r in rs if not r['dependent']] or rs
            r = max(ind, key=lambda r: (r['support'], r['event_bp']))
            out.append(dict(genome_id=r['genome_id'], location=r['location'], frame_class=r['frame_class'], mobile=max(x['mobile'] for x in rs),
                            tandem=r['tandem'], tandem_unit=r['tandem_unit'], low_complexity=r['low_complexity'], reads=r['support'],
                            event_bp=r['event_bp'], dispersed_copies=r.get('dispersed_copies', '')))
        return out

    def unitB():
        return [dict(genome_id=c['genome_id'], location=c['location'], frame_class=c['frame_class'], mobile=c['site_mobile'], tandem=c['tandem'],
                     tandem_unit=c['tandem_unit'], low_complexity=c['low_complexity'], reads=c['n_zmw'], event_bp=c['len'],
                     dispersed_copies=c['dispersed_copies']) for c in Bc]
    sets = [('A_records', unitA_records()), ('A_sites', unitA_sites()), ('B_clusters', unitB()), ('union_sites', U)]
    FRAMED = ('in_frame', 'in_frame_new_stop', 'in_frame_stop_lost', 'frameshift', 'start_lost')
    variants = [('all', lambda u: True), ('drop_susan_543_C', lambda u: u['genome_id'] != SAME_STRAIN_DROP),
                ('reads_ge3', lambda u: int(u['reads']) >= 3),
                ('drop_susan_543_C+reads_ge3', lambda u: u['genome_id'] != SAME_STRAIN_DROP and int(u['reads']) >= 3)]
    strata = [('all_sizes', lambda u: True), ('ge500bp', lambda u: int(u['event_bp']) >= 500), ('lt500bp', lambda u: int(u['event_bp']) < 500)]
    tand = [('any', lambda u: True), ('tandem', lambda u: u['tandem'] == 1), ('not_tandem', lambda u: u['tandem'] != 1)]
    T = []
    for sname, units in sets:
        for vname, vf in variants:
            for stname, stf in strata:
                for tname, tf in tand:
                    for excl in ('main', 'sens_also_drop_dispersed'):
                        base = [u for u in units if vf(u) and stf(u) and tf(u) and not u['mobile'] and not u['low_complexity']
                                and u['frame_class'] in FRAMED]
                        if excl != 'main':
                            base = [u for u in base if not (u['dispersed_copies'] not in ('', 0) and not u['tandem_unit'])]
                        gi = [u for u in base if u['location'] == 'giant']
                        od = [u for u in base if u['location'] == 'ordinary']
                        k1, n1 = sum(u['frame_class'] == 'in_frame' for u in gi), len(gi)
                        k2, n2 = sum(u['frame_class'] == 'in_frame' for u in od), len(od)
                        T.append(dict(test='1_binomial_vs_one_third', set=sname, variant=vname, size=stname, tandem=tname, filter=excl,
                                      group='giant', in_frame=k1, n=n1, frac=(k1 / n1) if n1 else '',
                                      p=binom_sf(k1, n1, 1 / 3) if n1 else '', note='P(X >= in_frame | n, 1/3), one-sided'))
                        T.append(dict(test='1_binomial_vs_one_third', set=sname, variant=vname, size=stname, tandem=tname, filter=excl,
                                      group='ordinary', in_frame=k2, n=n2, frac=(k2 / n2) if n2 else '',
                                      p=binom_sf(k2, n2, 1 / 3) if n2 else '', note='P(X >= in_frame | n, 1/3), one-sided'))
                        T.append(dict(test='2_fisher_giant_vs_ordinary', set=sname, variant=vname, size=stname, tandem=tname,
                                      filter=excl, group='giant|ordinary', in_frame='%d|%d' % (k1, k2), n='%d|%d' % (n1, n2),
                                      frac='%s|%s' % (fmt(k1 / n1) if n1 else 'NA', fmt(k2 / n2) if n2 else 'NA'),
                                      p=fisher_two_sided(k1, n1 - k1, k2, n2 - k2) if (n1 and n2) else '',
                                      note='Fisher exact, two-sided'))
    # low-complexity events, tabulated apart
    for sname, units in sets:
        lc = [u for u in units if u['low_complexity'] and u['frame_class'] in FRAMED]
        for loc in ('giant', 'ordinary'):
            x = [u for u in lc if u['location'] == loc]
            T.append(dict(test='0_low_complexity_excluded', set=sname, variant='all', size='all_sizes', tandem='unit<6bp', filter='',
                          group=loc, in_frame=sum(u['frame_class'] == 'in_frame' for u in x), n=len(x), frac='', p='',
                          note='events in arrays with unit < 6 bp, excluded from tests 1 to 3'))
    # test 3: rates per Mb (union sites)
    for vname, vf in variants:
        glist = [g for g in GENOMES if not (vname.startswith('drop') and g == SAME_STRAIN_DROP)]
        for scope in glist + ['pooled']:
            gg = glist if scope == 'pooled' else [scope]
            t_g = sum(gens[g].cds_bp['giant'] for g in gg) / 1e6
            t_o = sum(gens[g].cds_bp['ordinary'] for g in gg) / 1e6
            t_i = sum(gens[g].intergenic_bp for g in gg) / 1e6
            us = [u for u in U if vf(u) and u['genome_id'] in gg and not u['low_complexity']]
            classes = [('in_frame_nonmobile', lambda u: not u['mobile'] and u['frame_class'] == 'in_frame'),
                       ('not_in_frame_nonmobile', lambda u: not u['mobile'] and u['frame_class'] in FRAMED and u['frame_class'] != 'in_frame'),
                       ('any_nonmobile', lambda u: not u['mobile']), ('mobile', lambda u: u['mobile'] == 1)]
            for cname, cf in classes:
                kg = sum(1 for u in us if cf(u) and u['location'] == 'giant')
                ko = sum(1 for u in us if cf(u) and u['location'] == 'ordinary')
                ki = sum(1 for u in us if cf(u) and u['location'] == 'intergenic')
                km = sum(1 for u in us if cf(u) and u['location'] == 'multi')
                rr, P, lo, hi = rate_ratio(kg, t_g, ko, t_o)
                T.append(dict(test='3_rate_per_Mb', set='union_sites', variant=vname, size='all_sizes', tandem='any', filter=cname,
                              group=scope, in_frame='', n='giant %d / %.4f Mb; ordinary %d / %.4f Mb; intergenic %d / %.4f Mb; multi %d' % (
                                  kg, t_g, ko, t_o, ki, t_i, km),
                              frac='rate/Mb giant %s ordinary %s intergenic %s' % (fmt(kg / t_g), fmt(ko / t_o), fmt(ki / t_i)),
                              p=P, note='rate ratio giant/ordinary %s (95%% CI %s to %s), exact conditional test' % (fmt(rr), fmt(lo), fmt(hi))))
    write_tsv(os.path.join(a.out, 'tests.tsv'), T, ['test', 'set', 'variant', 'size', 'tandem', 'filter', 'group', 'in_frame', 'n', 'frac', 'p', 'note'])

    # ---- the giant-gene in-gene table (report)
    G = []
    for r in A:
        if r['location'] == 'giant':
            G.append(dict(source='A', id=r['record_uid'], gene=r['gene'], gene_aa=r['gene_aa'], gene_pos_aa=r.get('gene_pos_aa', ''),
                          type=r['type'], length=r['event_bp'], net_bp=r['net_bp'], reads=r['support'], af=r['af'], mobile=r['me_class'],
                          tandem=('%s bp x %s (%s edits)' % (r['tr_unit'], r['tr_units_changed'], r['tr_edits'])) if r.get('tandem_unit') else (
                              'adjacent copy %.2f' % r['adjacent_identity'] if r.get('tandem_adjacent') else 'no'),
                          low_complexity=r['low_complexity'], frame_class=r['frame_class'], alt_aa=r.get('alt_aa', ''),
                          dependent=r['dependent'], also=r['in_partB'], filter=r['filter']))
    for c in Bc:
        if c['location'] == 'giant':
            G.append(dict(source='B', id=c['cluster_id'], gene=c['gene'], gene_aa=c['gene_aa'], gene_pos_aa=c['gene_pos_aa'],
                          type=c['type'], length=c['len'], net_bp=c['net_bp'], reads=c['n_zmw'], af=c['af'], mobile=c['site_me_class'],
                          tandem=('%s bp x %s (%s edits)' % (c['tr_unit'], c['tr_units_changed'], c['tr_edits'])) if c['tandem_unit'] else (
                              'adjacent copy %.2f' % c['adjacent_identity'] if c['tandem_adjacent'] else 'no'),
                          low_complexity=c['low_complexity'], frame_class=c['frame_class'], alt_aa=c['alt_aa'], dependent='',
                          also=c['finddel_record'], filter=''))
    write_tsv(os.path.join(a.out, 'giant_gene_events.tsv'), G, ['source', 'id', 'gene', 'gene_aa', 'gene_pos_aa', 'type', 'length', 'net_bp',
                                                                'reads', 'af', 'mobile', 'tandem', 'low_complexity', 'frame_class', 'alt_aa',
                                                                'dependent', 'also', 'filter'])
    # exposures
    E = [dict(genome_id=g, genome_bp=gens[g].L, n_genes=len(gens[g].genes), n_giant=sum(q['aa'] >= GIANT_AA for q in gens[g].genes),
              giant_cds_bp=gens[g].cds_bp['giant'], ordinary_cds_bp=gens[g].cds_bp['ordinary'], intergenic_bp=gens[g].intergenic_bp)
         for g in GENOMES]
    write_tsv(os.path.join(a.out, 'exposure.tsv'), E, ['genome_id', 'genome_bp', 'n_genes', 'n_giant', 'giant_cds_bp', 'ordinary_cds_bp', 'intergenic_bp'])
    with open(os.path.join(a.out, 'README.txt'), 'w') as fh:
        fh.write('partA_records.tsv\tevery complete INS / DEL / REP record of the five Finddel VCFs, any length: gene, frame class, tandem flags, mobile class\n'
                 'partB_clusters.tsv\tindependent CIGAR scan (30 to 499 bp, >= 2 ZMWs, reads >= 0.995): one row per cluster\n'
                 'partB_scan_stats.tsv\treads read / used and clusters per genome\n'
                 'union_sites.tsv\tone row per site: Part A records and Part B clusters merged by site (30 bp or the same tandem array), representative = best supported member\n'
                 'giant_gene_events.tsv\tevery event inside a gene >= 2,000 aa (both parts)\n'
                 'tests.tsv\ttests 0 to 3 with every count (variants: all, susan_543_C dropped, >= 3 reads)\n'
                 'sanity.tsv\tthe eight known frame calls, the coordinate check against records.tsv, the gene joins\n'
                 'exposure.tsv\tcoding bp of giant and ordinary genes and intergenic bp per genome (denominators of test 3)\n'
                 'trf/\tTRF 4.09 output per genome (2 7 7 80 10 50 2000 -h -ngs)\n'
                 'commands.txt\tthe command lines as run\n')
    print('sanity all reproduced:', ok_all, '| records.tsv mismatches:', len(mism))
    for s in san:
        print('  ', s['record_uid'], '|', s['expected'], '|', s['found'], '|', s['reproduced'])


if __name__ == '__main__':
    main()
