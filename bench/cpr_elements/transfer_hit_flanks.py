#!/usr/bin/env python
"""Step 2b stage 2: who carries the element on a hit contig? Map the contig sequence OUTSIDE the element hit (up to 30 kb per
side) to the 64 batch CPR genomes + 6 curated Saccharibacteria genomes and add three columns to transfer/assembly_hits.tsv:
flank_best_genome, flank_aligned_bp, flank_identity, flank_host_relation.

Usage: python transfer_hit_flanks.py <CAT dir>   (login node, minutes; minimap2 -x asm20 -c, 8 threads)
flank_host_relation: flank_maps_to_element_host_genome (best genome is one of the element's catalogue genomes),
flank_maps_to_other_CPR_genome (another CPR genome of the panel), no_CPR_genome_match (< 2 kb aligned at >= 0.90 identity: the contig is
not one of the 70 panel genomes' relatives at this threshold, e.g. a non-CPR host or a free element / plasmid), contig_too_short
(< 2 kb flank outside the hit).
"""
import csv
import subprocess
import sys
from collections import defaultdict

import pysam

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
FL = 30000


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def main():
    hits = read_tsv(T + 'assembly_hits.tsv')
    asm = {l.split('\t')[0]: l.split('\t')[1] for l in open(T + 'assemblies.tsv')}
    cat = read_tsv(CAT + 'catalogue.tsv')
    own = defaultdict(set)
    for r in cat:
        own[r['element_id']].add(r['genome_id'])
    fas = {}
    q = open(T + 'hit_flanks.fa', 'w')
    meta = {}
    for i, h in enumerate(hits):
        if h['contig_class'] == 'own_genome':
            continue
        a = h['assembly']
        if a not in fas:
            fas[a] = pysam.FastaFile(asm[a])
        s, e, L = int(h['contig_start']) - 1, int(h['contig_end']), int(h['contig_len'])
        segs = []
        if s > 0:
            segs.append(('L', fas[a].fetch(h['contig'], max(0, s - FL), s)))
        if e < L:
            segs.append(('R', fas[a].fetch(h['contig'], e, min(L, e + FL))))
        tot = sum(len(x[1]) for x in segs)
        if tot < 2000:
            meta[i] = None
            continue
        meta[i] = tot
        for side, sq in segs:
            q.write('>%d|%s\n%s\n' % (i, side, sq))
    q.close()
    # reference = the 70 genomes, name = genome id
    ref = T + 'hit_flank_ref.fa'
    with open(ref, 'w') as w:
        for l in open(T + 'ani/genomes_all.txt'):
            p = l.strip()
            g = p.split('/')[-1].replace('.fa', '')
            for line in open(p):
                if line[0] == '>':
                    w.write('>%s\n' % g)
                else:
                    w.write(line)
    p = subprocess.run(['minimap2', '-x', 'asm20', '-c', '-t', '8', '--secondary=no', ref, T + 'hit_flanks.fa'], capture_output=True, text=True)
    best = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    for l in p.stdout.splitlines():
        f = l.split('\t')
        i = int(f[0].split('|')[0])
        m, b = int(f[9]), int(f[10])
        if b >= 500 and m / b >= 0.90:
            best[i][f[5]][0] += m
            best[i][f[5]][1] += b
    new = []
    for i, h in enumerate(hits):
        if h['contig_class'] == 'own_genome':
            new.append(('', '', '', 'own_genome'))
            continue
        if meta.get(i) is None:
            new.append(('', '', '', 'contig_too_short'))
            continue
        d = best.get(i, {})
        if not d:
            new.append(('', '0', '', 'no_CPR_genome_match'))
            continue
        g, (m, b) = max(d.items(), key=lambda kv: kv[1][1])
        if b < 2000:
            new.append((g, str(b), '%.4f' % (m / b), 'no_CPR_genome_match'))
        elif g in own[h['element_id']]:
            new.append((g, str(b), '%.4f' % (m / b), 'flank_maps_to_element_host_genome'))
        else:
            new.append((g, str(b), '%.4f' % (m / b), 'flank_maps_to_other_CPR_genome'))
    cols = list(hits[0].keys()) + ['flank_best_genome', 'flank_aligned_bp', 'flank_identity', 'flank_host_relation']
    with open(T + 'assembly_hits.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for h, n in zip(hits, new):
            w.write('\t'.join([h[c] for c in list(hits[0].keys())] + list(n)) + '\n')
    from collections import Counter
    print(Counter(n[3] for n in new))


main()
