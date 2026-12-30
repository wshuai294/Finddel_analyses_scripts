#!/usr/bin/env python
"""Step 2b Q3, part 1: build the junction constructs of every selected batch record (DEL / INS, element >= 5 kb with an
integrase) -> CAT/transfer/excision/<sample>.constructs.fa, records.tsv (one row per record), samples.tsv (sample, reads_fq).

Usage: python transfer_excision_build.py <CAT dir>
Per record (E = element sequence, L / R = FLANK bp of host sequence left / right of the element, wrapped on circular genomes):
  <rec>|EMPTY  = L + R                    junction at FLANK           (attB, element absent)
  <rec>|OCC_L  = L + E[:FLANK]            junction at FLANK           (element-host junction, left)
  <rec>|OCC_R  = E[-FLANK:] + R           junction at FLANK           (element-host junction, right)
  <rec>|CIRC   = E[-FLANK:] + E[:FLANK]   junction at FLANK           (attP, circular junction)
  <rec>|TAND   = L + E + E + R            E|E junction at FLANK+len(E); a tandem duplicate in the host (decoy and flank test)
Coordinates (1-based, Finddel): DEL removed interval = (pos, end] i.e. 0-based [pos, end); INS pos = base before the insertion,
E = ALT without the pad base (catalogue all_records.fna); L = ref[pos-FLANK:pos], R = ref[end:end+FLANK] (INS: end = pos).
Priority tier 1 = the element has AF < 0.9 in some record or both INS and DEL records (both alleles shown), else 2.
"""
import csv
import os
import sys
from collections import defaultdict

import pysam

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
FLANK = 1000
F = '/groups/banfield/projects/multienv/findel/'


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def wrap(fa, contig, s, e):
    """0-based half-open [s, e) with circular wrap."""
    n = fa.get_reference_length(contig)
    if 0 <= s and e <= n:
        return fa.fetch(contig, s, e)
    out = []
    i = s
    while i < e:
        a = i % n
        b = min(n, a + (e - i))
        out.append(fa.fetch(contig, a, b))
        i += b - a
    return ''.join(out)


def main():
    m = {x['element_id']: x for x in read_tsv(T + 'machinery.tsv')}
    cat = read_tsv(CAT + 'catalogue.tsv')
    man = {x['genome_id']: x for x in read_tsv(F + 'batch/CPR/manifest.tsv')}
    seqs = {}
    cur = None
    for l in open(CAT + 'all_records.fna'):
        if l[0] == '>':
            cur = l[1:].strip().split()[0]
            seqs[cur] = []
        else:
            seqs[cur].append(l.strip())
    by_el = defaultdict(list)
    for r in cat:
        el = r['element_id']
        if r['source'] == 'batch' and r['type'] in ('DEL', 'INS') and int(m[el]['length']) >= 5000 and \
                (m[el]['lsr'] == '1' or m[el]['tyr_integrase'] == '1'):
            by_el[el].append(r)
    os.makedirs(T + 'excision', exist_ok=True)
    handles, recs = {}, []
    for el, lst in sorted(by_el.items()):
        types = set(r['type'] for r in lst)
        tier = 1 if (len(types) > 1 or any(r['af'] and float(r['af']) < 0.9 for r in lst)) else 2
        for r in lst:
            gid = r['genome_id']
            fa = pysam.FastaFile(F + 'batch/CPR/genomes/%s/%s.fa' % (gid, gid))
            contig = fa.references[0]
            assert contig == r['contig'], (contig, r['contig'])
            pos, end = int(r['pos']), int(r['end'])
            if r['type'] == 'DEL':
                E = fa.fetch(contig, pos, end).upper()
                assert len(E) == int(r['seq_len']), (r['id'], len(E), r['seq_len'])
                L = wrap(fa, contig, pos - FLANK, pos).upper()
                R = wrap(fa, contig, end, end + FLANK).upper()
            else:
                key = '%s|%s|%s|%s' % (r['source'], gid, r['sample'], r['id'])
                E = ''.join(seqs[key]).upper()
                assert len(E) == int(r['seq_len']), (key, len(E), r['seq_len'])
                L = wrap(fa, contig, pos - FLANK, pos).upper()
                R = wrap(fa, contig, pos, pos + FLANK).upper()
            rec = '%s|%s|%s' % (el, gid, r['id'])
            cons = {
                'EMPTY': L + R, 'OCC_L': L + E[:FLANK], 'OCC_R': E[-FLANK:] + R, 'CIRC': E[-FLANK:] + E[:FLANK],
                'TAND': L + E + E + R}
            smp = r['sample']
            if smp not in handles:
                handles[smp] = open(T + 'excision/%s.constructs.fa' % smp, 'w')
            for k, s in cons.items():
                handles[smp].write('>%s|%s\n%s\n' % (rec, k, s))
            recs.append(dict(rec=rec, element_id=el, genome_id=gid, sample=smp, record_id=r['id'], type=r['type'], pos=pos,
                             end=end, element_len=len(E), af=r['af'], support=r['support'], tier=tier,
                             lsr=m[el]['lsr'], tyr=m[el]['tyr_integrase'], allele_states=r.get('allele_states', '')))
    for h in handles.values():
        h.close()
    cols = list(recs[0].keys())
    with open(T + 'excision/records.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for x in recs:
            w.write('\t'.join(str(x[c]) for c in cols) + '\n')
    with open(T + 'excision/samples.tsv', 'w') as w:
        for smp in sorted(handles):
            fq = [v['reads_fq'] for v in man.values() if v['sample'] == smp][0]
            w.write('%s\t%s\n' % (smp, fq))
    print(len(recs), 'records', len(by_el), 'elements', len(handles), 'samples',
          sum(1 for e in by_el if any(r['tier'] == 1 for r in recs if r['element_id'] == e)), 'tier-1 elements')


main()
