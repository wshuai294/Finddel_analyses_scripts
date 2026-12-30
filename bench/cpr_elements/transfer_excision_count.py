#!/usr/bin/env python
"""Step 2b Q3, part 2: count reads per junction construct -> CAT/transfer/excision_reads.tsv (per element) and
excision_reads_per_record.tsv (per record), plus excision_curated_alleles.tsv (stored curated allele_reads tables).

Usage: python transfer_excision_count.py <CAT dir>
Input: transfer/excision/<sample>.reads.bam (minimap2 -ax map-hifi of the sample's whole-metagenome HiFi reads against that
sample's record constructs; -F 4, secondary kept), records.tsv (transfer_excision_build.py).
A read SPANS a junction when one of its alignments to the construct covers FLANK +- ANCHOR (>= 300 bp each side of the junction
at position 1000; for TAND, of the E|E junction) at alignment identity >= 0.98 (identity = (aligned columns - NM) / aligned columns).
Why TAND carries the circular junction: a read crossing the E|E junction aligns best to TAND (L + E + E + R, a 5 kb+ target) and to the
2 kb CIRC construct only as a lower-scoring secondary, so the E|E junction of TAND is the primary evidence for circular / tandem
reads; CIRC alignments (when reported) are added. For the occupied state the two element-host junctions of TAND count like OCC_L /
OCC_R. A free circle read has no host flank in any alignment; a tandem read aligns best to the TAND of its own genome and reaches
the flank (a read from a circle maps equally to the TAND of every record of the element and never reaches a flank).
Per record:
  occupied_left / occupied_right : reads spanning OCC_L / OCC_R (element-host junctions = element integrated)
  occupied_any                   : reads spanning either
  empty                          : reads spanning EMPTY (attB, element absent)
  circ_raw                       : reads spanning the E|E junction of TAND / CIRC (genome-unchecked: includes repeat-derived reads)
  circ_total                     : circ_raw reads verified against the host genomes (circ_verified.tsv, transfer_excision_circ_check.py)
  circ_tandem_consistent         : circ_total reads whose TAND alignment (L + E + E + R) spans the E|E junction AND reaches >= 100 bp
                                   into a host flank (the read continues into host sequence: a tandem duplicate, not a free circle)
  circ_without_flank             : circ_total - circ_tandem_consistent (free circle, or a tandem copy the read cannot reach out of)
  tandem_test_power              : 1 when the element is <= 10 kb (a read spanning the E|E junction can reach a flank), else 0
A read is counted once per class; a read mapping to several constructs of one record is judged per class independently.
Element rows: unique read names over all records of the element (a read shared between records is counted once).
"""
import csv
import glob
import os
import re
import sys
from collections import defaultdict

import pysam

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
FLANK, ANCHOR, MIN_ID, REACH = 1000, 300, 0.98, 100
F = '/groups/banfield/projects/multienv/findel/'
CUR = F + 'curated_cpr/summary/2026-11-06_50c1fe7/'


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def ident(a):
    cols = 0
    for op, n in a.cigartuples or []:
        if op in (0, 1, 2, 7, 8):
            cols += n
    nm = a.get_tag('NM') if a.has_tag('NM') else 0
    return (cols - nm) / cols if cols else 0.0


def main():
    recs = read_tsv(T + 'excision/records.tsv')
    elen = {r['rec']: int(r['element_len']) for r in recs}
    classes = ('OCC_L', 'OCC_R', 'EMPTY', 'CIRC', 'TAND_SPAN', 'TAND_FLANK')
    reads = defaultdict(lambda: defaultdict(set))   # rec -> class -> read names
    for bam in sorted(glob.glob(T + 'excision/*.reads.bam')):
        smp = os.path.basename(bam).replace('.reads.bam', '')
        with pysam.AlignmentFile(bam, 'rb', check_sq=False) as af:
            for a in af:
                if a.is_unmapped:
                    continue
                ref = a.reference_name
                rec, kind = ref.rsplit('|', 1)
                rs, re_ = a.reference_start, a.reference_end
                if ident(a) < MIN_ID:
                    continue
                if kind in ('OCC_L', 'OCC_R', 'EMPTY', 'CIRC'):
                    if rs <= FLANK - ANCHOR and re_ >= FLANK + ANCHOR:
                        reads[rec][kind].add(a.query_name)
                elif kind == 'TAND':
                    n = elen[rec]
                    J1, J, J2 = FLANK, FLANK + n, FLANK + 2 * n
                    tl = af.get_reference_length(ref)
                    if rs <= J1 - ANCHOR and re_ >= J1 + ANCHOR:
                        reads[rec]['OCC_L'].add(a.query_name)       # host | E(first copy) junction
                    if rs <= J2 - ANCHOR and re_ >= J2 + ANCHOR:
                        reads[rec]['OCC_R'].add(a.query_name)       # E(second copy) | host junction
                    if rs <= J - ANCHOR and re_ >= J + ANCHOR:
                        reads[rec]['CIRC'].add(a.query_name)        # E|E junction (the circular junction too)
                        reads[rec]['TAND_SPAN'].add(a.query_name)
                        if rs <= FLANK - REACH or re_ >= tl - FLANK + REACH:
                            reads[rec]['TAND_FLANK'].add(a.query_name)
    # verified junction reads (transfer_excision_circ_check.py): better explained by the construct than by the host genomes
    ver = defaultdict(dict)
    vp = T + 'excision/circ_verified.tsv'
    if os.path.exists(vp):
        for x in read_tsv(vp):
            ver[x['rec']][x['read']] = int(x['reaches_flank'])
    else:
        print('WARNING: circ_verified.tsv missing, circular counts are RAW (genome-unchecked)', file=sys.stderr)
    rows = []
    for r in recs:
        d = reads[r['rec']]
        raw = d['CIRC']
        if os.path.exists(vp):
            circ = set(ver[r['rec']])
            tand = set(k for k, v in ver[r['rec']].items() if v)
        else:
            circ = raw
            tand = circ & d['TAND_FLANK']
        occ = d['OCC_L'] | d['OCC_R']
        rows.append(dict(
            rec=r['rec'], element_id=r['element_id'], genome_id=r['genome_id'], sample=r['sample'], type=r['type'],
            element_len=r['element_len'], af=r['af'], occupied_left=len(d['OCC_L']), occupied_right=len(d['OCC_R']),
            occupied_any=len(occ), empty=len(d['EMPTY']), circ_raw=len(raw), circ_total=len(circ), circ_tandem_consistent=len(tand),
            circ_without_flank=len(circ - tand), tandem_test_power=int(int(r['element_len']) <= 10000),
            _occ=occ, _empty=d['EMPTY'], _circ=circ, _tand=tand, _raw=raw))
    cols = ['rec', 'element_id', 'genome_id', 'sample', 'type', 'element_len', 'af', 'occupied_left', 'occupied_right',
            'occupied_any', 'empty', 'circ_raw', 'circ_total', 'circ_tandem_consistent', 'circ_without_flank', 'tandem_test_power']
    with open(T + 'excision_reads_per_record.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for x in rows:
            w.write('\t'.join(str(x[c]) for c in cols) + '\n')
    byel = defaultdict(list)
    for x in rows:
        byel[x['element_id']].append(x)
    ecols = ['element_id', 'element_len', 'n_records', 'samples', 'min_af', 'occupied_reads', 'empty_reads', 'circ_raw_reads', 'circ_total_reads',
             'circ_tandem_consistent_reads', 'circ_without_flank_reads', 'tandem_test_power', 'result']
    out = []
    for el, lst in sorted(byel.items()):
        occ = set().union(*[x['_occ'] for x in lst])
        emp = set().union(*[x['_empty'] for x in lst])
        cir = set().union(*[x['_circ'] for x in lst])
        raw_n = len(set().union(*[x['_raw'] for x in lst]))
        tan = set().union(*[x['_tand'] for x in lst])
        free = cir - tan
        power = int(int(lst[0]['element_len']) <= 10000)
        if free:
            res = 'circular_junction_reads_without_host_flank'
        elif tan:
            res = 'circular_junction_reads_all_tandem_consistent'
        elif emp and occ:
            res = 'both_alleles_no_circular_reads'
        elif emp:
            res = 'empty_site_reads_only'
        elif occ:
            res = 'occupied_only'
        else:
            res = 'no_spanning_reads'
        out.append([el, lst[0]['element_len'], len(lst), ','.join(sorted(set(x['sample'] for x in lst))),
                    min(float(x['af']) for x in lst if x['af']) if any(x['af'] for x in lst) else '', len(occ), len(emp), raw_n, len(cir),
                    len(tan), len(free), power, res])
    with open(T + 'excision_reads.tsv', 'w') as w:
        w.write('\t'.join(ecols) + '\n')
        for o in out:
            w.write('\t'.join(str(x) for x in o) + '\n')
    from collections import Counter
    print(Counter(o[-1] for o in out))
    print('records', len(rows), 'elements', len(out), 'reads: occupied', sum(o[5] for o in out), 'empty', sum(o[6] for o in out),
          'circ_raw', sum(o[7] for o in out), 'circ_verified', sum(o[8] for o in out), 'tandem', sum(o[9] for o in out), 'free', sum(o[10] for o in out))


main()
