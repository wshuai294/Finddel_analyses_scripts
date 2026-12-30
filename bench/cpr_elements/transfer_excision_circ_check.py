#!/usr/bin/env python
"""Step 2b Q3, part 1b: is a read that crosses the circular (E|E) junction explained by the host genome?

Usage: python transfer_excision_circ_check.py <CAT dir>      (login node: a few thousand reads per sample, minutes)
Why: the first pass (transfer_excision_count.py) found junction-crossing reads for elements whose two ends (or interior) carry a
repeat that the genome also has elsewhere (MAPQ 0, 2,591 alignments over the junction of CPRE0017 at any identity): a read from
that repeat aligns to the E|E junction construct over 300 bp on each side without being circular. A circular-junction read must
be better explained by the junction construct than by the host genomes of that sample.
Method per sample: candidate reads = every read with an alignment to a TAND or CIRC construct covering junction +- ANCHOR at any
identity (sequence from the stored primary record); remap them (minimap2 -ax map-hifi, -N 50, --secondary=yes) to (the TAND and
CIRC constructs of the sample) + (all batch CPR genomes of the sample, the decoys). A read is a VERIFIED junction read of a record
when its best alignment among the record's TAND / CIRC constructs spans the junction (+- ANCHOR, identity >= 0.98) and its alignment
score AS exceeds the best genome-decoy AS by >= MARGIN. Output transfer/excision/circ_verified.tsv (rec, read, AS_construct,
AS_genome, reaches_flank) and circ_check_summary.tsv.
"""
import csv
import glob
import os
import subprocess
import sys
from collections import defaultdict

import pysam

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
X = T + 'excision/'
FLANK, ANCHOR, MIN_ID, REACH, MARGIN = 1000, 300, 0.98, 100, 50
F = '/groups/banfield/projects/multienv/findel/'


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def ident(a):
    cols = sum(n for op, n in (a.cigartuples or []) if op in (0, 1, 2, 7, 8))
    nm = a.get_tag('NM') if a.has_tag('NM') else 0
    return (cols - nm) / cols if cols else 0.0


def main():
    recs = read_tsv(X + 'records.tsv')
    elen = {r['rec']: int(r['element_len']) for r in recs}
    man = read_tsv(F + 'batch/CPR/manifest.tsv')
    out_rows, summ = [], []
    for bam in sorted(glob.glob(X + '*.reads.bam')):
        smp = os.path.basename(bam).replace('.reads.bam', '')
        cand = {}
        names = set()
        with pysam.AlignmentFile(bam, 'rb', check_sq=False) as af:
            for a in af:
                if a.is_unmapped:
                    continue
                rec, kind = a.reference_name.rsplit('|', 1)
                if kind == 'TAND':
                    J = FLANK + elen[rec]
                elif kind == 'CIRC':
                    J = FLANK
                else:
                    continue
                if a.reference_start <= J - ANCHOR and a.reference_end >= J + ANCHOR:
                    names.add(a.query_name)
        if not names:
            summ.append((smp, 0, 0))
            continue
        with pysam.AlignmentFile(bam, 'rb', check_sq=False) as af2:
            for a in af2:
                if a.query_name in names and not a.is_secondary and not a.is_supplementary and a.query_sequence:
                    cand[a.query_name] = (a.query_sequence, a.query_qualities)
        fq = X + '%s.circ_cand.fq' % smp
        with open(fq, 'w') as w:
            for n, (s, q) in cand.items():
                w.write('@%s\n%s\n+\n%s\n' % (n, s, ''.join(chr(33 + x) for x in q) if q else 'I' * len(s)))
        # reference: TAND + CIRC constructs of the sample, plus the sample's genomes as decoys (prefix GENOME|)
        ref = X + '%s.circ_ref.fa' % smp
        with open(ref, 'w') as w:
            keep = False
            for l in open(X + '%s.constructs.fa' % smp):
                if l[0] == '>':
                    keep = l.rstrip().endswith('|TAND') or l.rstrip().endswith('|CIRC')
                if keep:
                    w.write(l)
            for m in man:
                if m['sample'] == smp:
                    g = F + 'batch/CPR/genomes/%s/%s.fa' % (m['genome_id'], m['genome_id'])
                    for l in open(g):
                        w.write('>GENOME|%s\n' % m['genome_id'] if l[0] == '>' else l)
        p = subprocess.run('minimap2 -ax map-hifi -t 8 -N 50 --secondary=yes -p 0.5 %s %s | samtools view -F 4 -b -o %s' % (ref, fq, X + smp + '.circ_cand.bam'),
                           shell=True, capture_output=True, text=True)
        best_g = defaultdict(int)
        best_c = {}
        with pysam.AlignmentFile(X + smp + '.circ_cand.bam', 'rb', check_sq=False) as af:
            for a in af:
                ref_n = a.reference_name
                asv = a.get_tag('AS') if a.has_tag('AS') else 0
                if ref_n.startswith('GENOME|'):
                    best_g[a.query_name] = max(best_g[a.query_name], asv)
                    continue
                rec, kind = ref_n.rsplit('|', 1)
                J = FLANK + elen[rec] if kind == 'TAND' else FLANK
                if not (a.reference_start <= J - ANCHOR and a.reference_end >= J + ANCHOR) or ident(a) < MIN_ID:
                    continue
                tl = af.get_reference_length(ref_n)
                reach = int(kind == 'TAND' and (a.reference_start <= FLANK - REACH or a.reference_end >= tl - FLANK + REACH))
                k = (rec, a.query_name)
                if k not in best_c or asv > best_c[k][0]:
                    best_c[k] = (asv, reach)
                elif asv == best_c[k][0]:
                    best_c[k] = (asv, max(reach, best_c[k][1]))
        n_ok = 0
        for (rec, rn), (asv, reach) in best_c.items():
            g = best_g.get(rn, 0)
            if asv - g >= MARGIN:
                out_rows.append((rec, rn, asv, g, reach))
                n_ok += 1
        summ.append((smp, len(cand), n_ok))
        os.remove(fq)
    with open(X + 'circ_verified.tsv', 'w') as w:
        w.write('rec\tread\tAS_construct\tAS_best_genome\treaches_flank\n')
        for r in out_rows:
            w.write('\t'.join(str(x) for x in r) + '\n')
    with open(X + 'circ_check_summary.tsv', 'w') as w:
        w.write('sample\tcandidate_reads\tverified_rec_read_pairs\n')
        for s in summ:
            w.write('\t'.join(str(x) for x in s) + '\n')
    print(summ)


main()
