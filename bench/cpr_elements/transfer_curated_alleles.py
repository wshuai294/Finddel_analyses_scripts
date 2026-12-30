#!/usr/bin/env python
"""Step 2b Q3 (curated part): per-site occupied / empty read counts from the STORED allele_reads tables of the curated
Saccharibacteria round (CUR/allele_reads for Sacchari_3 sites, CUR/allele_reads_B for Sacchari_B sites; made by
bench/curated_cpr_allele_reads.py; no new mapping: the read pools are deleted). The tables count reads crossing a diagnostic
junction of each allele; they hold NO circular-junction (attP) construct, so circular reads are not available for curated
elements. Output CAT/transfer/excision_curated_alleles.tsv: one row per genome x site x sample-level aggregate.
Usage: python transfer_curated_alleles.py <CAT dir>
"""
import csv
import sys
from collections import defaultdict

CAT = sys.argv[1].rstrip('/') + '/'
CUR = '/groups/banfield/projects/multienv/findel/curated_cpr/summary/2026-11-06_50c1fe7/'
rows = []
for genome, d in (('Sacchari_3', 'allele_reads'), ('Sacchari_B', 'allele_reads_B')):
    r = list(csv.DictReader(open(CUR + d + '/allele_reads.tsv'), delimiter='\t'))
    by = defaultdict(lambda: defaultdict(lambda: [0, 0]))   # site -> sample -> [occupied reads, empty reads]
    alleles = defaultdict(lambda: defaultdict(int))
    for x in r:
        nm = x['name']
        empty = nm.startswith('empty site') or nm.endswith('absent')
        by[x['site']][x['sample']][1 if empty else 0] += int(x['reads'])
        alleles[x['site']][nm] += int(x['reads'])
    for site, sm in by.items():
        occ = sum(v[0] for v in sm.values())
        emp = sum(v[1] for v in sm.values())
        both = sum(1 for v in sm.values() if v[0] > 0 and v[1] > 0)
        n_occ = sum(1 for v in sm.values() if v[0] > 0)
        n_emp = sum(1 for v in sm.values() if v[1] > 0)
        rows.append([genome, site, len(sm), occ, emp, n_occ, n_emp, both, ';'.join('%s=%d' % kv for kv in sorted(alleles[site].items()))])
cols = ['genome', 'site', 'n_samples_with_junction_reads', 'reads_element_present_alleles', 'reads_empty_or_absent', 'samples_with_present',
        'samples_with_empty', 'samples_with_both_states', 'reads_by_allele']
with open(CAT + 'transfer/excision_curated_alleles.tsv', 'w') as w:
    w.write('\t'.join(cols) + '\n')
    for x in rows:
        w.write('\t'.join(str(v) for v in x) + '\n')
print(len(rows), 'sites')
for x in rows:
    print(x[:8])
