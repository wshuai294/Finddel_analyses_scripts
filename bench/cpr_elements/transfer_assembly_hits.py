#!/usr/bin/env python
"""Step 2b: turn the minimap2 PAFs (elements >= 5 kb vs metagenome assemblies) into transfer/assembly_hits.tsv.

Usage: python transfer_assembly_hits.py <CAT dir>
Inputs : CAT/transfer/hits_raw/<assembly>.paf, CAT/transfer/assemblies.tsv (name, fasta, gtdb), CAT/elements.tsv,
         CAT/catalogue.tsv, the batch manifest (CPR classification of the carrier genomes).
Output : CAT/transfer/assembly_hits.tsv (one row per element x assembly x contig x locus passing the filter),
         CAT/transfer/assembly_hits_summary.tsv (one row per element).
A locus = alignments of one element on one contig and strand whose target start lies within 10 kb of the previous
alignment's target end. Element coverage = union of the query intervals of the locus; identity = sum(matches) /
sum(alignment block length). Keep: identity >= 0.90 and coverage >= 0.50; full length = coverage >= 0.80.
"""
import csv
import os
import sys
from collections import defaultdict

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
MIN_ID, MIN_COV, FULL_COV = 0.90, 0.50, 0.80


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def read_fai_lengths(fa):
    fai = fa + '.fai'
    if os.path.exists(fai):
        return {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
    return None


def gtdb(path):
    d = {}
    if path == 'NA' or not os.path.exists(path):
        return d
    for r in read_tsv(path):
        d[r['user_genome']] = r['classification']
    return d


def union_len(iv):
    iv = sorted(iv)
    tot, cur_s, cur_e = 0, None, None
    for s, e in iv:
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                tot += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s
    return tot


def main():
    els = {r['element_id']: r for r in read_tsv(CAT + 'elements.tsv')}
    cat = read_tsv(CAT + 'catalogue.tsv')
    own_contigs = defaultdict(set)
    own_genomes = defaultdict(set)
    own_samples = defaultdict(set)
    for r in cat:
        own_contigs[r['element_id']].add(r['contig'])
        own_genomes[r['element_id']].add(r['genome_id'])
        own_samples[r['element_id']].add(r['sample'])
    manifest = read_tsv('/groups/banfield/projects/multienv/findel/batch/CPR/manifest.tsv')
    mclass = {m['contig']: m['classification'] for m in manifest}
    asm = [l.rstrip('\n').split('\t') for l in open(T + 'assemblies.tsv')]
    rows = []
    for name, fa, gt in asm:
        paf = T + 'hits_raw/%s.paf' % name
        if not os.path.exists(paf):
            print('missing', paf, file=sys.stderr)
            continue
        cls = gtdb(gt)
        lens = read_fai_lengths(fa)
        if lens is None:
            lens = {}
        al = defaultdict(list)
        for l in open(paf):
            f = l.rstrip('\n').split('\t')
            q, ql, qs, qe, st, t, tl, ts, te, m, b = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), int(f[7]), int(f[8]), int(f[9]), int(f[10])
            al[(q, t, st)].append((ts, te, qs, qe, m, b, ql, tl))
        for (q, t, st), lst in al.items():
            lst.sort()
            groups, cur = [], [lst[0]]
            for a in lst[1:]:
                if a[0] - max(x[1] for x in cur) <= 10000:
                    cur.append(a)
                else:
                    groups.append(cur)
                    cur = [a]
            groups.append(cur)
            for g in groups:
                ql = g[0][6]
                cov = union_len([(a[2], a[3]) for a in g]) / ql
                idt = sum(a[4] for a in g) / max(1, sum(a[5] for a in g))
                if idt < MIN_ID or cov < MIN_COV:
                    continue
                tl = g[0][7]
                ts, te = min(a[0] for a in g), max(a[1] for a in g)
                rows.append((q, name, t, tl, st, ts + 1, te, cov, idt, len(g), ql))
    out = []
    for q, name, t, tl, st, ts, te, cov, idt, n, ql in rows:
        e = els[q]
        # contig names: soil assemblies are the redundant-free contig files whose names carry the sample's prefix
        gclass = None
        if name.startswith('soil_'):
            gclass = mclass.get(t)
        else:
            pass
        out.append((q, name, t, tl, st, ts, te, cov, idt, n, ql, gclass))
    # classification needs the per-assembly GTDB: reload per assembly
    gcache = {name: gtdb(gt) for name, fa, gt in asm}
    final = []
    for q, name, t, tl, st, ts, te, cov, idt, n, ql, gclass in out:
        e = els[q]
        cl = gcache[name].get(t) or gclass or mclass.get(t) or ''
        own = t in own_contigs[q]
        cpr = 'p__Patescibacteri' in cl
        circ = t.endswith('_C')
        host_gen = set(x for x in e['host_genera'].split(';') if x)
        host_fam = set(x for x in e['host_families'].split(';') if x)
        tax = dict(p.split('__', 1) for p in cl.split(';') if '__' in p) if cl else {}
        if own:
            cls = 'own_genome'
        elif circ and 0.7 * ql <= tl <= 1.6 * ql:
            cls = 'small_circular_contig_near_element_length'
        elif cpr:
            if tax.get('g') and tax['g'] in host_gen:
                cls = 'CPR_same_genus'
            elif tax.get('f') and tax['f'] in host_fam:
                cls = 'CPR_same_family_other_genus'
            else:
                cls = 'CPR_other_lineage'
        elif cl and not cl.startswith('Unclassified'):
            cls = 'non_CPR_bacterium_or_archaeon'
        else:
            cls = 'unclassified'
        final.append(dict(element_id=q, element_len=ql, assembly=name, contig=t, contig_len=tl, strand=st,
                          contig_start=ts, contig_end=te, element_cov='%.3f' % cov, identity='%.4f' % idt,
                          n_alignments=n, full_length=int(cov >= FULL_COV), contig_class=cls,
                          contig_circular_name=int(circ), contig_gtdb=cl))
    cols = ['element_id', 'element_len', 'assembly', 'contig', 'contig_len', 'strand', 'contig_start', 'contig_end',
            'element_cov', 'identity', 'n_alignments', 'full_length', 'contig_class', 'contig_circular_name', 'contig_gtdb']
    final.sort(key=lambda r: (r['element_id'], r['assembly'], r['contig'], int(r['contig_start'])))
    with open(T + 'assembly_hits.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for r in final:
            w.write('\t'.join(str(r[c]) for c in cols) + '\n')
    # summary per element
    by = defaultdict(list)
    for r in final:
        by[r['element_id']].append(r)
    scols = ['element_id', 'element_len', 'n_records', 'n_genomes', 'n_hit_loci', 'n_hit_loci_full', 'n_assemblies_hit',
             'n_contigs_hit', 'n_own_genome', 'n_CPR_same_genus', 'n_CPR_same_family_other_genus', 'n_CPR_other_lineage',
             'n_non_CPR', 'n_small_circular', 'n_unclassified', 'n_foreign_contigs_full']
    with open(T + 'assembly_hits_summary.tsv', 'w') as w:
        w.write('\t'.join(scols) + '\n')
        for q, e in sorted(els.items()):
            if int(e['length']) < 5000:
                continue
            h = by.get(q, [])
            def c(k):
                return len([x for x in h if x['contig_class'] == k])
            foreign_full = set((x['assembly'], x['contig']) for x in h if x['full_length'] and x['contig_class'] != 'own_genome')
            vals = [q, e['length'], e['n_records'], e['n_genomes'], len(h), len([x for x in h if x['full_length']]),
                    len(set(x['assembly'] for x in h)), len(set((x['assembly'], x['contig']) for x in h)), c('own_genome'),
                    c('CPR_same_genus'), c('CPR_same_family_other_genus'), c('CPR_other_lineage'),
                    c('non_CPR_bacterium_or_archaeon'), c('small_circular_contig_near_element_length'), c('unclassified'),
                    len(foreign_full)]
            w.write('\t'.join(str(v) for v in vals) + '\n')
    print('hit loci', len(final))


main()
