#!/usr/bin/env python
"""Step 2b Q2a: elements present in > 1 host genome, element identity vs host ANI -> CAT/transfer/sharing_pairs.tsv.

Usage: python transfer_sharing.py <CAT dir>
Inputs: CAT/catalogue.tsv, CAT/work/pairs.tsv (every record pair edge: identity = matches / block of a one-to-one set of
minimap2 asm20 alignments, coverage of both >= 0.80), CAT/transfer/ani/skani_all.tsv (skani 0.4.0 dist, -m 200 -s 50
--min-af 10, 64 batch CPR genomes + 6 curated Saccharibacteria genomes; pairs below skani's reporting floor are absent).
Element identity of a genome pair = the highest edge identity between any record of A and any record of B (edges exist only
when identity >= 0.95 and coverage >= 0.80, which is how elements were defined: an element shared at < 0.95 is not shared here).
Host ANI = mean of the two skani directions (ANI over aligned fractions; reported with the aligned fraction).
Class (decided from the two numbers, not from taxonomy):
  clonal_same_population : host ANI >= 99.5
  same_species           : 95 <= ANI < 99.5
  diverged_host_excess   : ANI < 95 (or below the skani floor) and element identity >= 97 : the signature of transfer
  diverged_host_element_ge95 : ANI < 95 / below floor and 95 <= identity < 97 (weak)
"""
import csv
import os
import subprocess
import sys
from collections import defaultdict

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def gid_of(path):
    return os.path.basename(path).replace('.fa', '')


RANKS = ['d', 'p', 'c', 'o', 'f', 'g']


def shared_rank(a, b):
    """deepest GTDB rank shared by two classification strings (blank when a rank is empty)."""
    ta = dict(x.split('__', 1) for x in a.split(';') if '__' in x)
    tb = dict(x.split('__', 1) for x in b.split(';') if '__' in x)
    last = 'none'
    for r in RANKS:
        if ta.get(r) and ta.get(r) == tb.get(r):
            last = r
        else:
            break
    return last


GENOME_FA = '/groups/banfield/projects/multienv/findel/batch/CPR/genomes/%s/%s.fa'
CUR_FA = '/groups/banfield/projects/multienv/findel/curated_cpr/Sacchari_single/%s/%s.fa'
_mm_cache = {}
DEL_IV = {}



def mm_identity(a, b):
    """fallback for pairs below skani's floor: minimap2 -x asm20 -c, identity = matches / block over blocks >= 500 bp,
    and the aligned fraction of the smaller genome (union of query intervals)."""
    k = frozenset((a, b))
    if k in _mm_cache:
        return _mm_cache[k]
    fa = lambda g: (CUR_FA % (g, g)) if g.startswith('Sacchari') else (GENOME_FA % (g, g))
    p = subprocess.run(['minimap2', '-x', 'asm20', '-c', '-t', '4', fa(a), fa(b)], capture_output=True, text=True)
    m = bl = 0
    iv = []
    ql = 0
    for l in p.stdout.splitlines():
        f = l.split('\t')
        # blocks lying on a catalogue DEL element (present in that genome's FASTA) are not host divergence: drop them
        if any(int(f[2]) < e_ and int(f[3]) > s_ for s_, e_ in DEL_IV.get(b, [])) or \
           any(int(f[7]) < e_ and int(f[8]) > s_ for s_, e_ in DEL_IV.get(a, [])):
            continue
        if int(f[10]) >= 500:
            m += int(f[9])
            bl += int(f[10])
            iv.append((int(f[2]), int(f[3])))
        ql = int(f[1])
    iv.sort()
    tot, ce = 0, -1
    cs = 0
    for s_, e_ in iv:
        if s_ > ce:
            tot += ce - cs if ce > cs else 0
            cs, ce = s_, e_
        else:
            ce = max(ce, e_)
    tot += ce - cs if ce > cs else 0
    res = (100.0 * m / bl if bl else None, 100.0 * tot / ql if ql else 0.0, bl)
    _mm_cache[k] = res
    return res


def main():
    cat = read_tsv(CAT + 'catalogue.tsv')
    els = {x['element_id']: x for x in read_tsv(CAT + 'elements.tsv')}
    rec_genome = {}
    for r in cat:
        if r['type'] in ('DEL', 'REP'):
            DEL_IV.setdefault(r['genome_id'], []).append((int(r['pos']), int(r['end'])))
    gmeta = {}
    by_el = defaultdict(lambda: defaultdict(list))
    for r in cat:
        key = '|'.join([r['source'], r['genome_id'], r['sample'], r['id']])
        rec_genome[key] = r['genome_id']
        gmeta[r['genome_id']] = (r['sample'], r['environment'], r['classification'] or ('curated Saccharibacteria ' + r['host_group']), r['tax_genus'], r['tax_family'])
        by_el[r['element_id']][r['genome_id']].append(key)
    ani = {}
    for r in read_tsv(T + 'ani/skani_all.tsv'):
        a, b = gid_of(r['Ref_file']), gid_of(r['Query_file'])
        if a == b:
            continue
        ani.setdefault(frozenset((a, b)), []).append((float(r['ANI']), float(r['Align_fraction_ref']), float(r['Align_fraction_query'])))
    edges = {}
    for r in read_tsv(CAT + 'work/pairs.tsv'):
        ka, kb = r['a'].split('|removed')[0].split('|inserted')[0], r['b'].split('|removed')[0].split('|inserted')[0]
        ga, gb = rec_genome.get(ka), rec_genome.get(kb)
        if ga is None or gb is None or ga == gb:
            continue
        k = (frozenset((ga, gb)))
        idn, cov = float(r['identity']), min(float(r['cov_a']), float(r['cov_b']))
        edges.setdefault(k, []).append((idn, cov, ka, kb))
    cols = ['element_id', 'element_len', 'genome_A', 'genome_B', 'sample_A', 'sample_B', 'env_A', 'env_B', 'host_gtdb_A',
            'host_gtdb_B', 'deepest_shared_gtdb_rank', 'n_records_A', 'n_records_B', 'element_identity_pct', 'element_cov_min',
            'host_ANI_pct', 'host_align_fraction_min_pct', 'ani_status', 'fallback_asm20_identity_pct', 'fallback_asm20_aligned_fraction_pct', 'excess_identity_pp', 'relation', 'class']
    out = []
    for el, g in sorted(by_el.items()):
        gl = sorted(g)
        if len(gl) < 2:
            continue
        for i in range(len(gl)):
            for j in range(i + 1, len(gl)):
                a, b = gl[i], gl[j]
                # edges restricted to records of this element
                ed = [x for x in edges.get(frozenset((a, b)), []) if x[2] in g[a] + g[b] and x[3] in g[a] + g[b]]
                ident = max((x[0] for x in ed), default=None)
                cov = max((x[1] for x in ed if x[0] == ident), default=None)
                an = ani.get(frozenset((a, b)))
                if an:
                    v = sum(x[0] for x in an) / len(an)
                    af = min(min(x[1], x[2]) for x in an)
                    status = 'skani'
                else:
                    v, af, status = None, None, 'below_skani_floor(<~80)'
                sa, sb = gmeta[a], gmeta[b]
                fb_id = fb_af = ''
                if status != 'skani' and ident is not None:
                    r_ = mm_identity(a, b)
                    fb_id = '' if r_[0] is None else '%.1f' % r_[0]
                    fb_af = '%.1f' % r_[1]
                rk = shared_rank(sa[2], sb[2]) if not sa[2].startswith('curated') or not sb[2].startswith('curated') else ('species' if v and v >= 95 else 'family')
                if sa[2].startswith('curated') and sb[2].startswith('curated') and v and v >= 95:
                    rel = 'curated_same_species'
                elif v is not None and v >= 95:
                    rel = 'same_organism_other_sample' if sa[0] != sb[0] else 'same_organism_same_sample'
                else:
                    rel = 'different_organism_' + ('same_sample' if sa[0] == sb[0] else 'other_sample')
                if ident is None:
                    cls = 'no_direct_edge'
                elif v is not None and v >= 99.5:
                    cls = 'clonal_same_population'
                elif v is not None and v >= 95:
                    cls = 'same_species'
                elif ident * 100 >= 97:
                    cls = 'diverged_host_excess'
                else:
                    cls = 'diverged_host_element_ge95'
                exc = '' if (ident is None or v is None) else '%.2f' % (ident * 100 - v)
                out.append([el, els[el]['length'], a, b, sa[0], sb[0], sa[1], sb[1], sa[2], sb[2], rk, len(g[a]), len(g[b]),
                            '' if ident is None else '%.2f' % (ident * 100), '' if cov is None else '%.3f' % cov,
                            '' if v is None else '%.2f' % v, '' if af is None else '%.1f' % af, status, fb_id, fb_af, exc, rel, cls])
    with open(T + 'sharing_pairs.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for o in out:
            w.write('\t'.join(str(x) for x in o) + '\n')
    from collections import Counter
    print(len(out), Counter(o[-1] for o in out))
    print('elements', len(set(o[0] for o in out)))


main()
