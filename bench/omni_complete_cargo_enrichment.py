#!/usr/bin/env python
"""Complete Omnitrophota genomes: are giant genes (>= 2,000 aa) enriched as cargo of large Finddel elements?

Usage (env finddel: numpy, pyrodigal, mappy; hmmsearch / hmmfetch / blastp on PATH or via the options):
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omni_complete_cargo_enrichment.py \
        --out /groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-12-07_complete/cargo [--threads 8]

Inputs (read-only): the gene tables and the 265-record table of bench/omnitrophota_giant_indels.py (--workdir), the
release table / sequences / genome table (--release), the mobility sides table (--mob, for the LSR class and the element
cluster ids only). Coordinates are 1-based closed; an insertion sits after its start base.

Elements = records that remove or insert >= --min-bp (5,000) bp. Segments of an element: the removed reference interval
(DEL, REP) and the inserted sequence (INS, REP). Records of one site (sites.tsv) are one element (the record with the
highest support is kept), and elements whose sequences are the same (mappy, >= 90 % of both covered at >= 95 % identity)
inside one strain are one element; susan_543_C and susan2_1189_C are ONE strain in two samples. The origin-spanning
gene of susan2_1189_C (last gene + first gene, both partial, same strand) is joined into one gene.

Tests (every count is written beside its P value):
 a. whole-gene cargo: elements holding a WHOLE gene >= --min-aa. Null per element: a segment of the same length placed
    uniformly on the same circular genome, p_i = share of start positions at which it wholly contains >= 1 giant gene
    (exact scan of every start); an inserted segment uses the same length-matched placement. Exact Poisson-binomial
    P(X >= observed).
 b. bp share of the elements lying in giant genes (any overlap, and whole genes only) against the genome share, with
    an interval from --nperm joint random placements (seed --seed).
 c. reverse reading: giant genes wholly inside an element's removed interval, and giant genes with a recombinase /
    transposase gene (Pfam GA, fixed model lists below) within --near bp, against gene-length intervals placed at
    random on the genome (exact scan, Poisson-binomial). The class large_serine_recombinase (Recombinase domain,
    >= 400 aa) is a sensitivity row added after the first run.
 d. composition: GC and tetranucleotide distance (Euclidean, both strands collapsed, frequencies) of every giant gene
    and of the cargo elements against 10 kb windows (step 5 kb) of the genome.
 e. homologs of the cargo giant genes among all proteins of the seven genomes (blastp, e 1e-10) and their context.
Outputs (into --out): elements.tsv, cargo_tests.tsv, giant_gene_context.tsv, composition.tsv, cargo_homologs.tsv,
mobility_genes.tsv, README.txt, commands.txt.
"""
import argparse
import collections
import csv
import itertools
import os
import subprocess
import sys

import numpy as np
import mappy
import pyrodigal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omnitrophota_giant_indels as M  # helpers: read_fasta, tsv, write_tsv, call_genes, pbin_pvalue

csv.field_size_limit(10 ** 9)
W20 = '/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20'
REL = '/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-24'
MOB = '/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-16_sides/records.tsv'
PFAM = '/shared/db/pfam/36/Pfam-A.hmm'
STRAIN = {'susan_543_C': 'JAJYOP01_strain', 'susan2_1189_C': 'JAJYOP01_strain'}  # one strain in two samples
# catalytic domains only (HTH / SAM-like N-terminal domains alone do not make a gene a recombinase / transposase)
REC_SER = ['Resolvase', 'Recombinase', 'Zn_ribbon_recom']
REC_TYR = ['Phage_integrase', 'Phage_integr_3']
TNP = ['DDE_Tnp_1', 'DDE_Tnp_1_2', 'DDE_Tnp_1_3', 'DDE_Tnp_1_4', 'DDE_Tnp_1_5', 'DDE_Tnp_1_6', 'DDE_Tnp_1_7',
       'DDE_Tnp_2', 'DDE_Tnp_4', 'DDE_Tnp_IS1', 'DDE_Tnp_IS1595', 'DDE_Tnp_IS240', 'DDE_Tnp_IS66', 'DDE_Tnp_ISAZ013',
       'DDE_Tnp_ISL3', 'DDE_Tnp_Tn3', 'DEDD_Tnp_IS110', 'Transposase_1', 'Transposase_20', 'Transposase_21',
       'Transposase_22', 'Transposase_23', 'Transposase_24', 'Transposase_28', 'Transposase_29', 'Transposase_31',
       'Transposase_32', 'Transposase_mut', 'rve', 'rve_2', 'rve_3', 'Y1_Tnp', 'Y2_Tnp', 'OrfB_IS605',
       'Mu-transpos_C', 'Zn_Tnp_IS91']
COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def rc(s):
    return s[::-1].translate(COMP)


def run(cmd, log):
    log.write(' '.join(cmd) + '\n')
    log.flush()
    subprocess.run(cmd, check=True)


def load_genes(path, n):
    """gene table rows; the origin-spanning gene (last + first gene, both partial, same strand) joined into one
    row whose end is > n (start..n then 1..end-n)."""
    g = [dict(gid=r['gid'], start=int(r['start']), end=int(r['end']), strand=int(r['strand']), aa=int(r['aa']),
              partial=int(r['partial'])) for r in M.tsv(path)]
    joined = None
    if (len(g) > 1 and g[0]['partial'] and g[-1]['partial'] and g[0]['strand'] == g[-1]['strand']
            and g[0]['start'] == 1 and g[-1]['end'] == n):
        first, last = g[0], g[-1]
        joined = dict(gid='%s+%s' % (last['gid'], first['gid']), start=last['start'], end=n + first['end'],
                      strand=first['strand'], aa=first['aa'] + last['aa'], partial=0, parts=(last['gid'], first['gid']))
        g = g[1:-1] + [joined]
    return g, joined


def contain_starts(n, genes, L):
    """boolean array over start positions 1..n (index s-1): a circular interval of length L starting at s wholly
    contains at least one of the genes (start, end; end may exceed n)."""
    ok = np.zeros(n, dtype=bool)
    for gs, ge in genes:
        glen = ge - gs + 1
        if L < glen:
            continue
        idx = (np.arange(ge - L + 1, gs + 1) - 1) % n  # starts ge-L+1 .. gs
        ok[idx] = True
    return ok


def cover_array(n, intervals):
    """0/1 per base (index pos-1) for circular intervals (start, end; end may exceed n)."""
    c = np.zeros(n, dtype=np.int8)
    for s, e in intervals:
        idx = (np.arange(s, e + 1) - 1) % n
        c[idx] = 1
    return c


def circ_sum(prefix2, n, s, L):
    """sum of a per-base array over the circular interval of length L starting at s (1-based; arrays of s allowed);
    prefix2 = cumulative sum of the array written twice, with a leading 0."""
    s0 = (np.asarray(s) - 1) % n
    return prefix2[s0 + L] - prefix2[s0]


def same_element(a, b):
    """True when two sequences are the same element: >= 90 % of both aligned at >= 95 % identity (either strand)."""
    if min(len(a), len(b)) < 0.8 * max(len(a), len(b)):
        return False
    al = mappy.Aligner(seq=a, preset='asm20')
    qa = ta = nm = bl = 0
    for h in al.map(b):
        qa += h.q_en - h.q_st
        ta += h.r_en - h.r_st
        nm += h.NM
        bl += h.blen
    if bl == 0:
        return False
    return qa >= 0.9 * len(b) and ta >= 0.9 * len(a) and 1 - nm / bl >= 0.95


def kmer_index():
    idx, names = {}, []
    for t in itertools.product('ACGT', repeat=4):
        k = ''.join(t)
        c = min(k, rc(k))
        if c not in names:
            names.append(c)
        idx[k] = names.index(c)
    return idx, len(names)


KIDX, NK = kmer_index()


def tetra(seq):
    v = np.zeros(NK)
    for i in range(len(seq) - 3):
        j = KIDX.get(seq[i:i + 4])
        if j is not None:
            v[j] += 1
    t = v.sum()
    return v / t if t else v


def gc(seq):
    a = sum(seq.count(x) for x in 'ACGT')
    return (seq.count('G') + seq.count('C')) / a if a else float('nan')


def circ_slice(seq, s, e):
    """1-based closed slice of a circular sequence; e may exceed len(seq)."""
    n = len(seq)
    return (seq + seq)[s - 1:e] if e <= 2 * n else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', required=True)
    ap.add_argument('--workdir', default=W20)
    ap.add_argument('--release', default=REL)
    ap.add_argument('--mob', default=MOB)
    ap.add_argument('--min-bp', type=int, default=5000)
    ap.add_argument('--min-aa', type=int, default=2000)
    ap.add_argument('--near', type=int, default=10000)
    ap.add_argument('--nperm', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--hmmsearch', default='/shared/software/bin/hmmsearch')
    ap.add_argument('--hmmfetch', default='/shared/software/bin/hmmfetch')
    ap.add_argument('--blastp', default='/shared/software/bin/blastp')
    a = ap.parse_args()
    O = a.out
    os.makedirs(O + '/work', exist_ok=True)
    log = open(O + '/commands.txt', 'w')
    log.write(' '.join(sys.argv) + '\n')
    rng = np.random.default_rng(a.seed)

    # ------------------------------------------------------------------ genomes, genes, giant genes
    grow = {r['genome_id']: r for r in M.tsv(a.release + '/genomes.tsv') if r['tax_phylum'].endswith('Omnitrophota')}
    gids = sorted(grow)
    assert len(gids) == 7, gids
    seq, N, genes, giant, joined = {}, {}, {}, {}, {}
    n_rows_ge = 0
    for g in gids:
        fa = M.read_fasta(grow[g]['genome_fasta'])
        seq[g] = (fa.get(grow[g]['contig']) or list(fa.values())[0]).upper()
        N[g] = len(seq[g])
        assert N[g] == int(grow[g]['genome_length'])
        n_rows_ge += sum(int(r['aa']) >= a.min_aa for r in M.tsv('%s/genes_%s.tsv' % (a.workdir, g)))
        genes[g], joined[g] = load_genes('%s/genes_%s.tsv' % (a.workdir, g), N[g])
        giant[g] = [x for x in genes[g] if x['aa'] >= a.min_aa]
    n_giant = sum(len(v) for v in giant.values())
    print('gene-table rows >= %d aa: %d; giant genes after joining the origin-spanning gene: %d'
          % (a.min_aa, n_rows_ge, n_giant), file=sys.stderr)
    cov_g = {g: cover_array(N[g], [(x['start'], x['end']) for x in giant[g]]) for g in gids}
    pre_g = {g: np.concatenate([[0], np.cumsum(np.concatenate([cov_g[g], cov_g[g]]), dtype=np.int64)]) for g in gids}
    frac_g = {g: float(cov_g[g].mean()) for g in gids}

    # ------------------------------------------------------------------ mobility genes of the whole genomes (Pfam GA)
    hmm = O + '/work/mobility.hmm'
    dom = O + '/work/mobility.domtblout'
    if not os.path.exists(dom):
        with open(O + '/work/mobility_models.txt', 'w') as f:
            f.write('\n'.join(REC_SER + REC_TYR + TNP) + '\n')
        log.write('%s -f %s %s > %s\n' % (a.hmmfetch, PFAM, O + '/work/mobility_models.txt', hmm))
        with open(hmm, 'w') as f:
            subprocess.run([a.hmmfetch, '-f', PFAM, O + '/work/mobility_models.txt'], check=True, stdout=f)
        run([a.hmmsearch, '--cut_ga', '--noali', '--cpu', str(a.threads), '-o', '/dev/null', '--domtblout', dom, hmm,
             a.workdir + '/proteins.faa'], log)
    hits = collections.defaultdict(set)
    for l in open(dom):
        if not l.startswith('#'):
            f = l.split()
            hits[f[0]].add(f[3])
    gene_by = {g: {x['gid']: x for x in genes[g]} for g in gids}
    for g in gids:  # the parts of a joined gene point at the joined row
        if joined[g]:
            for p in joined[g]['parts']:
                gene_by[g][p] = joined[g]
    mobg = {g: [] for g in gids}
    mrows = []
    for pid, doms in sorted(hits.items()):
        g, gid = pid.split('|')
        x = gene_by[g][gid]
        cl = 'serine_recombinase' if doms & set(REC_SER) else 'tyrosine_recombinase' if doms & set(REC_TYR) \
            else 'transposase'
        mid = ((x['start'] + x['end']) // 2 - 1) % N[g] + 1
        # large serine recombinase: the Recombinase domain (PF07508) in a protein of >= 400 aa (sensitivity class)
        lsr = int(cl == 'serine_recombinase' and 'Recombinase' in doms and x['aa'] >= 400)
        mobg[g].append(dict(gid=x['gid'], cls=cl, mid=mid, start=x['start'], end=x['end'], aa=x['aa'], lsr=lsr))
        mrows.append(dict(genome_id=g, gid=x['gid'], start=x['start'], end=x['end'], strand=x['strand'], aa=x['aa'],
                          mobility_class=cl, large_serine_recombinase=lsr, pfam=','.join(sorted(doms))))
    M.write_tsv(O + '/mobility_genes.tsv', mrows)

    def mid_prefix(g, classes, lsr_only=False):
        c = np.zeros(N[g], dtype=np.int64)
        for m in mobg[g]:
            if m['cls'] in classes and (m['lsr'] or not lsr_only):
                c[m['mid'] - 1] += 1
        return np.concatenate([[0], np.cumsum(np.concatenate([c, c, c]))])

    REC = ('serine_recombinase', 'tyrosine_recombinase')
    # large_serine_recombinase is a sensitivity class added after the first run (the serine class also holds small
    # resolvases / invertases and a 201 aa Zn_ribbon_recom fragment)
    KEYS = ('recombinase', 'serine_recombinase', 'large_serine_recombinase', 'transposase', 'any_mobility')
    pre_m = {g: dict(recombinase=mid_prefix(g, REC), serine_recombinase=mid_prefix(g, ('serine_recombinase',)),
                     large_serine_recombinase=mid_prefix(g, ('serine_recombinase',), lsr_only=True),
                     transposase=mid_prefix(g, ('transposase',)),
                     any_mobility=mid_prefix(g, REC + ('transposase',))) for g in gids}

    def near_count(g, key, s, L):
        """mobility genes (midpoints) in the two flanks of --near bp of the circular interval of length L at s."""
        n, p = N[g], pre_m[g][key]
        s0 = (np.asarray(s) - 1) % n + n  # 0-based start in the middle copy
        left = p[s0] - p[s0 - a.near]
        right = p[s0 + L + a.near] - p[s0 + L]
        return left + right

    # ------------------------------------------------------------------ elements
    rec = {r['record_uid']: r for r in M.tsv(a.workdir + '/records.tsv')}
    rel = {r['record_uid']: r for r in M.tsv(a.release + '/complete_indels_ge500bp.tsv')
           if r['tax_phylum'].endswith('Omnitrophota')}
    assert set(rec) == set(rel) and len(rec) == 265, (len(rec), len(rel))
    for u in rec:
        assert (rec[u]['start'], rec[u]['end'], rec[u]['type']) == (rel[u]['start'], rel[u]['end'], rel[u]['type']), u
    fna = M.read_fasta(a.release + '/complete_indels_ge500bp.fna')
    fna = {k: v.upper() for k, v in fna.items() if k.split('|')[0] in grow}
    mobcls, mobclu = collections.defaultdict(set), {}
    for r in M.tsv(a.mob):
        if r['record_uid'] in rec:
            mobcls[r['record_uid']].add(r['class_in_element'])
            if r.get('cluster'):
                mobclu[r['record_uid']] = r['cluster']
    site_of = {}
    for s in M.tsv(a.workdir + '/sites.tsv'):
        for rid in s['records'].replace(',', ';').split(';'):
            if rid.strip():
                site_of['%s|%s' % (s['genome_id'], rid.strip())] = s['site_id']
    assert all(u in site_of for u in rec), [u for u in rec if u not in site_of][:5]
    gf = {}

    def finder(g):
        if g not in gf:
            gf[g] = pyrodigal.GeneFinder(meta=False)
            gf[g].train(seq[g].encode())
        return gf[g]

    els = []
    for u, r in rec.items():
        rem, ins = int(r['removed_bp']), int(r['inserted_bp'])
        if max(rem, ins) < a.min_bp:
            continue
        g, typ, s, e = r['genome_id'], r['type'], int(r['start']), int(r['end'])
        n = N[g]
        x = dict(record_uid=u, genome_id=g, strain=STRAIN.get(g, g), type=typ, start=s, end=e, removed_bp=rem,
                 inserted_bp=ins, filter=r['filter'], support=int(r['support']), af=r['af'],
                 sv_class=rel[u]['sv_class'], mob_class=r['mob_class'], n_integrase=int(rel[u]['n_integrase'] or 0),
                 n_transposase=int(rel[u]['n_transposase'] or 0), n_cds=rel[u]['n_cds'],
                 classes_in_element=';'.join(sorted(c for c in mobcls.get(u, ()) if c)), site_id=site_of[u],
                 mob_cluster=mobclu.get(u, ''), key_genes=rel[u]['key_genes'][:200])
        segs, whole, any_bp, whole_bp = [], [], 0, 0
        if typ in ('DEL', 'REP'):
            assert rem == e - s + 1, u
            rs = seq[g][s - 1:e]
            assert fna[u if typ == 'DEL' else u + '|removed'] == rs if (u if typ == 'DEL' else u + '|removed') in fna \
                else True, u
            segs.append(('removed', rem, rs))
            any_bp += int(circ_sum(pre_g[g], n, s, rem))
            for q in giant[g]:
                for sh in (0, n):  # a gene written past the origin is also tested one turn back
                    if q['start'] - sh >= s and q['end'] - sh <= e:
                        whole.append('%s:%daa' % (q['gid'], q['aa']))
                        whole_bp += q['end'] - q['start'] + 1
        if typ in ('INS', 'REP'):
            iseq = fna[u if typ == 'INS' else u + '|inserted']
            assert len(iseq) == ins, (u, len(iseq), ins)
            segs.append(('inserted', ins, iseq))
            d = seq[g] + seq[g] + seq[g]
            if typ == 'INS':
                left, right = d[n + s - M.FLANK:n + s], d[n + s:n + s + M.FLANK]
            else:
                left, right = d[n + s - 1 - M.FLANK:n + s - 1], d[n + e:n + e + M.FLANK]
            F = len(left)
            for q in M.call_genes(finder(g), left + iseq + right):
                if q['aa'] >= a.min_aa:
                    ov = min(q['end'], F + ins) - max(q['start'], F + 1) + 1
                    if ov > 0:
                        any_bp += ov
                    if q['start'] >= F + 1 and q['end'] <= F + ins:
                        whole.append('alt_%s:%daa' % (q['gid'], q['aa']))
                        whole_bp += q['end'] - q['start'] + 1
        x.update(segments=segs, seg_bp=sum(k[1] for k in segs), whole_giant=';'.join(whole), n_whole_giant=len(whole),
                 giant_bp_any=any_bp, giant_bp_whole=whole_bp)
        # exact null of the whole-gene test: 1 - prod over segments (1 - share of containing starts)
        gi = [(q['start'], q['end']) for q in giant[g]]
        q0 = 1.0
        for _, L, _s in segs:
            q0 *= 1 - float(contain_starts(n, gi, L).mean())
        x['p_whole_null'] = 1 - q0
        x['min_giant_gene_bp'] = min(q['end'] - q['start'] + 1 for q in giant[g])
        x['can_hold_giant'] = int(any(L >= x['min_giant_gene_bp'] for _, L, _s in segs))
        x['elem_seq'] = max(segs, key=lambda k: k[1])[2]
        els.append(x)
    # one element per site (highest support), then one per sequence inside a strain
    els.sort(key=lambda x: (-x['support'], x['record_uid']))
    best_site = {}
    for x in els:
        best_site.setdefault((x['genome_id'], x['site_id']), x['record_uid'])
    for x in els:
        x['site_rep'] = best_site[(x['genome_id'], x['site_id'])]
        x['is_site_rep'] = int(x['site_rep'] == x['record_uid'])
    reps = []
    for x in els:
        if not x['is_site_rep']:
            continue
        for y in reps:
            if y['strain'] == x['strain'] and same_element(y['elem_seq'], x['elem_seq']):
                x['element_rep'] = y['record_uid']
                break
        else:
            x['element_rep'] = x['record_uid']
            reps.append(x)
    byuid = {x['record_uid']: x for x in els}
    for x in els:
        if not x['is_site_rep']:
            x['element_rep'] = byuid[x['site_rep']]['element_rep']
        x['is_element_rep'] = int(x['element_rep'] == x['record_uid'])
    members = collections.defaultdict(list)
    for x in els:
        members[x['element_rep']].append(x)
    for x in els:
        m = members[x['element_rep']]
        # element-level properties: any member (the members are the same sequence)
        x['el_whole'] = int(any(k['n_whole_giant'] for k in m))
        x['el_mob_recombinase'] = int(any(k['mob_class'] == 'recombinase' for k in m))
        x['el_integrase'] = int(any(k['n_integrase'] > 0 for k in m))
        x['el_LSR'] = int(any('LSR' in k['classes_in_element'].split(';') for k in m))
        x['el_transposase_only'] = int(all(k['mob_class'] == 'transposase_only' for k in m))
        x['el_members'] = ';'.join(k['record_uid'] for k in m)
    cols = ['record_uid', 'genome_id', 'strain', 'type', 'start', 'end', 'removed_bp', 'inserted_bp', 'filter', 'support',
            'af', 'sv_class', 'mob_class', 'n_integrase', 'n_transposase', 'classes_in_element', 'n_cds', 'site_id',
            'is_site_rep', 'element_rep', 'is_element_rep', 'el_members', 'mob_cluster', 'seg_bp', 'whole_giant',
            'n_whole_giant', 'giant_bp_whole', 'giant_bp_any', 'min_giant_gene_bp', 'can_hold_giant', 'p_whole_null',
            'el_whole', 'el_mob_recombinase', 'el_integrase', 'el_LSR', 'el_transposase_only', 'key_genes']
    M.write_tsv(O + '/elements.tsv', sorted(els, key=lambda x: (x['genome_id'], x['start'])), cols)

    # ------------------------------------------------------------------ tests a and b
    tests = []

    def add(test, sset, unit, n, obs, exp, p, note='', lo='', hi=''):
        tests.append(dict(test=test, set=sset, unit=unit, n=n, observed=obs,
                          expected=('%.4g' % exp) if isinstance(exp, float) else exp,
                          null_lo=lo, null_hi=hi, p_value=('%.4g' % p) if isinstance(p, float) else p, note=note))

    def perm_bp(sel):
        """joint random placement of every segment of the selected elements: bp in giant genes (any overlap) and
        bp of giant genes wholly inside, over the elements; returns two arrays of length nperm."""
        tot_any = np.zeros(a.nperm)
        tot_whole = np.zeros(a.nperm)
        for x in sel:
            g = x['genome_id']
            n = N[g]
            for _, L, _s in x['segments']:
                st = rng.integers(1, n + 1, size=a.nperm)
                tot_any += circ_sum(pre_g[g], n, st, L)
                for q in giant[g]:
                    glen = q['end'] - q['start'] + 1
                    if L >= glen:
                        inside = ((q['start'] - st) % n) + glen <= L
                        tot_whole += inside * glen
        return tot_any, tot_whole

    units = [('records', lambda x: True), ('sites', lambda x: x['is_site_rep']),
             ('elements', lambda x: x['is_element_rep'])]
    sets = [('recombinase (mob_class)', lambda x, el: x['el_mob_recombinase'] if el else x['mob_class'] == 'recombinase'),
            ('integrase (release n_integrase > 0)', lambda x, el: x['el_integrase'] if el else x['n_integrase'] > 0),
            ('LSR (mobility table class)', lambda x, el: x['el_LSR'] if el else 'LSR' in x['classes_in_element'].split(';')),
            ('transposase only (mob_class)',
             lambda x, el: x['el_transposase_only'] if el else x['mob_class'] == 'transposase_only'),
            ('no mobility gene (mob_class none)', lambda x, el: (not el and x['mob_class'] == 'none')
             or (el and all(k['mob_class'] == 'none' for k in members[x['element_rep']]))),
            ('all', lambda x, el: True)]
    for uname, ufun in units:
        for sname, sfun in sets:
            sel = [x for x in els if ufun(x) and sfun(x, uname == 'elements')]
            if not sel:
                add('a_whole_gene_cargo', sname, uname, 0, 0, 0.0, 'NA', 'empty set')
                continue
            obs = sum((x['el_whole'] if uname == 'elements' else x['n_whole_giant'] > 0) for x in sel)
            ps = [x['p_whole_null'] for x in sel]
            able = sum(x['can_hold_giant'] for x in sel)
            add('a_whole_gene_cargo', sname, uname, len(sel), obs, float(sum(ps)), M.pbin_pvalue(ps, obs),
                'Poisson-binomial P(X >= obs); %d of %d long enough to hold the smallest giant gene of their genome; '
                'positives: %s' % (able, len(sel), ','.join(x['record_uid'] for x in sel if x['n_whole_giant']) or '-'))
            tot = sum(x['seg_bp'] for x in sel)
            pa, pw = perm_bp(sel)
            for nm, o, arr in (('b_bp_share_any_overlap', sum(x['giant_bp_any'] for x in sel), pa),
                               ('b_bp_share_whole_genes', sum(x['giant_bp_whole'] for x in sel), pw)):
                exp = float(arr.mean() / tot)
                add(nm, sname, uname, len(sel), '%.4f' % (o / tot), exp,
                    float((np.sum(arr >= o) + 1) / (a.nperm + 1)),
                    'share of %d element bp in genes >= %d aa (%d bp); permutation P(>= obs), %d placements; genome '
                    'share (bp-weighted over the elements) %.4f' % (tot, a.min_aa, o, a.nperm,
                                                                   sum(frac_g[x['genome_id']] * x['seg_bp'] for x in sel) / tot),
                    '%.4f' % (np.percentile(arr, 2.5) / tot), '%.4f' % (np.percentile(arr, 97.5) / tot))

    # ------------------------------------------------------------------ test c: the giant genes' context
    el_iv = collections.defaultdict(list)  # removed reference intervals of the elements (>= min-bp)
    for x in els:
        if x['type'] in ('DEL', 'REP') and x['removed_bp'] >= a.min_bp:
            el_iv[x['genome_id']].append((x['start'], x['end'], x['record_uid']))
    ctx = []
    for g in gids:
        n = N[g]
        allst = np.arange(1, n + 1)
        for q in giant[g]:
            glen = q['end'] - q['start'] + 1
            ins = [u for s, e, u in el_iv[g] if any(q['start'] - sh >= s and q['end'] - sh <= e for sh in (0, n))]
            ok = np.zeros(n, dtype=bool)
            for s, e, _u in el_iv[g]:
                if e - s + 1 >= glen:
                    ok[(np.arange(s, e - glen + 2) - 1) % n] = True
            row = dict(genome_id=g, strain=STRAIN.get(g, g), gid=q['gid'], start=q['start'], end=q['end'],
                       strand=q['strand'], aa=q['aa'], gene_bp=glen, inside_element=';'.join(ins),
                       n_inside_element=int(bool(ins)), p_inside_null=float(ok.mean()))
            for key in KEYS:
                row['n_%s_within_%d' % (key, a.near)] = int(near_count(g, key, q['start'], glen))
                row['p_%s_null' % key] = float((near_count(g, key, allst, glen) > 0).mean())
            near = []
            for m in mobg[g]:
                d1 = (q['start'] - m['mid']) % n
                d2 = (m['mid'] - q['end']) % n
                if 0 < d1 <= a.near or 0 < d2 <= a.near:
                    near.append('%s:%s' % (m['gid'], m['cls']))
            row['mobility_genes_near'] = ';'.join(near)
            row['large_serine_recombinase_near'] = ';'.join(
                '%s:%daa' % (m['gid'], m['aa']) for m in mobg[g] if m['lsr']
                and (0 < (q['start'] - m['mid']) % n <= a.near or 0 < (m['mid'] - q['end']) % n <= a.near))
            ctx.append(row)
    M.write_tsv(O + '/giant_gene_context.tsv', ctx)
    for label, keep in (('all giant genes', lambda r: True),
                        ('susan_543_C dropped (same strain as susan2_1189_C)', lambda r: r['genome_id'] != 'susan_543_C'),
                        ('genomes with InDels only (two soil genomes dropped)', lambda r: not r['genome_id'].startswith('soil')),
                        ('genomes with InDels, susan_543_C dropped',
                         lambda r: not r['genome_id'].startswith('soil') and r['genome_id'] != 'susan_543_C')):
        sel = [r for r in ctx if keep(r)]
        obs = sum(r['n_inside_element'] for r in sel)
        ps = [r['p_inside_null'] for r in sel]
        add('c_giant_gene_inside_element', label, 'giant genes', len(sel), obs, float(sum(ps)), M.pbin_pvalue(ps, obs),
            'gene-length interval at random on the genome, wholly inside the removed interval of an element >= %d bp; '
            'positives: %s' % (a.min_bp, ','.join('%s|%s' % (r['genome_id'], r['gid']) for r in sel if r['n_inside_element'])))
        for key in KEYS:
            k = 'n_%s_within_%d' % (key, a.near)
            obs = sum(r[k] > 0 for r in sel)
            ps = [r['p_%s_null' % key] for r in sel]
            add('c_giant_gene_near_%s' % key, label, 'giant genes', len(sel), obs, float(sum(ps)),
                M.pbin_pvalue(ps, obs),
                '>= 1 %s gene (midpoint) within %d bp of either end; P(X >= obs); P(X <= obs) = %.4g'
                % (key, a.near, M.pbin_pvalue(ps, obs, lower=True)))
    M.write_tsv(O + '/cargo_tests.tsv', tests)

    # ------------------------------------------------------------------ test d: composition
    comp = []
    cargo_genes = set()
    for x in els:
        for w in x['whole_giant'].split(';'):
            if w and not w.startswith('alt_'):
                cargo_genes.add((x['genome_id'], w.split(':')[0]))
    for g in gids:
        s = seq[g]
        n = N[g]
        gv = tetra(s)
        ggc = gc(s)
        wd, wgc, wpos = [], [], []
        for st in range(0, n - 10000 + 1, 5000):
            w = s[st:st + 10000]
            wd.append(float(np.linalg.norm(tetra(w) - gv)))
            wgc.append(gc(w))
            wpos.append(st + 1)
        wd, wgc, wpos = np.array(wd), np.array(wgc), np.array(wpos)

        def describe(kind, name, aa, sq, extra=''):
            wins = [sq[i:i + 10000] for i in range(0, max(1, len(sq) - 10000 + 1), 5000)]
            dd = [float(np.linalg.norm(tetra(w) - gv)) for w in wins]
            med = float(np.median(dd))
            comp.append(dict(genome_id=g, kind=kind, name=name, aa=aa, bp=len(sq), gc='%.4f' % gc(sq),
                             genome_gc='%.4f' % ggc, gc_z_vs_10kb_windows='%.2f' % ((gc(sq) - wgc.mean()) / wgc.std()),
                             gc_pctile_vs_10kb_windows='%.1f' % (100 * float((wgc <= gc(sq)).mean())),
                             tetra_dist_whole='%.5f' % float(np.linalg.norm(tetra(sq) - gv)),
                             n_10kb_windows=len(wins), tetra_dist_10kb_median='%.5f' % med,
                             tetra_pctile_of_median_vs_genome_windows='%.1f' % (100 * float((wd <= med).mean())),
                             genome_window_dist_median='%.5f' % float(np.median(wd)),
                             genome_window_dist_p95='%.5f' % float(np.percentile(wd, 95)),
                             n_genome_windows=len(wd), note=extra))
        for q in giant[g]:
            sq = circ_slice(s, q['start'], q['end'])
            describe('cargo_giant_gene' if (g, q['gid']) in cargo_genes else 'giant_gene', q['gid'], q['aa'], sq,
                     'shorter than one 10 kb window: the whole gene is the window' if len(sq) < 10000 else '')
        for x in els:
            if x['genome_id'] == g and x['n_whole_giant'] and x['type'] in ('DEL', 'REP'):
                rest = s[x['start'] - 1:x['end']]
                for q in giant[g]:
                    if q['start'] >= x['start'] and q['end'] <= x['end']:
                        cut = s[q['start'] - 1:q['end']]
                        rest = rest.replace(cut, '')
                describe('element_whole', x['record_uid'], '', s[x['start'] - 1:x['end']])
                if len(rest) >= 4000:
                    describe('element_without_giant_gene', x['record_uid'], '', rest)
    M.write_tsv(O + '/composition.tsv', comp)

    # ------------------------------------------------------------------ test e: homologs of the cargo giant genes
    prot = M.read_fasta(a.workdir + '/proteins.faa')
    q_faa = O + '/work/cargo_giant.faa'
    with open(q_faa, 'w') as f:
        for g, gid in sorted(cargo_genes):
            f.write('>%s|%s\n%s\n' % (g, gid, prot['%s|%s' % (g, gid)]))
    bl = O + '/work/cargo_giant_vs_all.blastp.tsv'
    if not os.path.exists(bl):
        run([a.blastp, '-query', q_faa, '-subject', a.workdir + '/proteins.faa', '-evalue', '1e-10', '-seg', 'no',
             '-max_hsps', '500', '-max_target_seqs', '5000', '-num_threads', '1', '-out', bl, '-outfmt',
             '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'], log)
    agg = collections.defaultdict(lambda: dict(q=[], s=[], idn=0.0, aln=0, bits=0.0, ev=1.0))
    for l in open(bl):
        f = l.rstrip('\n').split('\t')
        if f[0] == f[1]:
            continue
        d = agg[(f[0], f[1])]
        d['q'].append((int(f[4]), int(f[5])))
        d['s'].append((min(int(f[6]), int(f[7])), max(int(f[6]), int(f[7]))))
        d['idn'] += float(f[2]) * int(f[3])
        d['aln'] += int(f[3])
        d['bits'] = max(d['bits'], float(f[9]))
        d['ev'] = min(d['ev'], float(f[8]))
        d['qlen'], d['slen'] = int(f[10]), int(f[11])
    all_iv = collections.defaultdict(list)  # removed interval of ANY of the 265 records
    for u, r in rec.items():
        if r['type'] in ('DEL', 'REP'):
            all_iv[r['genome_id']].append((int(r['start']), int(r['end']), u))
    hom = []
    for (qid, sid), d in agg.items():
        g, gid = sid.split('|')
        x = gene_by[g][gid]
        qc = M.union_bp(d['q']) / d['qlen']
        sc = M.union_bp(d['s']) / d['slen']
        glen = x['end'] - x['start'] + 1
        inside = [u for s, e, u in all_iv[g] if x['start'] >= s and x['end'] <= e]
        hom.append(dict(query=qid, subject=sid, subject_gene=x['gid'], subject_aa=x['aa'], subject_start=x['start'],
                        subject_end=x['end'], query_cov='%.3f' % qc, subject_cov='%.3f' % sc,
                        identity_weighted='%.1f' % (d['idn'] / d['aln']), n_hsp=len(d['q']), best_bitscore=d['bits'],
                        best_evalue='%.2g' % d['ev'],
                        same_strain_counterpart=int(STRAIN.get(g, g) == STRAIN.get(qid.split('|')[0], qid.split('|')[0])
                                                    and g != qid.split('|')[0]),
                        inside_removed_interval_of_record=';'.join(inside),
                        n_recombinase_within_near=int(near_count(g, 'recombinase', x['start'], glen)),
                        n_transposase_within_near=int(near_count(g, 'transposase', x['start'], glen)),
                        subject_is_giant=int(x['aa'] >= a.min_aa)))
    hom.sort(key=lambda r: (r['query'], -float(r['query_cov'])))
    M.write_tsv(O + '/cargo_homologs.tsv', hom or [dict(query='none')])

    with open(O + '/README.txt', 'w') as f:
        f.write('elements.tsv\tevery record that removes or inserts >= %d bp (one row per record; site / element '
                'representatives flagged), its giant-gene content and the null probability of holding a whole giant gene\n'
                % a.min_bp)
        f.write('cargo_tests.tsv\ttests a (whole-gene cargo, Poisson-binomial), b (bp share, permutation) and c '
                '(giant genes inside elements / near mobility genes), each by set and unit\n')
        f.write('giant_gene_context.tsv\tone row per giant gene (origin-spanning gene joined): element membership, '
                'mobility genes within %d bp, null probabilities\n' % a.near)
        f.write('mobility_genes.tsv\trecombinase / transposase genes of the seven genomes (Pfam 36 GA, catalytic models)\n')
        f.write('composition.tsv\tGC and tetranucleotide distance of every giant gene and of the cargo elements against '
                '10 kb genome windows\n')
        f.write('cargo_homologs.tsv\tblastp homologs (e <= 1e-10) of the cargo giant genes among all proteins of the '
                'seven genomes, with their context\n')
        f.write('commands.txt\tthe command lines run\n')
        f.write('work/\tintermediate files (HMM subset, domtblout, blastp table)\n')
    print('elements %d records, %d sites, %d unique; giant genes %d' % (
        len(els), sum(x['is_site_rep'] for x in els), sum(x['is_element_rep'] for x in els), n_giant), file=sys.stderr)


if __name__ == '__main__':
    main()
