#!/usr/bin/env python
"""Dedup of the linear CPR / DPANN / Omni Finddel records against the circular release (2026-11-22).
Usage: linear_dedup.py <scratch_dir>; needs circ.tsv lin_fa.tsv tri.tsv (skani triangle --sparse) in scratch_dir."""
import sys, os, re, glob, collections, subprocess
import pandas as pd, pysam
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf
def md(df, index=False):
    c=list(df.columns); return '\n'.join(['| '+' | '.join(c)+' |','|'+'---|'*len(c)]+['| '+' | '.join(str(x) for x in r)+' |' for r in df.values.tolist()])

S = sys.argv[1]
D = '/groups/banfield/projects/multienv/findel'
R = D + '/release/complete_indels_2026-11-20'
RUN = D + '/batch/runs/2026-11-21_55d7578/linear'
EXCL = ('asthma_', 'pozobravo_1', 'RES_22_07_11_W2_D1_B_MG_PACBIO')

def parse_vcf(path):
    rows = []
    for l in open(path):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        info = dict((kv.split('=', 1) + [True])[:2] if '=' in kv else (kv, True) for kv in f[7].split(';'))
        t = info.get('SVTYPE')
        if t not in ('INS', 'DEL', 'REP'): continue
        if 'LOWER_BOUND' in info: continue
        sv = abs(int(info.get('SVLEN', 0))); il = int(info.get('INSLEN', 0) or 0)
        eb = max(sv, il)
        if not (500 <= eb < 100000): continue
        rows.append(dict(id=f[2], pos=int(f[1]), end=int(info.get('END', f[1])), type=t, event_bp=eb, filter=f[6]))
    return rows

man = pd.read_csv(D + '/batch/linear/manifest.tsv', sep='\t')
man = man[~man['sample'].str.startswith(EXCL)]
man['lineage'] = man.phylum.map(lambda p: 'Omnitrophota' if p == 'p__Omnitrophota' else ('CPR' if p in ('p__Patescibacteriota', 'p__Patescibacteria') else 'DPANN'))
circ = pd.read_csv(S + '/circ.tsv', sep='\t', header=None, names=['genome_id', 'fa', 'phylum'])
circ['lineage'] = circ.phylum.map(lambda p: 'Omnitrophota' if p == 'Omnitrophota' else ('CPR' if p.startswith('Patescibacteri') else 'DPANN'))
cl = pd.read_csv(S + '/circ_len.tsv', sep='\t', header=None, names=['genome_id', 'length']) if os.path.exists(S + '/circ_len.tsv') else None
rel = pd.read_csv(R + '/genomes.tsv', sep='\t').set_index('genome_id')
circ['length'] = circ.genome_id.map(rel.genome_length)
L = dict(zip(man.genome_id, man.length)); C = dict(zip(circ.genome_id, circ.length))

# records
recs = []
for g in man.genome_id:
    for r in parse_vcf(find_vcf(f'{RUN}/{g}/{g}')):
        r['genome_id'] = g; recs.append(r)
rec = pd.DataFrame(recs)
man['n_rec'] = man.genome_id.map(rec.groupby('genome_id').size()).fillna(0).astype(int)
man['n_pass'] = man.genome_id.map(rec[rec['filter'] == 'PASS'].groupby('genome_id').size()).fillna(0).astype(int)
man['n_ge10k'] = man.genome_id.map(rec[rec.event_bp >= 10000].groupby('genome_id').size()).fillna(0).astype(int)
man['n_pass_ge10k'] = man.genome_id.map(rec[(rec.event_bp >= 10000) & (rec['filter'] == 'PASS')].groupby('genome_id').size()).fillna(0).astype(int)

# skani pairs
t = pd.read_csv(S + '/tri.tsv', sep='\t')
gid = lambda p: os.path.basename(p)[:-3]
t['a'] = t.Ref_file.map(gid); t['b'] = t.Query_file.map(gid)
lenof = {**L, **C}
t['la'] = t.a.map(lenof); t['lb'] = t.b.map(lenof)
t['aln_a'] = t.Align_fraction_ref / 100 * t.la; t['aln_b'] = t.Align_fraction_query / 100 * t.lb
t['af_short'] = (t[['aln_a', 'aln_b']].max(axis=1)) / t[['la', 'lb']].min(axis=1)
t = t[t.a.isin(lenof) & t.b.isin(lenof)]
sp = t[(t.ANI >= 95) & (t.af_short >= 0.5)]
strain = sp[sp.ANI >= 99]
circset = set(circ.genome_id); linset = set(man.genome_id)

def components(nodes, edges):
    par = {n: n for n in nodes}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edges: par[f(a)] = f(b)
    comp = collections.defaultdict(list)
    for n in nodes: comp[f(n)].append(n)
    return list(comp.values())

# species clusters over circles+linear jointly
def clusters(df):
    return components(list(circset | linset), list(zip(df.a, df.b)))
spc = clusters(sp); stc = clusters(strain)
sp_id = {}; st_id = {}
for i, c in enumerate(sorted(spc, key=lambda c: -len(c))):
    for n in c: sp_id[n] = f'SP{i+1:04d}'
for i, c in enumerate(sorted(stc, key=lambda c: -len(c))):
    for n in c: st_id[n] = f'ST{i+1:04d}'

# best circle partner per linear
best = {}
for _, r in sp.iterrows():
    for l, c in ((r.a, r.b), (r.b, r.a)):
        if l in linset and c in circset:
            if l not in best or r.ANI > best[l][1]: best[l] = (c, r.ANI, r.af_short)
man['cls'] = ''
man['circle_partner'] = man.genome_id.map(lambda g: best.get(g, ('',))[0])
man['circle_ani'] = man.genome_id.map(lambda g: best.get(g, ('', None))[1])
man['species'] = man.genome_id.map(sp_id); man['strain'] = man.genome_id.map(st_id)
man['circle_partner_ge99'] = man.circle_ani.map(lambda a: a is not None and a == a and a >= 99)
nonA = man[man.circle_partner == '']
# redundancy among non-a: cluster with linear-only edges (same species)
edges = [(a, b) for a, b in zip(sp.a, sp.b) if a in set(nonA.genome_id) and b in set(nonA.genome_id)]
comps = components(list(nonA.genome_id), edges)
rep = {}
for c in comps:
    r = max(c, key=lambda g: (L[g], g))
    for g in c: rep[g] = r
def cls(g):
    if g in best: return 'a_circle_species'
    return 'c_novel_rep' if rep[g] == g else 'b_redundant_linear'
man['cls'] = man.genome_id.map(cls)
man['cluster_rep'] = man.genome_id.map(lambda g: rep.get(g, ''))
man['cluster_size_nonA'] = man.genome_id.map(lambda g: len(next(c for c in comps if g in c)) if g in rep else 0)
man['cross_sample_redundant'] = man.genome_id.map(lambda g: 'yes' if g in rep and rep[g] != g else '')
man[['genome_id', 'sample', 'lineage', 'phylum', 'length', 'cls', 'species', 'strain', 'circle_partner', 'circle_ani', 'cluster_rep', 'cluster_size_nonA', 'n_rec', 'n_pass', 'n_ge10k', 'n_pass_ge10k']].to_csv(
    '/home/shuaiw/Finddel/ladder/reports/linear_dedup_2026-11-22_clusters.tsv', sep='\t', index=False)
man.to_pickle(S + '/man.pkl'); rec.to_pickle(S + '/rec.pkl'); sp.to_pickle(S + '/sp.pkl'); strain.to_pickle(S + '/strain.pkl')
circ['species'] = circ.genome_id.map(sp_id)

out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))
P('## Counts per lineage and class')
rows = []
for lin in ('CPR', 'DPANN', 'Omnitrophota', 'ALL'):
    m = man if lin == 'ALL' else man[man.lineage == lin]
    for c in ('a_circle_species', 'b_redundant_linear', 'c_novel_rep'):
        x = m[m.cls == c]
        rows.append(dict(lineage=lin, cls=c, contigs=len(x), Mb=round(x.length.sum() / 1e6, 1), records=x.n_rec.sum(), PASS=x.n_pass.sum(), ge10kb=x.n_ge10k.sum(), PASS_ge10kb=x.n_pass_ge10k.sum()))
P(md(pd.DataFrame(rows)))
P('\n## Species / strain counts (95 % ANI, AF >= 50 % of shorter; strain 99 %)')
rows = []
for lin in ('CPR', 'DPANN', 'Omnitrophota', 'ALL'):
    cc = circ if lin == 'ALL' else circ[circ.lineage == lin]
    mm = man if lin == 'ALL' else man[man.lineage == lin]
    csp = set(cc.species)
    nov = mm[mm.cls == 'c_novel_rep']
    # strain-level: linear novel-species reps are all new; also strain-new within circle species
    cst = set(cc.genome_id.map(st_id))
    new_strain_in_a = mm[(mm.cls == 'a_circle_species') & (~mm.strain.isin(cst))]
    rows.append(dict(lineage=lin, circles=len(cc), circle_species=len(csp), linear_contigs=len(mm), linear_species_total=mm.species.nunique(), linear_in_circle_species=mm[mm.cls == 'a_circle_species'].species.nunique(),
                     novel_species_added=len(nov), linear_a_contigs_new_strain_cluster=len(new_strain_in_a), circle_strains=len(cst)))
P(md(pd.DataFrame(rows)))
open(S + '/part1.md', 'w').write('\n'.join(out))
print('\n'.join(out))
