#!/usr/bin/env python3
"""Multi-module sites of the susan / susan2 CPR genomes, and the host range of their modules.

Question (shuai 2026-11-10): is the tRNA-Glu pattern of the curated Saccharibacteria (one site, several different
modules; one module in two species) general among the InDels of the CoronaMine CPR genomes?

Inputs: the CPR element catalogue (bench/cpr_elements/, CAT) and the two CoronaMine assemblies.
Outputs (OUT = CAT/multimodule/):
  sites.tsv          every site (records sharing a breakpoint within TOL bp; sites of the two samples of one species
                     joined by mapping 500 bp flanks) with >= 2 different catalogue elements
  site_modules.tsv   one row per site x element
  module_pairs.tsv   element pairs of one site: shared nucleotides, serine-recombinase identity
  module_hosts.tsv   every full-length copy of a >= 5 kb element on a contig that is not the carrier genome, with the
                     relation of that contig's flanks to the carrier genome
All coordinates 1-based closed as in the catalogue.
"""
import collections
import os
import subprocess
import sys

import pandas as pd
import pysam

CAT = '/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09'
GEN = '/groups/banfield/projects/multienv/findel/batch/CPR/genomes'
OUT = sys.argv[1] if len(sys.argv) > 1 else CAT + '/multimodule'
THREADS = int(sys.argv[2]) if len(sys.argv) > 2 else 8
TOL = 30            # breakpoints of one site
FLANK = 500         # flank used to join the sites of two same-species genomes
HOST_FLANK = 20000  # flank of a foreign copy compared with the carrier genome
os.makedirs(OUT + '/work', exist_ok=True)
W = OUT + '/work/'


def sh(cmd):
    subprocess.run(cmd, shell=True, check=True, executable='/bin/bash')


def paf(path, minlen=0):
    for line in open(path):
        p = line.rstrip('\n').split('\t')
        de = [x for x in p[12:] if x.startswith('de:f:')]
        r = dict(q=p[0], ql=int(p[1]), qs=int(p[2]), qe=int(p[3]), strand=p[4], t=p[5], tl=int(p[6]), ts=int(p[7]),
                 te=int(p[8]), nm=int(p[9]), bl=int(p[10]), mapq=int(p[11]), ident=1 - float(de[0][5:]) if de else int(p[9]) / int(p[10]))
        if r['bl'] >= minlen:
            yield r


def union_len(iv):
    tot, cur = 0, -1
    for s, e in sorted(iv):
        s = max(s, cur)
        if e > s:
            tot += e - s
            cur = e
    return tot


# ---------------------------------------------------------------- records and per-genome sites
rec = pd.read_csv(CAT + '/work/records_all.tsv', sep='\t', low_memory=False)
cat = pd.read_csv(CAT + '/catalogue.tsv', sep='\t', low_memory=False)
rec = rec[(rec.source == 'batch') & rec['sample'].isin(['susan', 'susan2'])].reset_index(drop=True)
eid = {(g, i): e for g, i, e in zip(cat.genome_id, cat.id, cat.element_id)}
rec['element_id'] = [eid.get((g, i), '') for g, i in zip(rec.genome_id, rec.id)]
rec['bp_left'] = [p if t in ('INS', 'BND') else p - 1 for t, p in zip(rec.type, rec.pos)]   # last base before the event
rec['bp_right'] = [p if t in ('INS', 'BND') else e for t, p, e in zip(rec.type, rec.pos, rec.end)]
genomes = sorted(rec.genome_id.unique())
fasta = {g: pysam.FastaFile(f'{GEN}/{g}/{g}.fa') for g in genomes}
for g in genomes:
    assert fasta[g].nreferences == 1, g

parent = {i: i for i in rec.index}


def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


for g, sub in rec.groupby('genome_id'):
    pts = sorted([(b, i) for i, b in zip(sub.index, sub.bp_left)] + [(b, i) for i, b in zip(sub.index, sub.bp_right)])
    for (b1, i1), (b2, i2) in zip(pts, pts[1:]):
        if b2 - b1 <= TOL:
            parent[find(i1)] = find(i2)

# ---------------------------------------------------------------- same-species pairs: join sites through flanks
ani = pd.read_csv(CAT + '/transfer/ani/skani_all.tsv', sep='\t')
ani['a'] = ani.Ref_file.map(lambda x: os.path.basename(x)[:-3])
ani['b'] = ani.Query_file.map(lambda x: os.path.basename(x)[:-3])
partner = {}
for a, b, v in zip(ani.a, ani.b, ani.ANI):
    if a != b and a in fasta and b in fasta and v >= 95:
        partner[a] = b
with open(W + 'flanks.fa', 'w') as f:
    for i, r in rec.iterrows():
        if r.genome_id not in partner:
            continue
        fa = fasta[r.genome_id]
        L = fa.lengths[0]
        c = fa.references[0]
        if r.bp_left >= FLANK:
            f.write(f'>{i}|L\n{fa.fetch(c, r.bp_left - FLANK, r.bp_left)}\n')
        if r.bp_right + FLANK <= L:
            f.write(f'>{i}|R\n{fa.fetch(c, r.bp_right, r.bp_right + FLANK)}\n')
# each flank against the partner genome
proj = collections.defaultdict(list)   # record index -> [(partner genome, projected breakpoint)]
for g, p in partner.items():
    idx = set(rec.index[rec.genome_id == g])
    with open(W + 'q.fa', 'w') as f:
        name = None
        for line in open(W + 'flanks.fa'):
            if line[0] == '>':
                name = int(line[1:].split('|')[0])
            if name in idx:
                f.write(line)
    sh(f'minimap2 -x asm20 -c --secondary=no -t {THREADS} {GEN}/{p}/{p}.fa {W}q.fa > {W}q.paf 2>/dev/null')
    for a in paf(W + 'q.paf'):
        if a['mapq'] < 20 or a['ident'] < 0.95:
            continue
        i, side = a['q'].split('|')
        i = int(i)
        # the flank end touching the event: L flank = its last base, R flank = the base before its first base
        if side == 'L':
            if a['qe'] < FLANK - 5:
                continue
            b = a['te'] if a['strand'] == '+' else a['ts']
        else:
            if a['qs'] > 5:
                continue
            b = a['ts'] if a['strand'] == '+' else a['te']
        proj[i].append((p, b))
bp_index = collections.defaultdict(list)
for i, r in rec.iterrows():
    bp_index[r.genome_id].append((r.bp_left, i))
    bp_index[r.genome_id].append((r.bp_right, i))
for i, lst in proj.items():
    for p, b in lst:
        for b2, j in bp_index[p]:
            if abs(b2 - b) <= TOL:
                parent[find(i)] = find(j)
rec['site'] = [find(i) for i in rec.index]

# ---------------------------------------------------------------- element tables
cl = pd.read_csv(CAT + '/pattern/element_classes.tsv', sep='\t').set_index('element_id')
it = pd.read_csv(CAT + '/pattern/integration_sites.tsv', sep='\t').set_index('element_id')
el = pd.read_csv(CAT + '/elements.tsv', sep='\t').set_index('element_id')
la = pd.read_csv(CAT + '/pattern/lsr_architecture.tsv', sep='\t').set_index('element_id')
efa = pysam.FastaFile(CAT + '/elements.fna')

multi = [s for s, sub in rec.groupby('site') if sub.element_id[sub.element_id != ''].nunique() >= 2]
ids = sorted(set(rec.element_id[rec.site.isin(multi) & (rec.element_id != '')]))
with open(W + 'site_elems.fna', 'w') as f:
    for i in ids:
        f.write(f'>{i}\n{efa.fetch(i)}\n')
sh(f'minimap2 -x asm20 -c -X -N 500 -p 0.01 -t {THREADS} {W}site_elems.fna {W}site_elems.fna > {W}site_elems.paf 2>/dev/null')
cov = collections.defaultdict(list)
for a in paf(W + 'site_elems.paf', 200):
    if a['q'] != a['t'] and a['ident'] >= 0.85:
        cov[(a['q'], a['t'])].append((a['qs'], a['qe']))
        cov[(a['t'], a['q'])].append((a['ts'], a['te']))     # -X reports each pair once


def shared(q, t):
    return union_len(cov.get((q, t), [])) / cl.length[q]


# serine recombinases of the elements at these sites, all against all
prot = {}
name = None
for line in open(CAT + '/pattern/context_proteins.faa'):
    if line[0] == '>':
        name = line[1:].split()[0]
        prot[name] = ''
    else:
        prot[name] += line.strip()
lsr = {e: la.LSR_protein[e] for e in ids if e in la.index and isinstance(la.LSR_protein[e], str)}
with open(W + 'lsr.faa', 'w') as f:
    for e, p in lsr.items():
        f.write(f'>{e}\n{prot[p].rstrip("*")}\n')
sh(f'diamond blastp --quiet --very-sensitive -q {W}lsr.faa -d {W}lsr.faa -s {W}lsr.faa -o {W}lsr.tsv -e 1e-5 -k 1000 '
   f'--outfmt 6 qseqid sseqid pident length qlen slen bitscore 2>/dev/null || '
   f'(diamond makedb --quiet --in {W}lsr.faa -d {W}lsr && diamond blastp --quiet --very-sensitive -q {W}lsr.faa -d {W}lsr -o {W}lsr.tsv '
   f'-e 1e-5 -k 1000 --outfmt 6 qseqid sseqid pident length qlen slen bitscore)')
lsr_id = {}
for line in open(W + 'lsr.tsv'):
    q, s, pid, ln, ql, sl, bs = line.split('\t')
    k = (q, s)
    if k not in lsr_id or float(bs) > lsr_id[k][2]:
        lsr_id[k] = (float(pid), int(ln) / max(int(ql), int(sl)), float(bs))

# ---------------------------------------------------------------- site tables
site_rows, mod_rows, pair_rows = [], [], []
for n, s in enumerate(multi):
    sub = rec[rec.site == s]
    es = sorted(set(sub.element_id[sub.element_id != '']), key=lambda e: -cl.length[e])
    kept = []                                     # unrelated modules: < 50 % of the shorter shared (>= 85 % identity) with a longer kept one;
                                                  # the others are diverged versions (elements are 95 % clusters) or nested forms
    for e in es:
        if all(shared(e, k) < 0.5 for k in kept):
            kept.append(e)
    at_trna = [e for e in es if it.tRNA_junction_class[e] == '3prime_end_of_tRNA']
    trnas = sorted(set(it.tRNA[e] for e in at_trna))
    classes = collections.Counter(cl.class_in_element[e] for e in kept)
    loc = ' = '.join(f'{g}:{x.bp_left.min()}-{x.bp_right.max()}' for g, x in sub.groupby('genome_id'))
    big = [e for e in kept if cl.length[e] >= 5000]
    if len([e for e in kept if cl.class_in_element[e] == 'LSR']) >= 2:
        kind = 'LSR_modules'
    elif len(big) >= 2:
        kind = 'modules_ge5kb_other'
    elif classes.get('DDE_IS_transposase', 0) >= 2 or (classes.get('DDE_IS_transposase', 0) >= 1 and len(big) < 2 and max(cl.length[e] for e in kept) < 5000):
        kind = 'IS_hotspot'
    else:
        kind = 'small_or_mixed'
    sid = f'S{n + 1:03d}'
    site_rows.append(dict(
        site=sid, location=loc, tax=sub.classification.iloc[0].split(';c__')[1], genomes=sub.genome_id.nunique(), n_records=len(sub),
        types=';'.join(f'{t}:{c}' for t, c in sub.type.value_counts().items()), n_elements=len(es), n_different_modules=len(kept),
        kind=kind, tRNA_3prime_end=';'.join(trnas), n_LSR_modules=sum(cl.class_in_element[e] == 'LSR' for e in kept),
        n_lower_bound=int(sub.lower_bound.sum()), n_BND=int((sub.type == 'BND').sum()),
        n_small_records=int(((sub.element_id == '') & (sub.type != 'BND') & (sub.lower_bound == 0)).sum()),
        max_module_bp=max(cl.length[e] for e in kept), second_module_bp=sorted(cl.length[e] for e in kept)[-2] if len(kept) > 1 else 0,
        modules=';'.join(kept), nested_or_variant=';'.join(e for e in es if e not in kept)))
    for e in es:
        x = sub[sub.element_id == e]
        mod_rows.append(dict(
            site=sid, element_id=e, different_module=int(e in kept), length=cl.length[e], cls=cl.class_in_element[e],
            tRNA_junction_class=it.tRNA_junction_class[e], tRNA=it.tRNA[e] if isinstance(it.tRNA[e], str) else '',
            LSR_aa=int(la.LSR_aa[e]) if e in la.index and pd.notna(la.LSR_aa[e]) else 0,
            records=';'.join(f'{g}|{i}|{t}|{p}-{q}|{f}|s{su}|af{af}' for g, i, t, p, q, f, su, af in
                             zip(x.genome_id, x.id, x.type, x.pos, x.end, x['filter'], x.support, x.af)),
            max_support=int(x.support.max()), n_genomes_catalogue=int(el.n_genomes[e]), n_host_genera=int(el.n_host_genera[e]),
            n_sites_of_this_element=rec[rec.element_id == e].site.nunique()))
    for i, a in enumerate(es):
        for b in es[i + 1:]:
            li = lsr_id.get((a, b)) or lsr_id.get((b, a))
            pair_rows.append(dict(site=sid, a=a, b=b, a_len=cl.length[a], b_len=cl.length[b],
                                  shared_frac_of_a=round(shared(a, b), 3), shared_frac_of_b=round(shared(b, a), 3),
                                  LSR_a=int(a in lsr), LSR_b=int(b in lsr), LSR_pident=li[0] if li else '',
                                  LSR_aln_cov=round(li[1], 2) if li else ''))
sites = pd.DataFrame(site_rows)
order = {'LSR_modules': 0, 'modules_ge5kb_other': 1, 'small_or_mixed': 2, 'IS_hotspot': 3}
sites = sites.sort_values(['kind', 'n_different_modules', 'second_module_bp'], key=lambda c: c.map(order) if c.name == 'kind' else -c)
sites.to_csv(OUT + '/sites.tsv', sep='\t', index=False)
pd.DataFrame(mod_rows).to_csv(OUT + '/site_modules.tsv', sep='\t', index=False)
pd.DataFrame(pair_rows).to_csv(OUT + '/module_pairs.tsv', sep='\t', index=False)
rec[['genome_id', 'id', 'type', 'pos', 'end', 'event_bp', 'filter', 'support', 'af', 'lower_bound', 'element_id', 'site']].to_csv(
    W + 'records_sites.tsv', sep='\t', index=False)

# ---------------------------------------------------------------- host range of the >= 5 kb elements
ASM = {r[0]: r[1] for r in (line.rstrip('\n').split('\t') for line in open(CAT + '/transfer/assemblies.tsv'))}
hits = pd.read_csv(CAT + '/transfer/assembly_hits.tsv', sep='\t')
hits = hits[hits.assembly.isin(['susan', 'susan2']) & (hits.full_length == 1) & (hits.flank_host_relation != 'own_genome')].reset_index(drop=True)
carriers = cat.groupby('element_id').genome_id.agg(lambda x: sorted(set(x)))
carrier_pos = {(e, g): sorted(zip(x.pos, x.end)) for (e, g), x in cat.groupby(['element_id', 'genome_id'])}
asm_fa = {a: pysam.FastaFile(ASM[a]) for a in ('susan', 'susan2')}
with open(W + 'host_flanks.fa', 'w') as f:
    for i, h in hits.iterrows():
        fa = asm_fa[h.assembly]
        s0, e0 = int(h.contig_start), int(h.contig_end)
        a = max(0, s0 - 1 - HOST_FLANK)
        if s0 - 1 - a >= 1000:
            f.write(f'>{i}|L\n{fa.fetch(h.contig, a, s0 - 1)}\n')
        b = min(int(h.contig_len), e0 + HOST_FLANK)
        if b - e0 >= 1000:
            f.write(f'>{i}|R\n{fa.fetch(h.contig, e0, b)}\n')
with open(W + 'panel.fa', 'w') as f:
    for g in genomes:
        f.write(f'>{g}\n{fasta[g].fetch(fasta[g].references[0])}\n')
sh(f'minimap2 -x asm20 -c -N 50 -t {THREADS} {W}panel.fa {W}host_flanks.fa > {W}host_flanks.paf 2>/dev/null')
fl = collections.defaultdict(list)
flank_len = {}
for a in paf(W + 'host_flanks.paf', 500):
    fl[a['q']].append(a)
    flank_len[a['q']] = a['ql']
name = None
for line in open(W + 'host_flanks.fa'):
    if line[0] == '>':
        name = line[1:].strip()
    else:
        flank_len[name] = len(line.strip())
rows = []
for i, h in hits.iterrows():
    car = carriers[h.element_id]
    species = set(car) | {partner[g] for g in car if g in partner}
    d = dict(h)
    d['carrier_genomes'] = ';'.join(car)
    best_rel = []
    for side in 'LR':
        q = f'{i}|{side}'
        L = flank_len.get(q, 0)
        d[f'{side}_flank_bp'] = L
        al = fl.get(q, [])
        # best genome by aligned bases of this flank
        per = collections.defaultdict(list)
        for a in al:
            per[a['t']].append(a)
        in_species = {g: v for g, v in per.items() if g in species}
        pick = in_species or per
        if not pick or L == 0:
            d[f'{side}_genome'] = ''
            d[f'{side}_aligned_frac'] = 0
            d[f'{side}_identity'] = ''
            d[f'{side}_at_carrier_site'] = ''
            best_rel.append('none' if L else 'no_flank')
            continue
        g = max(pick, key=lambda k: union_len([(a['qs'], a['qe']) for a in pick[k]]))
        v = pick[g]
        afrac = union_len([(a['qs'], a['qe']) for a in v]) / L
        ident = sum(a['ident'] * a['bl'] for a in v) / sum(a['bl'] for a in v)
        # does the flank end next to the element's own site in that genome
        near = ''
        if g in species:
            pos = [p for gg in species for p in carrier_pos.get((h.element_id, gg), []) if gg == g]
            near = int(any(min(abs(a['ts'] - p0), abs(a['te'] - p0), abs(a['ts'] - p1), abs(a['te'] - p1)) <= 2000 for a in v for p0, p1 in pos)) if pos else ''
        d[f'{side}_genome'] = g
        d[f'{side}_aligned_frac'] = round(afrac, 3)
        d[f'{side}_identity'] = round(ident, 4)
        d[f'{side}_at_carrier_site'] = near
        if g in species and afrac >= 0.3:
            best_rel.append('carrier_species' if ident >= 0.95 else 'carrier_relative')
        elif afrac >= 0.3:
            best_rel.append('other_panel_genome' if ident >= 0.95 else 'other_panel_relative')
        else:
            best_rel.append('none')
    rel = set(best_rel) - {'no_flank'}
    if not rel:
        d['host_relation'] = 'contig_too_short'
    elif 'carrier_species' in rel:
        d['host_relation'] = 'carrier_species' + ('+other' if rel - {'carrier_species', 'none'} else '+unaligned_side' if 'none' in rel else '')
    elif 'carrier_relative' in rel:
        d['host_relation'] = 'relative_of_carrier_lt95'
    elif rel & {'other_panel_genome', 'other_panel_relative'}:
        d['host_relation'] = 'other_panel_organism'
    else:
        d['host_relation'] = 'organism_not_in_panel'
    rows.append(d)
mh = pd.DataFrame(rows)
mh.to_csv(OUT + '/module_hosts.tsv', sep='\t', index=False)
print('sites with >= 2 elements', len(sites), sites.kind.value_counts().to_dict())
print('different modules per site', sites.n_different_modules.value_counts().sort_index().to_dict())
print('foreign full-length copies', len(mh), mh.host_relation.value_counts().to_dict())
