#!/usr/bin/env python3
"""Species tree of the 95 circular CPR genomes of release 2026-11-11 with the number of LSR insertion sites per genome
(shuai 2026-11-11): inputs of the tree job and the source data of the figure (bench/plot_cpr_genome_tree.py).

  prep   link the 95 genome FASTAs into W/genomes/ (one file per genome, <genome_id>.fa) and write W/outgroup.faa, six
         GTDB r232 species representatives of Chloroflexota and Cyanobacteriota taken from the GTDB-Tk reference
         alignment and cut to the canonical bac120 mask, so they have the columns of GTDB-Tk's user alignment.
  table  after scripts/run_cpr_genome_tree_slurm.sh and scripts/run_cpr_genome_classify_slurm.sh: root the IQ-TREE tree
         on the outgroup branch, drop the outgroup, give every genome its GTDB r232 classification (the release
         table mixes two GTDB releases), count the LSR insertion sites of every genome and write the source data.

An LSR insertion site = a locus of one genome with Finddel complete INS / DEL / REP records (>= 500 bp, release
cpr_indel_stats_2026-11-11) whose element class is LSR (class_in_element); records of one genome that share a
breakpoint within TOL bp are one site (the rule of bench/cpr_multimodule_sites.py, here with the circular wrap). The
count is of sites that are polymorphic in the genome's own sample: a genome with LSR genes and no such record has 0.
All coordinates 1-based closed; breakpoint left = last base before the event, right = last base of the event (INS:
both = the base before the insertion).

  trna   tRNAscan-SE -B on every genome that has no W/trna/<genome_id>.trna.out yet (tRNAscan-SE of env bakta_env on
         PATH; four runs of two threads at a time, about 20 s per genome).

LSR genes (cpr_t4ss_lsr/2026-11-11/lsr_genes.tsv, complete ones) are counted per genome, and those at a tRNA: the
gene's 3' end within LSR_TRNA bp of the 3' end of a tRNA gene (the terminal gene of an element integrated at the tRNA).

usage: python bench/cpr_genome_tree_data.py prep|trna|table [work dir] [figure dir] [tree file]   (env finddel)"""
import collections
import concurrent.futures
import os
import subprocess
import sys

import pandas as pd

F = '/groups/banfield/projects/multienv/findel'
REL = F + '/release/complete_indels_2026-11-11'
STATS = F + '/release/cpr_indel_stats_2026-11-11/records.tsv'
CLUSTERS = F + '/loot_release/2026-11-11/cpr_genome_clusters.tsv'
PER_GENOME = F + '/cpr_t4ss_lsr/2026-11-11/per_genome.tsv'
GTDB = '/shared/db/gtdbtk/r232'
OUTGROUP = {  # GTDB r232 species representatives, the phyla next to Patescibacteriota in the bac120 tree
    'RS_GCF_000011905.1': 'Chloroflexota, Dehalococcoides mccartyi',
    'RS_GCF_000018865.1': 'Chloroflexota, Chloroflexus aurantiacus',
    'RS_GCF_000199675.1': 'Chloroflexota, Anaerolinea thermophila',
    'RS_GCF_000010065.1': 'Cyanobacteriota, Synechococcus elongatus',
    'RS_GCF_000011385.1': 'Cyanobacteriota, Gloeobacter violaceus',
    'RS_GCF_000009705.1': 'Cyanobacteriota, Trichormus sp000009705',
}
TOL = 30   # breakpoints of one site, as in bench/cpr_multimodule_sites.py
LSR_TRNA = 300   # an LSR gene is at a tRNA when the 3' ends of the two genes are this close
LSR_GENES = F + '/cpr_t4ss_lsr/2026-11-11/lsr_genes.tsv'
MODE = sys.argv[1] if len(sys.argv) > 1 else ''
W = sys.argv[2] if len(sys.argv) > 2 else F + '/cpr_genome_tree/2026-11-11'
FIG = sys.argv[3] if len(sys.argv) > 3 else F + '/bench/figures/cpr_genome_tree'
TREE = sys.argv[4] if len(sys.argv) > 4 else W + '/cpr_genomes.iqtree.treefile'   # the FastTree draft for a layout test


def cpr_genomes():
    g = pd.read_csv(REL + '/genomes.tsv', sep='\t', dtype=str).fillna('')
    g = g[g.host_group == 'CPR'].reset_index(drop=True)
    assert len(g) == 95 and g.genome_id.is_unique, len(g)
    g['tax_phylum'] = g.tax_phylum.replace({'Patescibacteria': 'Patescibacteriota'})   # one phylum, two GTDB spellings
    assert set(g.tax_phylum) == {'Patescibacteriota'}, set(g.tax_phylum)
    return g


def prep():
    g = cpr_genomes()
    os.makedirs(W + '/genomes', exist_ok=True)
    for gid, fa in zip(g.genome_id, g.genome_fasta):
        assert os.path.getsize(fa) > 0, fa
        dst = f'{W}/genomes/{gid}.fa'
        if os.path.islink(dst):
            os.remove(dst)
        os.symlink(fa, dst)
    mask = open(GTDB + '/masks/gtdb_r232_bac120.mask').read().strip()
    keep = [i for i, c in enumerate(mask) if c == '1']
    found = {}
    name = None
    with open(GTDB + '/msa/gtdb_r232_bac120.faa') as f:   # 7.8 GB, one sequence per line
        for line in f:
            if line[0] == '>':
                name = line[1:].strip()
            elif name in OUTGROUP:
                seq = line.strip()
                assert len(seq) == len(mask), (name, len(seq), len(mask))
                found[name] = ''.join(seq[i] for i in keep)
                if len(found) == len(OUTGROUP):
                    break
    assert set(found) == set(OUTGROUP), set(OUTGROUP) - set(found)
    with open(W + '/outgroup.faa', 'w') as f:
        for n in OUTGROUP:
            f.write(f'>{n}\n{found[n]}\n')
    with open(W + '/outgroup.tsv', 'w') as f:
        f.write('accession\ttaxon\n' + ''.join(f'{n}\t{t}\n' for n, t in OUTGROUP.items()))
    print(f'linked {len(g)} genomes into {W}/genomes; outgroup {len(found)} sequences x {len(keep)} masked columns '
          f'-> {W}/outgroup.faa')


def trna():
    g = cpr_genomes()
    os.makedirs(W + '/trna', exist_ok=True)
    todo = [(gid, fa) for gid, fa in zip(g.genome_id, g.genome_fasta) if not os.path.exists(f'{W}/trna/{gid}.trna.out')]

    def run(x):
        tmp = f'{W}/trna/{x[0]}.tmp'
        if os.path.exists(tmp):
            os.remove(tmp)
        subprocess.run(['tRNAscan-SE', '-B', '-q', '--thread', '2', '-o', tmp, x[1]], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.rename(tmp, f'{W}/trna/{x[0]}.trna.out')
    with concurrent.futures.ThreadPoolExecutor(4) as ex:
        list(ex.map(run, todo))
    print(f'tRNAscan-SE: {len(todo)} genomes run, {len(g)} outputs in {W}/trna')


def read_trna(gid):
    """[(name, start, end, strand, 3' end)] of one genome, 1-based closed."""
    out = []
    for line in open(f'{W}/trna/{gid}.trna.out'):
        p = [x.strip() for x in line.rstrip('\n').split('\t')]
        if len(p) < 9 or not p[1].isdigit():
            continue
        b, e = int(p[2]), int(p[3])
        out.append((f'tRNA-{p[4]}({p[5]})', min(b, e), max(b, e), '+' if b < e else '-', e))
    return out


def lsr_genes_at_trna(g):
    """One row per LSR gene (complete or fragment) with the nearest tRNA 3' end to the gene's 3' end."""
    lg = pd.read_csv(LSR_GENES, sep='\t')
    L = dict(zip(g.genome_id, g.genome_length.astype(int)))
    rows = []
    for gid in g.genome_id:
        tr = read_trna(gid)
        for r in lg[lg.genome == gid].itertuples():
            stop = r.end if r.strand == '+' else r.begin
            best = min(((min(abs(stop - t[4]), L[gid] - abs(stop - t[4])), t) for t in tr), key=lambda z: z[0],
                       default=(None, None))
            d, t = best
            rows.append(dict(genome_id=gid, protein=r.protein, kind=r.kind, start=r.begin, end=r.end, strand=r.strand,
                             end_3prime=stop, nearest_tRNA=t[0] if t else '', tRNA_strand=t[3] if t else '',
                             tRNA_end_3prime=t[4] if t else '', distance_3prime_ends=d if t else '',
                             at_tRNA=int(t is not None and d <= LSR_TRNA),
                             convergent_with_tRNA=int(t is not None and t[3] != r.strand)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- tree
def parse_newick(s):
    """-> (nodes, root); nodes[i] = dict(parent, kids, name, label, length). Internal labels are kept as text."""
    s = s.strip().rstrip(';')
    nodes = []

    def new(parent):
        nodes.append(dict(parent=parent, kids=[], name='', label='', length=0.0))
        if parent is not None:
            nodes[parent]['kids'].append(len(nodes) - 1)
        return len(nodes) - 1
    root = cur = new(None)
    i = 0
    while i < len(s):
        c = s[i]
        if c == '(':
            cur = new(cur)
            i += 1
        elif c == ',':
            cur = new(nodes[cur]['parent'])
            i += 1
        elif c == ')':
            cur = nodes[cur]['parent']
            i += 1
        else:
            j = i
            while j < len(s) and s[j] not in '(),':
                j += 1
            tok = s[i:j]
            lab, _, ln = tok.partition(':')
            if nodes[cur]['kids']:
                nodes[cur]['label'] = lab
            else:
                nodes[cur]['name'] = lab
            nodes[cur]['length'] = float(ln) if ln else 0.0
            i = j
    return nodes, root


def ingroup_tree(path, outgroup):
    """The tree without the outgroup, rooted where the outgroup branch joined it. The outgroup must be one side of one
    branch of the unrooted tree (asserted). Support values stay on their branches: every branch is taken as the
    undirected edge of the parsed tree, with the label that IQ-TREE wrote for it."""
    nodes, root = parse_newick(open(path).read())
    adj = collections.defaultdict(list)   # node -> [(neighbour, length, support label)]
    for i, n in enumerate(nodes):
        if n['parent'] is not None:
            adj[i].append((n['parent'], n['length'], n['label']))
            adj[n['parent']].append((i, n['length'], n['label']))
    if len(adj[root]) == 2:   # a bifurcating root is no node of the unrooted tree: join its two branches
        (a, la, sa), (b, lb, sb) = adj[root]
        adj[a] = [x for x in adj[a] if x[0] != root] + [(b, la + lb, sa or sb)]
        adj[b] = [x for x in adj[b] if x[0] != root] + [(a, la + lb, sa or sb)]
        del adj[root]
    tips = {i for i in adj if len(adj[i]) == 1}
    out = {i for i in tips if nodes[i]['name'] in outgroup}
    assert len(out) == len(outgroup), 'outgroup tips missing from the tree'

    def side(a, b):   # tips reached from b without crossing back to a
        seen, stack, got = {a, b}, [b], set()
        while stack:
            v = stack.pop()
            if v in tips:
                got.add(v)
            for w, _, _ in adj[v]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        return got
    edge = [(a, b, ln) for a in adj for b, ln, _ in adj[a] if side(a, b) == out]
    assert len(edge) == 1, 'the outgroup is not one clade of the unrooted tree'
    a, _, out_len = edge[0]   # a = the ingroup end of the outgroup branch = the root of the ingroup tree
    rows = []

    def walk(v, par, ln, sup):
        kids = [(w, l2, s2) for w, l2, s2 in adj[v] if w != par and not (v == a and side(v, w) == out)]
        rows.append(dict(node=f'n{v}', parent=f'n{par}' if par is not None else '', length=ln, support=sup,
                         tip=nodes[v]['name'] if v in tips else ''))
        for w, l2, s2 in kids:
            walk(w, v, l2, s2)
    sys.setrecursionlimit(10000)
    walk(a, None, 0.0, '')
    t = pd.DataFrame(rows)
    sp = t.support.str.split('/', expand=True)   # IQ-TREE -alrt -B: "SH-aLRT/UFBoot" on internal branches
    t['sh_alrt'] = sp[0] if sp.shape[1] > 1 else ''
    t['ufboot'] = sp[1] if sp.shape[1] > 1 else t.support
    t.loc[t.tip != '', ['sh_alrt', 'ufboot']] = ''
    return t.drop(columns='support').fillna(''), out_len


def to_newick(t):
    kids = collections.defaultdict(list)
    row = {r.node: r for r in t.itertuples()}
    for r in t.itertuples():
        if r.parent:
            kids[r.parent].append(r.node)

    def w(v):
        r = row[v]
        s = r.tip if not kids[v] else '(' + ','.join(w(k) for k in kids[v]) + ')' + (r.ufboot or '')
        return s + (f':{r.length:.8f}' if r.parent else '')
    return w(t.node[t.parent == ''].iloc[0]) + ';'


def clade_tips(t):
    kids = collections.defaultdict(list)
    for r in t.itertuples():
        if r.parent:
            kids[r.parent].append(r.node)
    tip = dict(zip(t.node, t.tip))
    memo = {}

    def tips(v):
        if v not in memo:
            memo[v] = frozenset([tip[v]]) if not kids[v] else frozenset().union(*(tips(k) for k in kids[v]))
        return memo[v]
    for v in t.node:
        tips(v)
    return memo


# ---------------------------------------------------------------- LSR insertion sites
def lsr_sites(g):
    st = pd.read_csv(STATS, sep='\t', dtype=str).fillna('')
    st = st[st.class_in_element == 'LSR']
    pos = pd.read_csv(REL + '/complete_indels_ge500bp.tsv', sep='\t', low_memory=False,
                      usecols=['record_uid', 'genome_id', 'contig', 'genome_length', 'type', 'start', 'end', 'event_bp',
                               'filter'])
    r = st[['record_uid', 'cluster', 'tRNA', 'tRNA_junction_class']].merge(pos, on='record_uid', how='left',
                                                                          validate='one_to_one')
    assert r.genome_id.notna().all(), 'LSR records missing from the release table'
    assert set(r.type) <= {'INS', 'DEL', 'REP'}, set(r.type)
    assert set(r.genome_id) <= set(g.genome_id)
    r = r.reset_index(drop=True)
    r['bp_left'] = [p if t == 'INS' else p - 1 for t, p in zip(r.type, r.start)]
    r['bp_right'] = [p if t == 'INS' else e for t, p, e in zip(r.type, r.start, r.end)]
    parent = {i: i for i in r.index}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for gid, sub in r.groupby('genome_id'):
        L = int(sub.genome_length.iloc[0])
        pts = sorted([(b, i) for i, b in zip(sub.index, sub.bp_left)] + [(b, i) for i, b in zip(sub.index, sub.bp_right)])
        for (b1, i1), (b2, i2) in zip(pts, pts[1:] + [(pts[0][0] + L, pts[0][1])]):   # the last pair closes the circle
            if b2 - b1 <= TOL:
                parent[find(i1)] = find(i2)
    r['site_key'] = [find(i) for i in r.index]
    rows = []
    for (gid, _), sub in r.groupby(['genome_id', 'site_key'], sort=False):
        trna = sorted(set(sub.tRNA) - {''})
        at_end = (sub.tRNA_junction_class == '3prime_end_of_tRNA').any()
        rows.append(dict(genome_id=gid, contig=sub.contig.iloc[0], first_breakpoint=int(sub.bp_left.min()),
                         last_breakpoint=int(sub.bp_right.max()), n_records=len(sub),
                         n_elements=sub.cluster.nunique(), types=';'.join(f'{k}:{v}' for k, v in
                                                                         sorted(collections.Counter(sub.type).items())),
                         at_tRNA_3prime_end=int(at_end), tRNA=';'.join(trna),
                         tRNA_junction_classes=';'.join(sorted(set(sub.tRNA_junction_class) - {''})),
                         max_event_bp=int(sub.event_bp.max()), elements=';'.join(sorted(set(sub.cluster))),
                         records=';'.join(sub.record_uid)))
    s = pd.DataFrame(rows).sort_values(['genome_id', 'first_breakpoint']).reset_index(drop=True)
    s.insert(0, 'site', [f'{a}|site{n}' for a, n in zip(s.genome_id, s.groupby('genome_id').cumcount() + 1)])
    return r, s


def table():
    g = cpr_genomes()
    os.makedirs(FIG, exist_ok=True)
    tree, out_len = ingroup_tree(TREE, set(OUTGROUP))
    assert set(tree.tip) - {''} == set(g.genome_id), set(g.genome_id) ^ (set(tree.tip) - {''})
    tree.to_csv(FIG + '/cpr_genome_tree_source_data_tree.csv', index=False)
    open(FIG + '/cpr_genome_tree.rooted.nwk', 'w').write(to_newick(tree) + '\n')

    rec, sites = lsr_sites(g)
    sites.to_csv(FIG + '/cpr_genome_tree_source_data_sites.csv', index=False)
    cl = pd.read_csv(CLUSTERS, sep='\t', dtype=str).set_index('genome_id')
    pg = pd.read_csv(PER_GENOME, sep='\t').set_index('genome')
    assert set(cl.index) == set(g.genome_id) == set(pg.index)
    frac = {}
    name = None
    for line in open(W + '/cpr_genomes.trim.faa'):   # the alignment the tree was built from
        if line[0] == '>':
            name = line[1:].split()[0]
            frac[name] = [0, 0]
        else:
            x = line.strip()
            frac[name][0] += sum(c not in '-Xx' for c in x)
            frac[name][1] += len(x)
    # one GTDB release (r232) for every tip: the release table's taxonomy mixes two releases (17 soil genomes carry
    # the older names, c__Paceibacteria / c__ABY1 for what r232 calls c__Minisyncoccia / c__Patescibacteriia)
    gt = pd.read_csv(W + '/gtdbtk_classify/gtdbtk.bac120.summary.tsv', sep='\t', dtype=str).set_index('user_genome')
    assert set(gt.index) == set(g.genome_id), set(g.genome_id) ^ set(gt.index)
    ranks = ['tax_domain', 'tax_phylum', 'tax_class', 'tax_order', 'tax_family', 'tax_genus', 'tax_species']
    old = g.set_index('genome_id')[ranks + ['taxonomy']]
    g['taxonomy_release_table'] = g.taxonomy
    g['taxonomy'] = g.genome_id.map(gt.classification)
    sp = g.taxonomy.str.split(';', expand=True)
    assert sp.shape[1] == 7, 'a genome without a full GTDB classification'
    for i, k in enumerate(ranks):
        g[k] = sp[i].str[3:]
    assert set(g.tax_phylum) == {'Patescibacteriota'}, set(g.tax_phylum)
    new = g.set_index('genome_id')
    print('GTDB r232 classification of the 95 genomes vs the release table, genomes with another name: ' + ', '.join(
        f'{k[4:]} {int((new[k] != old[k]).sum())}' for k in ranks[1:]))
    ns = sites.groupby('genome_id')
    t = g[['genome_id', 'dataset', 'habitat', 'sample', 'contig', 'genome_length', 'taxonomy', 'tax_phylum',
           'tax_class', 'tax_order', 'tax_family', 'tax_genus', 'tax_species', 'taxonomy_release_table']].copy()
    t['ani99_cluster'] = t.genome_id.map(cl.representative)
    t['ani99_cluster_size'] = t.genome_id.map(cl.cluster_size).astype(int)
    t['n_lsr_sites'] = t.genome_id.map(ns.size()).fillna(0).astype(int)
    t['n_lsr_sites_tRNA_3prime_end'] = t.genome_id.map(ns.at_tRNA_3prime_end.sum()).fillna(0).astype(int)
    t['n_lsr_sites_other'] = t.n_lsr_sites - t.n_lsr_sites_tRNA_3prime_end
    t['n_lsr_records'] = t.genome_id.map(rec.groupby('genome_id').size()).fillna(0).astype(int)
    t['n_lsr_elements'] = t.genome_id.map(rec.groupby('genome_id').cluster.nunique()).fillna(0).astype(int)
    t['n_lsr_genes'] = t.genome_id.map(pg.n_LSR).astype(int)
    lt = lsr_genes_at_trna(g)
    lt.to_csv(FIG + '/cpr_genome_tree_source_data_lsr_genes.csv', index=False)
    full = lt[lt.kind == 'LSR']
    assert (t.n_lsr_genes == t.genome_id.map(full.groupby('genome_id').size()).fillna(0).astype(int)).all()
    t['n_lsr_genes_at_tRNA'] = t.genome_id.map(full[full.at_tRNA == 1].groupby('genome_id').size()).fillna(0).astype(int)
    t['n_lsr_genes_other'] = t.n_lsr_genes - t.n_lsr_genes_at_tRNA
    t['n_lsr_gene_fragments'] = t.genome_id.map(lt[lt.kind != 'LSR'].groupby('genome_id').size()).fillna(0).astype(int)
    t['n_tRNA_genes'] = [len(read_trna(x)) for x in t.genome_id]
    t['n_tRNA_genes_with_lsr_gene'] = t.genome_id.map(
        full[full.at_tRNA == 1].groupby('genome_id').tRNA_end_3prime.nunique()).fillna(0).astype(int)
    t['marker_columns_present'] = [round(frac[x][0] / frac[x][1], 4) for x in t.genome_id]
    order = [x for x in tree.tip if x]   # the tree's tip order (depth first)
    t = t.set_index('genome_id').loc[order].reset_index()
    t.to_csv(FIG + '/cpr_genome_tree_source_data.csv', index=False)

    # ---- checks, printed
    ct = clade_tips(tree)
    sets = set(ct.values())
    print(f'tree: {len(order)} tips, outgroup branch {out_len:.3f}; alignment columns {next(iter(frac.values()))[1]}, '
          f'marker columns present per genome min {t.marker_columns_present.min():.2f} median '
          f'{t.marker_columns_present.median():.2f}')
    for lev in ('tax_class', 'tax_order'):
        bad = [f'{k} ({len(v)})' for k, v in t.groupby(lev).genome_id if frozenset(v) not in sets]
        print(f'{lev}: {t[lev].nunique()} taxa, not one clade: {", ".join(bad) if bad else "none"}')
    multi = [(k, frozenset(v)) for k, v in t.groupby('ani99_cluster').genome_id if len(v) > 1]
    bad = [k for k, v in multi if v not in sets]
    print(f'ANI >= 99 % clusters with several genomes: {len(multi)}, not one clade: {", ".join(bad) if bad else "none"}')
    print(f'LSR records {len(rec)} in {rec.genome_id.nunique()} genomes -> {len(sites)} sites '
          f'({int(sites.at_tRNA_3prime_end.sum())} at the 3\' end of a tRNA), {rec.cluster.nunique()} elements; sites '
          f'with several records {int((sites.n_records > 1).sum())}; genomes with 0 sites {int((t.n_lsr_sites == 0).sum())}'
          f' of which with an LSR gene {int(((t.n_lsr_sites == 0) & (t.n_lsr_genes > 0)).sum())}')
    print('sites per genome:', dict(sorted(collections.Counter(t.n_lsr_sites).items())))
    d = full.distance_3prime_ends.astype(float)
    print(f'LSR genes {len(full)} in {full.genome_id.nunique()} genomes: 3\' end within {LSR_TRNA} bp of a tRNA 3\' end '
          f'{int(full.at_tRNA.sum())} ({full.at_tRNA.mean():.1%}), of these convergent with the tRNA '
          f'{int(full[full.at_tRNA == 1].convergent_with_tRNA.sum())}; distance classes (bp) '
          + ', '.join(f'{a}-{b}: {int(((d >= a) & (d < b)).sum())}' for a, b in
                      ((0, 100), (100, 300), (300, 1000), (1000, 3000), (3000, 10000), (10000, 10 ** 9)))
          + f'; tRNA genes {int(t.n_tRNA_genes.sum())}, with an LSR gene at the 3\' end {int(t.n_tRNA_genes_with_lsr_gene.sum())}')
    print(t.groupby('tax_class').agg(genomes=('genome_id', 'size'), with_site=('n_lsr_sites', lambda x: int((x > 0).sum())),
                                     sites=('n_lsr_sites', 'sum'), lsr_genes=('n_lsr_genes', 'sum')).to_string())
    for f in ('cpr_genome_tree_source_data.csv', 'cpr_genome_tree_source_data_tree.csv',
              'cpr_genome_tree_source_data_sites.csv', 'cpr_genome_tree_source_data_lsr_genes.csv',
              'cpr_genome_tree.rooted.nwk'):
        print(f'{FIG}/{f}')


if __name__ == '__main__':
    if MODE == 'prep':
        prep()
    elif MODE == 'trna':
        trna()
    elif MODE == 'table':
        table()
    else:
        sys.exit(__doc__)
