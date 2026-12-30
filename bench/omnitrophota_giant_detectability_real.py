#!/usr/bin/env python
"""Omnitrophota giant genes: what do the REAL data say about detection versus biology? (2026-11-20)

The existing analysis (bench/omnitrophota_giant_indels.py) found that Finddel's complete InDels avoid genes >= 2,000 aa
(IS insertions most). This script asks, with real data only (no simulation), whether that is a detection effect.

Usage (env finddel: python 3.11, numpy, pysam, mappy, pyrodigal; minimap2 on PATH or --minimap2):
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omnitrophota_giant_detectability_real.py \
        --workdir /groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20_detectability_real \
        --threads 8 [--force] [--nperm 10000] [--steps A1,A2,A3,B1,B2,B3]

Inputs: the tables of the previous analysis (--prev: genes_<genome>.tsv, sites.tsv, records.tsv, secondary_vcf_records.tsv),
the release complete_indels_2026-11-16 (genomes, event sequences), and <genome>.nc.bam next to each genome FASTA.
All coordinates 1-based closed (INS start = end = base before the insertion). Reads: primary alignments only.

Steps (tables are regenerated into --workdir, markdown copies into report_tables.md):
  A1 site position classes (intergenic / gene length class), ref allele and either allele, binomial-type tests
     (permutation with the site's own geometry, Poisson-binomial for giant-vs-other conditional on genic), densities per Mb.
  A2 +-50 bp GC of IS sites against random positions, GC of giant genes / other genes / intergenic, TSD, base composition
     around the cut.
  A3 IS copies fixed in the references (transposase-only event sequences clustered at 90 %, mappy >= 90 % identity over
     >= 80 % of the IS), position relative to genes, and whether cutting the copy out joins the flanking ORFs.
  B1 repetitiveness: non-unique 31-mers and self-alignment (minimap2) coverage inside giant genes vs other genes / intergenic.
  B2 read mapping per 1 kb window of the nc.bam: depth, MAPQ, per-read identity, clipped reads, raw signal densities.
  B3 unresolved records (BND, non-PASS) in giant genes; raw soft-clip clusters (>= 2 reads, +-5 bp) without a complete record.
"""
import argparse, collections, csv, math, os, pickle, subprocess, sys
import numpy as np

R = '/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-16'
PREV = '/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20'
CLASS_EDGES = [1, 300, 1000, 2000, 5000]
CLASS_NAMES = ['intergenic', 'gene <300 aa', 'gene 300-999', 'gene 1000-1999', 'gene 2000-4999', 'gene >=5000']
GIANT = 2000
COMP = str.maketrans('ACGT', 'TGCA')


# ------------------------------------------------------------------ helpers
def tsv(path):
    return list(csv.DictReader(open(path), delimiter='\t'))


def write_tsv(path, rows, cols=None):
    if not rows:
        open(path, 'w').write('(empty)\n')
        return
    cols = cols or list(rows[0].keys())
    with open(path, 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for r in rows:
            f.write('\t'.join(fmt(r.get(c, '')) for c in cols) + '\n')


def fmt(x):
    if isinstance(x, (float, np.floating)):
        return '%.4g' % x
    return str(x)


def md(rows, cols=None):
    if not rows:
        return '(none)'
    cols = cols or list(rows[0].keys())
    o = ['| ' + ' | '.join(cols) + ' |', '|' + '---|' * len(cols)]
    for r in rows:
        o.append('| ' + ' | '.join(fmt(r.get(c, '')) for c in cols) + ' |')
    return '\n'.join(o)


def read_fasta(path):
    d, name, buf = {}, None, []
    for line in open(path):
        if line.startswith('>'):
            if name is not None:
                d[name] = ''.join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        d[name] = ''.join(buf).upper()
    return d


def revcomp(s):
    return s.translate(COMP)[::-1]


def pbin_pvalue(ps, k, lower=False):
    dist = np.array([1.0])
    for p in ps:
        dist = np.convolve(dist, [1 - p, p])
    return float(dist[:k + 1].sum()) if lower else float(dist[k:].sum())


def pois_cdf(k, lam):
    if lam <= 0:
        return 1.0
    s, t = 0.0, math.exp(-lam)
    for i in range(k + 1):
        s += t
        t *= lam / (i + 1)
    return min(s, 1.0)


def pois_ci(k, alpha=0.05):
    """exact (Garwood) two-sided CI of a Poisson mean from one count"""
    lo = 0.0
    if k > 0:
        a, b = 0.0, k + 10.0 * math.sqrt(k) + 10
        for _ in range(80):
            m = (a + b) / 2
            if 1 - pois_cdf(k - 1, m) < alpha / 2:
                a = m
            else:
                b = m
        lo = (a + b) / 2
    a, b = float(k), k + 10.0 * math.sqrt(k + 1) + 20
    for _ in range(80):
        m = (a + b) / 2
        if pois_cdf(k, m) > alpha / 2:
            a = m
        else:
            b = m
    return lo, (a + b) / 2


def mannwhitney_p(x, y):
    """two-sided normal-approximation Mann-Whitney U P value (ties averaged)"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3 or len(y) < 3:
        return float('nan')
    allv = np.concatenate([x, y])
    order = np.argsort(allv, kind='mergesort')
    ranks = np.empty(len(allv))
    sv = allv[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    u = ranks[:len(x)].sum() - len(x) * (len(x) + 1) / 2
    mu, n = len(x) * len(y) / 2, len(x) + len(y)
    tie = sum(c ** 3 - c for c in collections.Counter(allv).values())
    sd = math.sqrt(len(x) * len(y) / 12 * ((n + 1) - tie / (n * (n - 1))))
    if sd == 0:
        return 1.0
    z = (u - mu) / sd
    return math.erfc(abs(z) / math.sqrt(2))


def union_bp(iv):
    iv = sorted(iv)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if ce is None or s > ce + 1:
            if ce is not None:
                tot += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    if ce is not None:
        tot += ce - cs + 1
    return tot


# ------------------------------------------------------------------ data
class Genome:
    pass


def load_genomes(a):
    genomes = [r for r in tsv(R + '/genomes.tsv') if r['tax_phylum'] == 'Omnitrophota']
    out = collections.OrderedDict()
    for r in genomes:
        g = Genome()
        g.id = r['genome_id']
        g.row = r
        fa = read_fasta(r['genome_fasta'])
        g.contig = r['contig'] if r['contig'] in fa else list(fa)[0]
        g.seq = fa[g.contig]
        g.L = len(g.seq)
        g.fasta = r['genome_fasta']
        g.bam = r['genome_fasta'].replace('.fa', '.nc.bam')
        g.genes = []
        for x in tsv(os.path.join(a.prev, 'genes_%s.tsv' % g.id)):
            g.genes.append(dict(gid=x['gid'], start=int(x['start']), end=int(x['end']), strand=int(x['strand']),
                                aa=int(x['aa']), partial=int(x['partial'])))
        cov = np.zeros(g.L + 3, dtype=np.int32)  # max aa of a gene covering each 1-based position
        for x in g.genes:
            cov[x['start']:x['end'] + 1] = np.maximum(cov[x['start']:x['end'] + 1], x['aa'])
        g.cov = cov
        arr = np.frombuffer(g.seq.encode(), dtype=np.uint8)
        code = np.full(len(arr), 4, dtype=np.int8)
        for i, ch in enumerate('ACGT'):
            code[arr == ord(ch)] = i
        g.code = np.concatenate([[4], code, [4, 4]]).astype(np.int8)  # 1-based, index 0 padding
        gc = np.concatenate([[0], np.cumsum((g.code == 1) | (g.code == 2))])
        ok = np.concatenate([[0], np.cumsum(g.code < 4)])
        g.gc_cum, g.ok_cum = gc, ok
        out[g.id] = g
    return out


def gc_window(g, a, b):
    a, b = max(1, a), min(g.L, b)
    n = g.ok_cum[b] - g.ok_cum[a - 1]
    return (g.gc_cum[b] - g.gc_cum[a - 1]) / n if n else float('nan')


def cls_of_aa(aa):
    return int(np.digitize(aa, CLASS_EDGES))


def read_fna(path):
    d, name, buf = {}, None, []
    for line in open(path):
        if line.startswith('>'):
            if name:
                d[name] = ''.join(buf).upper()
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        d[name] = ''.join(buf).upper()
    return d


def draw_aa(g, geom, rng, N):
    """max aa of the gene(s) at N random placements with the site's geometry (INS: both bases; DEL/REP: either end)"""
    typ, s, e = geom
    if typ == 'INS':
        p = rng.integers(1, g.L - 1, size=N)
        return np.minimum(g.cov[p], g.cov[p + 1]), p, None
    ln = e - s
    p = rng.integers(1, g.L - ln, size=N)
    return np.maximum(g.cov[p], g.cov[p + ln]), p, ln


# ------------------------------------------------------------------ A1, A2
def load_sites(a):
    sites = tsv(os.path.join(a.prev, 'sites.tsv'))
    for s in sites:
        s['start'], s['end'] = int(s['start']), int(s['end'])
        s['ref_aa'] = int(s['ref_bp_max_aa'])
        s['alt_aa'] = int(s['alt_span_max_aa'])
        s['either_aa'] = max(s['ref_aa'], s['alt_aa'])
    return sites


def step_A1(a, G, sites, W, out):
    rng = np.random.default_rng(a.seed)
    N = a.nperm
    ncls = len(CLASS_NAMES)
    # per-site null class distribution (reference allele)
    nullc = np.zeros((len(sites), ncls))
    nullcls = []
    for j, s in enumerate(sites):
        g = G[s['genome_id']]
        aa, _, _ = draw_aa(g, (s['type'], s['start'], s['end']), rng, N)
        c = np.digitize(aa, CLASS_EDGES)
        nullcls.append(c.astype(np.int8))
        nullc[j] = np.bincount(c, minlength=ncls) / N
    nullcls = np.array(nullcls)  # sites x N
    # class bp shares per genome
    share_rows, cls_bp = [], {}
    for gid, g in G.items():
        c = np.digitize(g.cov[1:g.L + 1], CLASS_EDGES)
        bp = np.bincount(c, minlength=ncls)
        cls_bp[gid] = bp
        for k in range(ncls):
            share_rows.append(dict(genome=gid, cls=CLASS_NAMES[k], bp=int(bp[k]), share=bp[k] / g.L))
    write_tsv(os.path.join(W, 'A1_class_bp_shares.tsv'), share_rows)
    out['A1_shares'] = md([r for r in share_rows], ['genome', 'cls', 'bp', 'share'])
    # classified sites (source data)
    srows = []
    for s in sites:
        srows.append(dict(site_id=s['site_id'], genome_id=s['genome_id'], type=s['type'], mob_class=s['mob_class'],
                          start=s['start'], end=s['end'], event_bp=s['event_bp'], ref_aa=s['ref_aa'], alt_aa=s['alt_aa'],
                          ref_class=CLASS_NAMES[cls_of_aa(s['ref_aa'])], either_class=CLASS_NAMES[cls_of_aa(s['either_aa'])]))
    write_tsv(os.path.join(W, 'A1_sites_classified.tsv'), srows)

    groups = collections.OrderedDict()
    groups['all sites'] = list(range(len(sites)))
    for c in ['transposase_only', 'none', 'recombinase']:
        groups['class ' + c] = [j for j, s in enumerate(sites) if s['mob_class'] == c]
    rows, giant_rows = [], []
    for gname, idx in groups.items():
        if not idx:
            continue
        for call in ('ref', 'either'):
            obs_c = np.array([cls_of_aa(sites[j][call + '_aa']) for j in idx])
            # null counts per class per permutation
            nl = nullcls[idx]
            nullcount = np.stack([(nl == k).sum(axis=0) for k in range(ncls)])  # ncls x N
            gset = sorted({sites[j]['genome_id'] for j in idx})
            for k in range(ncls + 2):
                if k < ncls:
                    obs = int((obs_c == k).sum())
                    nc = nullcount[k]
                    label = CLASS_NAMES[k]
                else:
                    if k == ncls:  # all genic
                        obs = int((obs_c >= 1).sum())
                        nc = nullcount[1:].sum(axis=0)
                        label = 'any gene'
                    else:  # giant >= 2000
                        obs = int((obs_c >= 4).sum())
                        nc = nullcount[4:].sum(axis=0)
                        label = 'gene >= 2000 (giant)'
                exp = float(nc.mean())
                lo, hi = pois_ci(obs)
                # sites per Mb of the class's bp, pooled over the genomes of the group (observed / sum of class bp of genomes
                # weighted by the genomes' site count = per-bp density)
                if k < ncls:
                    bpsum = sum(cls_bp[gg][k] for gg in gset)
                elif k == ncls:
                    bpsum = sum(cls_bp[gg][1:].sum() for gg in gset)
                else:
                    bpsum = sum(cls_bp[gg][4:].sum() for gg in gset)
                ng = collections.Counter(sites[j]['genome_id'] for j in idx)
                # per-genome density x genome share weights: pooled density = sum_g obs_g / sum_g bp_g, with sites weighted by
                # the genome's n sites so genomes with more sites count more
                dens_den = 0.0
                for gg in gset:
                    bp = (cls_bp[gg][k] if k < ncls else (cls_bp[gg][1:].sum() if k == ncls else cls_bp[gg][4:].sum()))
                    dens_den += bp / G[gg].L * ng[gg]  # expected sites per (site-weighted) unit genome
                rows.append(dict(group=gname, call=call, n_sites=len(idx), cls=label, observed=obs, expected_perm=round(exp, 2),
                                 obs_over_exp=round(obs / exp, 3) if exp else float('nan'),
                                 ci95_ratio='%.2f-%.2f' % (lo / exp, hi / exp) if exp else '',
                                 sites_per_Mb_class=round(obs / (bpsum / 1e6), 2) if bpsum else float('nan'),
                                 class_bp_Mb=round(bpsum / 1e6, 3),
                                 perm_p_le='%.3g' % ((1 + int((nc <= obs).sum())) / (1 + N)),
                                 perm_p_ge='%.3g' % ((1 + int((nc >= obs).sum())) / (1 + N))))
            # giant vs other genes conditional on the site being genic
            gen_obs = (obs_c >= 1)
            n_gen = int(gen_obs.sum())
            n_giant = int((obs_c >= 4).sum())
            ps = []
            for jj, j in enumerate(idx):
                if gen_obs[jj]:
                    pg = (nullcls[j] >= 1).mean()
                    ps.append(((nullcls[j] >= 4).mean() / pg) if pg > 0 else 0.0)
            giant_rows.append(dict(group=gname, call=call, n_sites=len(idx), genic_sites=n_gen,
                                   giant_among_genic=n_giant, expected_giant_given_genic=round(sum(ps), 2),
                                   expected_share=round(float(np.mean(ps)), 4) if ps else float('nan'),
                                   p_le='%.3g' % pbin_pvalue(ps, n_giant, True) if ps else '',
                                   p_ge='%.3g' % pbin_pvalue(ps, n_giant) if ps else ''))
    write_tsv(os.path.join(W, 'A1_class_tests.tsv'), rows)
    write_tsv(os.path.join(W, 'A1_giant_given_genic.tsv'), giant_rows)
    out['A1_tests'] = md(rows, ['group', 'call', 'n_sites', 'cls', 'observed', 'expected_perm', 'obs_over_exp', 'ci95_ratio',
                                'sites_per_Mb_class', 'perm_p_le', 'perm_p_ge'])
    out['A1_giant'] = md(giant_rows)
    return rows, giant_rows


def step_A2(a, G, sites, W, out):
    rng = np.random.default_rng(a.seed + 1)
    N = a.nperm
    fna = read_fna(R + '/complete_indels_ge500bp.fna')
    recs = {r['record_uid']: r for r in tsv(os.path.join(a.prev, 'records.tsv'))}

    def site_gc(g, typ, s, e):
        if typ == 'INS':
            return gc_window(g, s - 49, s + 50)
        # DEL / REP: the 50 bp outside each end of the removed interval (the element itself is excluded)
        return np.nanmean([gc_window(g, s - 50, s - 1), gc_window(g, e + 1, e + 50)])

    groups = collections.OrderedDict()
    groups['all sites'] = list(range(len(sites)))
    groups['transposase_only'] = [j for j, s in enumerate(sites) if s['mob_class'] == 'transposase_only']
    groups['none (no mobility gene)'] = [j for j, s in enumerate(sites) if s['mob_class'] == 'none']
    groups['recombinase'] = [j for j, s in enumerate(sites) if s['mob_class'] == 'recombinase']
    groups['transposase_only, INS sites'] = [j for j, s in enumerate(sites) if s['mob_class'] == 'transposase_only' and s['type'] == 'INS']
    groups['transposase_only, DEL/REP sites'] = [j for j, s in enumerate(sites) if s['mob_class'] == 'transposase_only' and s['type'] != 'INS']
    obs = np.array([site_gc(G[s['genome_id']], s['type'], s['start'], s['end']) for s in sites])
    nullg = np.zeros((len(sites), N))
    for j, s in enumerate(sites):
        g = G[s['genome_id']]
        _, p, ln = draw_aa(g, (s['type'], s['start'], s['end']), rng, N)
        if s['type'] == 'INS':
            ws = [(p - 49, p + 50)]
        else:
            ws = [(p - 50, p - 1), (p + ln + 1, p + ln + 50)]
        vals = []
        for lo, hi in ws:
            lo, hi = np.clip(lo, 1, g.L), np.clip(hi, 1, g.L)
            n = g.ok_cum[hi] - g.ok_cum[lo - 1]
            vals.append((g.gc_cum[hi] - g.gc_cum[lo - 1]) / np.maximum(n, 1))
        nullg[j] = np.mean(vals, axis=0)
    rows = []
    for gname, idx in groups.items():
        if not idx:
            continue
        o = float(np.nanmean(obs[idx]))
        nm = np.nanmean(nullg[idx], axis=0)
        gg = np.mean([G[sites[j]['genome_id']].gc_cum[-1] / G[sites[j]['genome_id']].ok_cum[-1] for j in idx])
        rows.append(dict(group=gname, n_sites=len(idx), gc_sites=o, gc_random_mean=float(nm.mean()),
                         gc_random_sd=float(nm.std()), delta=o - float(nm.mean()), genome_gc_mean=float(gg),
                         p_lower='%.3g' % ((1 + int((nm <= o).sum())) / (1 + N)),
                         p_upper='%.3g' % ((1 + int((nm >= o).sum())) / (1 + N))))
    write_tsv(os.path.join(W, 'A2_gc_sites.tsv'), rows)
    out['A2_gc'] = md(rows)
    write_tsv(os.path.join(W, 'A2_gc_per_site.tsv'), [dict(site_id=s['site_id'], genome_id=s['genome_id'], mob_class=s['mob_class'],
                                                         gc_pm50=obs[j]) for j, s in enumerate(sites)])
    # GC of giant genes vs rest
    comp = []
    tot = collections.defaultdict(lambda: [0, 0])
    for gid, g in G.items():
        c = g.cov[1:g.L + 1]
        cd = g.code[1:g.L + 1]
        gcm = (cd == 1) | (cd == 2)
        okm = cd < 4
        parts = collections.OrderedDict([('genome', np.ones(g.L, bool)), ('giant >=2000 aa', c >= GIANT),
                                         ('giant >=10000 aa', c >= 10000), ('other genes (<2000 aa)', (c > 0) & (c < GIANT)),
                                         ('intergenic', c == 0)])
        row = dict(genome=gid)
        for k, m in parts.items():
            n = int((okm & m).sum())
            row['GC ' + k] = float((gcm & m).sum() / n) if n else float('nan')
            row['bp ' + k] = int(m.sum())
            tot[k][0] += int((gcm & m).sum())
            tot[k][1] += n
        comp.append(row)
    pooled = dict(genome='pooled (7 genomes)')
    for k, (x, n) in tot.items():
        pooled['GC ' + k] = x / n if n else float('nan')
        pooled['bp ' + k] = n
    comp.append(pooled)
    write_tsv(os.path.join(W, 'A2_gc_gene_classes.tsv'), comp)
    out['A2_gene_gc'] = md(comp, ['genome'] + [c for c in comp[0] if c.startswith('GC ')])

    # base composition around the cut, transposase-only sites (strand collapsed)
    off = list(range(-9, 11))
    cnt = np.zeros((len(off), 4))
    ns = 0
    for s in sites:
        if s['mob_class'] != 'transposase_only':
            continue
        g = G[s['genome_id']]
        cut = s['start'] if s['type'] == 'INS' else s['start'] - 1  # cut lies between cut and cut+1
        if cut - 9 < 1 or cut + 10 > g.L:
            continue
        w = g.seq[cut - 10:cut + 10]
        if 'N' in w:
            continue
        for strand in (w, revcomp(w)):
            for i, ch in enumerate(strand):
                cnt[i, 'ACGT'.index(ch)] += 1
        ns += 1
    allcnt = np.zeros(4)
    for g in G.values():
        allcnt += np.bincount(g.code[1:g.L + 1][g.code[1:g.L + 1] < 4], minlength=4)
    bgat = (allcnt[0] + allcnt[3]) / allcnt.sum()
    prow = []
    for i, o in enumerate(off):
        f = cnt[i] / cnt[i].sum()
        prow.append(dict(offset=o, n_sites=ns, A=f[0], C=f[1], G=f[2], T=f[3], AT=f[0] + f[3], genome_AT=bgat))
    write_tsv(os.path.join(W, 'A2_cut_composition.tsv'), prow)
    out['A2_comp'] = md(prow)

    # TSD: INS = suffix of the event equals the reference before the site (or prefix equals the reference after);
    # DEL = direct repeat at the two ends of the removed segment. Control: same events at random positions.
    tsd_rows = []
    ctrl = collections.defaultdict(list)
    obsd = collections.defaultdict(list)

    def kmatch_ins(ev, g, s):
        k1 = 0
        while k1 < 20 and k1 < len(ev) and s - k1 >= 1 and ev[-1 - k1] == g.seq[s - 1 - k1]:
            k1 += 1
        k2 = 0
        while k2 < 20 and k2 < len(ev) and s + 1 + k2 <= g.L and ev[k2] == g.seq[s + k2]:
            k2 += 1
        return max(k1, k2), (k1, k2)

    def kmatch_del(g, s, e):
        # longest k with seq[s..s+k-1] == seq[e-k+1..e]
        best = 0
        for kk in range(1, 21):
            if g.seq[s - 1:s - 1 + kk] == g.seq[e - kk:e]:
                best = kk
        return best

    for r in recs.values():
        if r['mob_class'] != 'transposase_only' or r['type'] not in ('INS', 'DEL'):
            continue
        g = G[r['genome_id']]
        st, en = int(r['start']), int(r['end'])
        if r['type'] == 'INS':
            ev = fna[r['record_uid']]
            k, (k1, k2) = kmatch_ins(ev, g, st)
            tsd_rows.append(dict(record=r['record_uid'], type='INS', len=len(ev), tsd_k=k, tsd_seq=(ev[-k:] if k1 >= k2 else ev[:k]) if k else '', k_suffix=k1, k_prefix=k2))
            obsd['INS'].append(k)
            for _ in range(a.nctrl):
                p = int(rng.integers(30, g.L - 30))
                ctrl['INS'].append(kmatch_ins(ev, g, p)[0])
        else:
            k = kmatch_del(g, st, en)
            tsd_rows.append(dict(record=r['record_uid'], type='DEL', len=en - st + 1, tsd_k=k, tsd_seq=g.seq[st - 1:st - 1 + k] if k else '', k_suffix='', k_prefix=''))
            obsd['DEL'].append(k)
            ln = en - st
            for _ in range(a.nctrl):
                p = int(rng.integers(1, g.L - ln))
                ctrl['DEL'].append(kmatch_del(g, p, p + ln))
    write_tsv(os.path.join(W, 'A2_tsd_per_record.tsv'), tsd_rows)
    trows = []
    for ty in ('INS', 'DEL'):
        o, c = np.array(obsd[ty]), np.array(ctrl[ty])
        if not len(o):
            continue
        row = dict(type=ty, n_records=len(o))
        for t in (2, 3, 4, 5, 6, 8):
            row['obs share k>=%d' % t] = float((o >= t).mean())
            row['ctrl share k>=%d' % t] = float((c >= t).mean())
        row['obs mode k'] = int(np.bincount(o).argmax())
        row['ctrl mode k'] = int(np.bincount(c).argmax())
        trows.append(row)
    write_tsv(os.path.join(W, 'A2_tsd_summary.tsv'), trows)
    out['A2_tsd'] = md(trows)
    kd = collections.Counter()
    for r in tsd_rows:
        kd[(r['type'], r['tsd_k'])] += 1
    # junction microhomology (VCF HOMLEN) of DEL records: transposase-only (the TSD of a removed IS) against the other classes
    hom = collections.defaultdict(list)
    for gid, g in G.items():
        for l in open(os.path.join(R, g.row['vcf'])):
            if l.startswith('#'):
                continue
            f = l.split('\t')
            info = dict(x.split('=', 1) for x in f[7].split(';') if '=' in x)
            if info.get('SVTYPE') == 'DEL' and 'HOMLEN' in info:
                r = recs.get(gid + '|' + f[2])
                if r and r['type'] == 'DEL':
                    hom[r['mob_class']].append(int(info['HOMLEN']))
    hrows = []
    for c, v in sorted(hom.items()):
        v = np.array(v)
        hrows.append(dict(mob_class=c, n_DEL=len(v), median_HOMLEN=float(np.median(v)), share_ge3=float((v >= 3).mean()),
                          share_ge5=float((v >= 5).mean()), share_ge8=float((v >= 8).mean()), counts=';'.join('%d:%d' % (k, n) for k, n in sorted(collections.Counter(v.tolist()).items()))))
    write_tsv(os.path.join(W, 'A2_del_homlen.tsv'), hrows)
    out['A2_homlen'] = md(hrows)
    out['A2_tsd_dist'] = md([dict(type=t, k=k, n=n) for (t, k), n in sorted(kd.items())])


# ------------------------------------------------------------------ A3
def step_A3(a, G, sites, W, out):
    import mappy, pyrodigal
    fna = read_fna(R + '/complete_indels_ge500bp.fna')
    recs = tsv(os.path.join(a.prev, 'records.tsv'))
    seqs = []
    for r in recs:
        if r['mob_class'] == 'transposase_only' and r['type'] in ('INS', 'DEL'):
            sq = fna.get(r['record_uid'])
            if sq and 500 <= len(sq) <= a.max_is:
                seqs.append((r['record_uid'], sq))
    seqs.sort(key=lambda x: -len(x[1]))
    cdir = os.path.join(W, 'tmp')
    os.makedirs(cdir, exist_ok=True)

    def cover_frac(qlen, hits, ident):
        iv = sorted((h.q_st, h.q_en) for h in hits if h.mlen / h.blen >= ident)
        return union_bp([(s + 1, e) for s, e in iv]) / qlen if iv else 0.0

    reps = []  # (uid, seq)
    members = collections.defaultdict(list)
    for uid, sq in seqs:
        placed = False
        if reps:
            tmp = os.path.join(cdir, 'reps.fa')
            with open(tmp, 'w') as f:
                for u, s2 in reps:
                    f.write('>%s\n%s\n' % (u, s2))
            al = mappy.Aligner(tmp, preset='asm20', best_n=50)
            hits = list(al.map(sq))
            for rid, _ in reps:
                hh = [h for h in hits if h.ctg == rid]
                if hh and cover_frac(len(sq), hh, 0.90) >= 0.8:
                    members[rid].append(uid)
                    placed = True
                    break
        if not placed:
            reps.append((uid, sq))
            members[uid].append(uid)
    crow = [dict(rep=u, length=len(s), n_members=len(members[u]), members=','.join(members[u])) for u, s in reps]
    write_tsv(os.path.join(W, 'A3_is_clusters.tsv'), crow)
    out['A3_clusters'] = md([dict(rep=r['rep'], length=r['length'], n_members=r['n_members']) for r in crow])
    with open(os.path.join(W, 'A3_is_representatives.fa'), 'w') as f:
        for u, s2 in reps:
            f.write('>%s\n%s\n' % (u, s2))

    polym = collections.defaultdict(list)
    for r in recs:
        polym[r['genome_id']].append((r['type'], int(r['start']), int(r['end']), r['record_uid']))
    copies = []
    for gid, g in G.items():
        al = mappy.Aligner(g.fasta, preset='asm20', best_n=500)
        loci = []  # (start, end, rep, qcov, ident)
        for uid, sq in reps:
            hs = [h for h in al.map(sq) if h.mlen / h.blen >= 0.90]
            hs = sorted(hs, key=lambda h: (h.strand, h.r_st))
            cur = None
            groups = []
            for h in hs:
                if cur and h.strand == cur['strand'] and h.r_st - cur['end'] <= 300:
                    cur['end'] = max(cur['end'], h.r_en)
                    cur['q'].append((h.q_st, h.q_en))
                    cur['m'] += h.mlen
                    cur['b'] += h.blen
                else:
                    if cur:
                        groups.append(cur)
                    cur = dict(strand=h.strand, start=h.r_st, end=h.r_en, q=[(h.q_st, h.q_en)], m=h.mlen, b=h.blen)
            if cur:
                groups.append(cur)
            for c in groups:
                qc = union_bp([(s + 1, e) for s, e in c['q']]) / len(sq)
                if qc >= 0.8:
                    loci.append((c['start'] + 1, c['end'], uid, qc, c['m'] / c['b']))
        loci.sort()
        merged = []
        for l in loci:
            if merged and l[0] <= merged[-1]['end']:
                merged[-1]['end'] = max(merged[-1]['end'], l[1])
                merged[-1]['reps'].add(l[2])
                merged[-1]['id'] = max(merged[-1]['id'], l[4])
            else:
                merged.append(dict(start=l[0], end=l[1], reps={l[2]}, id=l[4], qcov=l[3]))
        gf = pyrodigal.GeneFinder(meta=False)
        gf.train(g.seq.encode())
        for m in merged:
            s, e = m['start'], m['end']
            ln = e - s + 1
            cc = g.cov[s:e + 1]
            overl = [x for x in g.genes if x['start'] <= e and x['end'] >= s]
            own = [x for x in overl if (min(x['end'], e) - max(x['start'], s) + 1) >= 0.7 * (x['end'] - x['start'] + 1)]
            host = [x for x in overl if x not in own and (min(x['end'], e) - max(x['start'], s) + 1) >= 30]
            left = [x for x in g.genes if x['start'] <= s - 1 and x['end'] >= s - 30]
            right = [x for x in g.genes if x['start'] <= e + 30 and x['end'] >= e + 1]
            la, ra = max([x['aa'] for x in left], default=0), max([x['aa'] for x in right], default=0)
            fl = 60000
            L0, R0 = g.seq[max(0, s - 1 - fl):s - 1], g.seq[e:e + fl]
            cut = L0 + R0
            F = len(L0)
            span_aa = 0
            if F > 0 and len(R0) > 0:
                for x in gf.find_genes(cut.encode()):
                    if x.begin <= F and x.end >= F + 1:
                        span_aa = max(span_aa, len(x.translate().rstrip('*')))
            polyrec = [u for (t, a1, b1, u) in polym[gid] if (t == 'INS' and s - 30 <= a1 <= e + 30) or
                       (t != 'INS' and min(e, b1) - max(s, a1) + 1 >= 0.5 * min(ln, b1 - a1 + 1))]
            splits = span_aa >= 100 and span_aa >= max(la, ra) + 30
            copies.append(dict(genome=gid, start=s, end=e, length=ln, identity=round(m['id'], 3), reps=','.join(sorted(m['reps'])),
                               own_genes=len(own), host_genes_overlapping=len(host),
                               ref_max_aa_over_copy=int(cc.max()) if len(cc) else 0, left_gene_aa=la, right_gene_aa=ra,
                               joined_gene_aa=span_aa, splits_gene='yes' if splits else 'no',
                               joined_ge2000='yes' if span_aa >= GIANT else 'no',
                               ref_copy_in_giant='yes' if (len(cc) and cc.max() >= GIANT) else 'no',
                               polymorphic_record=','.join(polyrec) or '-'))
    write_tsv(os.path.join(W, 'A3_fixed_copies.tsv'), copies)
    # summary per genome and pooled
    srows = []
    for gid in list(G) + ['pooled']:
        cs = [c for c in copies if gid == 'pooled' or c['genome'] == gid]
        gg = [G[gid]] if gid != 'pooled' else list(G.values())
        gbp = sum(int((g.cov[1:g.L + 1] >= GIANT).sum()) for g in gg) / sum(g.L for g in gg)
        srows.append(dict(genome=gid, copies=len(cs), polymorphic=sum(1 for c in cs if c['polymorphic_record'] != '-'),
                          splits_gene=sum(1 for c in cs if c['splits_gene'] == 'yes'),
                          joined_ge2000=sum(1 for c in cs if c['joined_ge2000'] == 'yes'),
                          joined_ge1000=sum(1 for c in cs if c['joined_gene_aa'] >= 1000),
                          copy_overlaps_giant_ref=sum(1 for c in cs if c['ref_copy_in_giant'] == 'yes'),
                          giant_bp_share=round(gbp, 4),
                          expected_in_giant=round(gbp * len(cs), 2)))
    write_tsv(os.path.join(W, 'A3_fixed_copy_summary.tsv'), srows)
    out['A3_summary'] = md(srows)
    ps = []
    for c in copies:
        g = G[c['genome']]
        ps.append(float((g.cov[1:g.L + 1] >= GIANT).mean()))
    txt = []
    for label, sel in (('all copies', lambda c: True), ('copies without a polymorphic Finddel record', lambda c: c['polymorphic_record'] == '-')):
        cs = [(c, p) for c, p in zip(copies, ps) if sel(c)]
        pp = [p for _, p in cs]
        k_join = sum(1 for c, _ in cs if c['joined_ge2000'] == 'yes')
        k_ref = sum(1 for c, _ in cs if c['ref_copy_in_giant'] == 'yes')
        txt.append('%s: n=%d; joined gene >= 2000 aa: %d (expected %.2f, P(X<=k)=%.3g); copy overlapped by a >= 2000 aa reference gene: %d '
                   '(P(X<=k)=%.3g)' % (label, len(cs), k_join, sum(pp), pbin_pvalue(pp, k_join, True), k_ref, pbin_pvalue(pp, k_ref, True)))
    out['A3_test'] = '\n\n'.join(txt)
    out['A3_longest_joined'] = md(sorted(copies, key=lambda c: -c['joined_gene_aa'])[:10],
                                  ['genome', 'start', 'end', 'length', 'identity', 'left_gene_aa', 'right_gene_aa', 'joined_gene_aa',
                                   'splits_gene', 'polymorphic_record'])


# ------------------------------------------------------------------ B1
def step_B1(a, G, W, out):
    rows, algn = [], []
    pooled = collections.defaultdict(lambda: np.zeros(2))
    for gid, g in G.items():
        c = g.cov[1:g.L + 1]
        cls = {'giant >=2000': c >= GIANT, 'giant >=10000': c >= 10000, 'other genes': (c > 0) & (c < GIANT), 'intergenic': c == 0}
        # 31-mers
        k = 31
        code = g.code[1:g.L + 1].astype(np.uint64)
        n = g.L - k + 1
        f = np.zeros(n, dtype=np.uint64)
        rcv = np.zeros(n, dtype=np.uint64)
        bad = np.zeros(n, dtype=bool)
        for j in range(k):
            cj = code[j:j + n]
            bad |= cj > 3
            cj3 = np.minimum(cj, 3)
            f = (f << np.uint64(2)) | cj3
            rcv |= (np.uint64(3) - cj3) << np.uint64(2 * j)
        canon = np.minimum(f, rcv)
        u, inv, cnt = np.unique(canon[~bad], return_inverse=True, return_counts=True)
        nonuniq = np.zeros(n, dtype=bool)
        nonuniq[~bad] = cnt[inv] > 1
        center = np.arange(n) + k // 2
        # self-alignment
        paf = os.path.join(W, 'tmp', 'self_%s.paf' % gid)
        os.makedirs(os.path.dirname(paf), exist_ok=True)
        if a.force or not os.path.exists(paf):
            subprocess.run([a.minimap2, '-x', 'asm5', '-D', '-P', '-N', '500', '-p', '0.2', '-t', str(a.threads), g.fasta, g.fasta],
                           stdout=open(paf, 'w'), stderr=subprocess.DEVNULL, check=True)
        hits = []
        for l in open(paf):
            f2 = l.split('\t')
            qs, qe, ts, te = int(f2[2]) + 1, int(f2[3]), int(f2[7]) + 1, int(f2[8])
            idn = int(f2[9]) / int(f2[10])
            hits.append((qs, qe, ts, te, idn, f2[4]))
        giants = [x for x in g.genes if x['aa'] >= GIANT]
        gene_of = np.zeros(g.L + 2, dtype=np.int32)  # index+1 of the giant gene covering the position (longest wins)
        for i, x in sorted(enumerate(giants), key=lambda t: t[1]['aa']):
            gene_of[x['start']:x['end'] + 1] = i + 1
        masks = {}
        for idt in (0.95, 0.98):
            for mn in (500, 2000):
                cov = np.zeros(g.L + 3, dtype=np.int32)
                internal = np.zeros(g.L + 3, dtype=np.int32)
                for qs, qe, ts, te, idn, st in hits:
                    if idn < idt or (qe - qs + 1) < mn or (te - ts + 1) < mn:
                        continue
                    cov[qs] += 1
                    cov[qe + 1] -= 1
                    cov[ts] += 1
                    cov[te + 1] -= 1
                    gq, gt = gene_of[(qs + qe) // 2], gene_of[(ts + te) // 2]
                    if gq and gq == gt:
                        internal[qs] += 1
                        internal[qe + 1] -= 1
                        internal[ts] += 1
                        internal[te + 1] -= 1
                masks[idt, mn] = (np.cumsum(cov)[1:g.L + 1] > 0, np.cumsum(internal)[1:g.L + 1] > 0)
        for name, m in cls.items():
            tot = int(m.sum())
            if tot == 0:
                continue
            row = dict(genome=gid, region=name, bp=tot)
            mm = m[center]  # kmer start index -> class of center
            valid = mm & ~bad
            row['nonunique_31mer_share'] = float(nonuniq[valid].mean()) if valid.any() else float('nan')
            pooled[name, 'kmer'] += [int(nonuniq[valid].sum()), int(valid.sum())]
            for (idt, mn), (cv, itn) in masks.items():
                row['cov_id%d_len%d' % (idt * 100, mn)] = float(cv[m].mean())
                if name.startswith('giant'):
                    row['internal_id%d_len%d' % (idt * 100, mn)] = float(itn[m].mean())
                pooled[name, (idt, mn)] += [int(cv[m].sum()), tot]
                if name.startswith('giant'):
                    pooled[name, (idt, mn, 'int')] += [int(itn[m].sum()), tot]
            rows.append(row)
        for x in giants:
            sl = slice(x['start'] - 1, x['end'])
            r2 = dict(genome=gid, gene=x['gid'], start=x['start'], end=x['end'], aa=x['aa'])
            for (idt, mn), (cv, itn) in masks.items():
                r2['cov_id%d_len%d' % (idt * 100, mn)] = float(cv[sl].mean())
                r2['internal_id%d_len%d' % (idt * 100, mn)] = float(itn[sl].mean())
            vm = ~bad
            seg = nonuniq[max(0, x['start'] - 1):max(0, x['end'] - k + 1)]
            r2['nonunique_31mer_share'] = float(seg.mean()) if len(seg) else float('nan')
            algn.append(r2)
    write_tsv(os.path.join(W, 'B1_repeat_by_region.tsv'), rows)
    write_tsv(os.path.join(W, 'B1_repeat_per_giant_gene.tsv'), algn)
    prow = []
    for name in ('giant >=2000', 'giant >=10000', 'other genes', 'intergenic'):
        r = dict(region=name, nonunique_31mer_share=pooled[name, 'kmer'][0] / pooled[name, 'kmer'][1])
        for idt in (0.95, 0.98):
            for mn in (500, 2000):
                x = pooled[name, (idt, mn)]
                r['cov_id%d_len%d' % (idt * 100, mn)] = x[0] / x[1]
                if name.startswith('giant'):
                    y = pooled[name, (idt, mn, 'int')]
                    r['internal_id%d_len%d' % (idt * 100, mn)] = y[0] / y[1]
        prow.append(r)
    write_tsv(os.path.join(W, 'B1_repeat_pooled.tsv'), prow)
    out['B1_pooled'] = md(prow)
    out['B1_genome'] = md(rows, ['genome', 'region', 'bp', 'nonunique_31mer_share', 'cov_id95_len500', 'cov_id98_len500',
                                 'cov_id95_len2000', 'cov_id98_len2000', 'internal_id95_len500', 'internal_id98_len2000'])
    out['B1_gene'] = md(sorted(algn, key=lambda r: -r['aa'])[:20],
                        ['genome', 'gene', 'aa', 'nonunique_31mer_share', 'cov_id95_len500', 'cov_id98_len500', 'cov_id95_len2000',
                         'internal_id95_len500', 'internal_id98_len500'])


# ------------------------------------------------------------------ B2 + B3 (BAM)
def scan_bam(args):
    gid, bam, L, cov, force, workdir = args
    import pysam
    pk = os.path.join(workdir, 'tmp', 'bamscan_%s.pkl' % gid)
    if not force and os.path.exists(pk):
        return pickle.load(open(pk, 'rb'))
    nw = L // 1000
    z = lambda: np.zeros(nw)
    bp, bp20, bp0, idw, nread, nclip_any = z(), z(), z(), z(), z(), z()
    nclip_ev, nindel_ev, nins_ev, ndel_ev = z(), z(), z(), z()
    clips = []  # (side 'L'/'R', pos, read, length)
    n_reads = 0
    bf = pysam.AlignmentFile(bam, 'rb')
    for rd in bf.fetch(until_eof=True):
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
            continue
        n_reads += 1
        s, e = rd.reference_start + 1, rd.reference_end
        ct = rd.cigartuples
        nm = rd.get_tag('NM') if rd.has_tag('NM') else 0
        longindel, cols, clip_any = 0, 0, False
        events = []  # (kind, pos)
        pos = s
        for op, ln in ct:
            if op in (0, 7, 8):
                cols += ln
                pos += ln
            elif op == 1:
                if ln >= 50:
                    longindel += ln
                    events.append(('I', pos - 1))
                else:
                    cols += ln
            elif op == 2:
                if ln >= 50:
                    longindel += ln
                    events.append(('D', pos))
                else:
                    cols += ln
                pos += ln
        idn = 1 - (nm - longindel) / cols if cols else 0.0
        if ct[0][0] == 4 and ct[0][1] >= 200:
            clips.append(('L', s, rd.query_name, ct[0][1]))
            events.append(('C', s))
            clip_any = True
        if ct[-1][0] == 4 and ct[-1][1] >= 200:
            clips.append(('R', e, rd.query_name, ct[-1][1]))
            events.append(('C', e))
            clip_any = True
        w0, w1 = (s - 1) // 1000, (e - 1) // 1000
        for w in range(w0, min(w1, nw - 1) + 1):
            ws, we = w * 1000 + 1, w * 1000 + 1000
            ov = min(e, we) - max(s, ws) + 1
            if ov <= 0:
                continue
            bp[w] += ov
            if rd.mapping_quality < 20:
                bp20[w] += ov
            if rd.mapping_quality == 0:
                bp0[w] += ov
            idw[w] += ov * idn
            nread[w] += 1
            if clip_any:
                nclip_any[w] += 1
        for kind, p in events:
            w = (p - 1) // 1000
            if 0 <= w < nw:
                if kind == 'C':
                    nclip_ev[w] += 1
                else:
                    nindel_ev[w] += 1
    res = dict(gid=gid, nw=nw, bp=bp, bp20=bp20, bp0=bp0, idw=idw, nread=nread, nclip_any=nclip_any, nclip_ev=nclip_ev,
               nindel_ev=nindel_ev, clips=clips, n_reads=n_reads)
    pickle.dump(res, open(pk, 'wb'))
    return res


def run_bam(a, G, W):
    from multiprocessing import Pool
    os.makedirs(os.path.join(W, 'tmp'), exist_ok=True)
    jobs = [(gid, g.bam, g.L, None, a.force, W) for gid, g in G.items()]
    with Pool(min(a.threads, len(jobs))) as p:
        return {r['gid']: r for r in p.map(scan_bam, jobs)}


def step_B2(a, G, scans, W, out):
    wrows = []
    for gid, g in G.items():
        sc = scans[gid]
        c = g.cov[1:g.L + 1]
        for w in range(sc['nw']):
            seg = c[w * 1000:(w + 1) * 1000]
            gf = float((seg >= GIANT).mean())
            g10 = float((seg >= 10000).mean())
            gene_f = float((seg > 0).mean())
            if gf >= 0.9:
                cl = 'giant >=2000'
            elif gf == 0 and gene_f >= 0.9:
                cl = 'other gene'
            elif gene_f == 0:
                cl = 'intergenic'
            else:
                cl = 'mixed'
            bp = sc['bp'][w]
            n = sc['nread'][w]
            wrows.append(dict(genome=gid, w_start=w * 1000 + 1, w_end=w * 1000 + 1000, region=cl, giant10k=int(g10 >= 0.9),
                              depth=bp / 1000, reads=int(n),
                              mapq_lt20_share=sc['bp20'][w] / bp if bp else float('nan'),
                              mapq0_share=sc['bp0'][w] / bp if bp else float('nan'),
                              identity=sc['idw'][w] / bp if bp else float('nan'),
                              clipped_read_share=sc['nclip_any'][w] / n if n else float('nan'),
                              clip_per_readkb=sc['nclip_ev'][w] / (bp / 1000) if bp else float('nan'),
                              indel50_per_readkb=sc['nindel_ev'][w] / (bp / 1000) if bp else float('nan')))
    write_tsv(os.path.join(W, 'B2_windows.tsv'), wrows)
    rows = []
    gmed = {gid: np.median([r['depth'] for r in wrows if r['genome'] == gid]) for gid in G}
    for gid in list(G) + ['pooled']:
        for reg in ('giant >=2000', 'giant >=10000', 'other gene', 'intergenic'):
            if reg == 'giant >=10000':
                ws = [r for r in wrows if (gid == 'pooled' or r['genome'] == gid) and r['giant10k']]
            else:
                ws = [r for r in wrows if (gid == 'pooled' or r['genome'] == gid) and r['region'] == reg]
            if not ws:
                continue
            bp = sum(r['depth'] * 1000 for r in ws)
            rd = sum(r['reads'] for r in ws)
            rows.append(dict(genome=gid, region=reg, windows=len(ws),
                             median_depth=float(np.median([r['depth'] for r in ws])),
                             rel_depth_to_genome_median=float(np.median([r['depth'] / gmed[r['genome']] for r in ws])),
                             mapq_lt20_share=sum(r['mapq_lt20_share'] * r['depth'] * 1000 for r in ws if r['depth'] > 0) / bp,
                             mapq0_share=sum(r['mapq0_share'] * r['depth'] * 1000 for r in ws if r['depth'] > 0) / bp,
                             identity_mean=sum(r['identity'] * r['depth'] * 1000 for r in ws if r['depth'] > 0) / bp,
                             clipped_read_share=sum(r['clipped_read_share'] * r['reads'] for r in ws if r['reads']) / rd,
                             clip200_per_readkb=sum(r['clip_per_readkb'] * r['depth'] for r in ws if r['depth'] > 0) / sum(r['depth'] for r in ws),
                             indel50_per_readkb=sum(r['indel50_per_readkb'] * r['depth'] for r in ws if r['depth'] > 0) / sum(r['depth'] for r in ws)))
    write_tsv(os.path.join(W, 'B2_summary.tsv'), rows)
    out['B2_pooled'] = md([r for r in rows if r['genome'] == 'pooled'])
    out['B2_genome'] = md([r for r in rows if r['genome'] != 'pooled' and r['region'] in ('giant >=2000', 'other gene')],
                          ['genome', 'region', 'windows', 'median_depth', 'rel_depth_to_genome_median', 'mapq_lt20_share', 'identity_mean',
                           'clipped_read_share', 'clip200_per_readkb', 'indel50_per_readkb'])
    # per-window tests giant vs other gene (pooled, depth-relative where relevant)
    trows = []
    for key in ('depth', 'mapq_lt20_share', 'identity', 'clipped_read_share', 'clip_per_readkb', 'indel50_per_readkb'):
        gx = [r[key] / (gmed[r['genome']] if key == 'depth' else 1) for r in wrows if r['region'] == 'giant >=2000' and not np.isnan(r[key])]
        ox = [r[key] / (gmed[r['genome']] if key == 'depth' else 1) for r in wrows if r['region'] == 'other gene' and not np.isnan(r[key])]
        trows.append(dict(metric=key, n_giant=len(gx), n_other=len(ox), median_giant=float(np.median(gx)), median_other=float(np.median(ox)),
                          mean_giant=float(np.mean(gx)), mean_other=float(np.mean(ox)), mannwhitney_p='%.3g' % mannwhitney_p(gx, ox)))
    write_tsv(os.path.join(W, 'B2_window_tests.tsv'), trows)
    out['B2_tests'] = md(trows)


def step_B3(a, G, scans, sites, W, out):
    # ---- records Finddel could not complete
    sec = tsv(os.path.join(a.prev, 'secondary_vcf_records.tsv'))
    comp = tsv(R + '/complete_indels_ge500bp.tsv')
    comp = [r for r in comp if r['tax_phylum'] == 'Omnitrophota']
    rows = []
    for r in sec:
        g = G[r['genome_id']]
        bps = [int(x) for x in r['breakpoints'].split('-')]
        if r['svtype'] == 'INS':
            aa = min(g.cov[bps[0]], g.cov[bps[0] + 1])
        else:
            aa = max(g.cov[b] for b in bps)
        unres = r['svtype'] == 'BND' or r['filter'] != 'PASS'
        rows.append(dict(genome=r['genome_id'], record=r['record_id'], svtype=r['svtype'], filter=r['filter'], breakpoints=r['breakpoints'],
                         n_bp=len(bps), aa=int(aa), giant=int(aa >= GIANT), group='unresolved' if unres else 'resolved_short_or_other'))
    for r in comp:
        if r['filter'] != 'PASS':
            g = G[r['genome_id']]
            s, e = int(r['start']), int(r['end'])
            aa = min(g.cov[s], g.cov[s + 1]) if r['type'] == 'INS' else max(g.cov[s], g.cov[e])
            rows.append(dict(genome=r['genome_id'], record=r['record_id'], svtype=r['type'], filter=r['filter'], breakpoints=str(s) if r['type'] == 'INS' else '%d-%d' % (s, e),
                             n_bp=1 if r['type'] == 'INS' else 2, aa=int(aa), giant=int(aa >= GIANT), group='unresolved'))
    write_tsv(os.path.join(W, 'B3_unresolved_records.tsv'), rows)
    trs = []
    defs = collections.OrderedDict([('all unresolved (BND + non-PASS)', lambda r: r['group'] == 'unresolved'),
                                    ('BND only', lambda r: r['svtype'] == 'BND'),
                                    ('non-PASS INS/REP/DEL (LOWER_BOUND, REFINE_INCONSISTENT, WEAK_CLOSURE)', lambda r: r['svtype'] != 'BND' and r['group'] == 'unresolved'),
                                    ('resolved PASS short DEL/INS/REP/INV (< 500 bp)', lambda r: r['group'] != 'unresolved')])
    for name, f in defs.items():
        rs = [r for r in rows if f(r)]
        if not rs:
            continue
        ps = []
        for r in rs:
            p = float((G[r['genome']].cov[1:G[r['genome']].L + 1] >= GIANT).mean())
            ps.append(1 - (1 - p) ** 2 if r['n_bp'] == 2 else p)
        k = sum(r['giant'] for r in rs)
        trs.append(dict(group=name, n=len(rs), in_giant=k, expected=round(sum(ps), 2), share=round(k / len(rs), 4),
                        bp_share=round(float(np.mean(ps)), 4), p_le='%.3g' % pbin_pvalue(ps, k, True), p_ge='%.3g' % pbin_pvalue(ps, k)))
    write_tsv(os.path.join(W, 'B3_unresolved_tests.tsv'), trs)
    out['B3_unres'] = md(trs)
    # ---- raw clip clusters
    vcfpos = collections.defaultdict(list)
    for r in sec:
        for b in r['breakpoints'].split('-'):
            vcfpos[r['genome_id']].append(int(b))
    compos = collections.defaultdict(list)
    for r in comp:
        compos[r['genome_id']].append(int(r['start']))
        if r['type'] != 'INS':
            compos[r['genome_id']].append(int(r['end']))
    allvcf = collections.defaultdict(list)
    for gid in G:
        allvcf[gid] = vcfpos[gid] + compos[gid]
    crow = []
    for gid, g in G.items():
        ev = sorted((side, pos, rn) for side, pos, rn, ln in scans[gid]['clips'])
        for side in ('L', 'R'):
            es = sorted((p, rn) for sd, p, rn in ev if sd == side)
            i = 0
            while i < len(es):
                j = i
                while j + 1 < len(es) and es[j + 1][0] - es[i][0] <= 10:
                    j += 1
                grp = es[i:j + 1]
                nreads = len({rn for _, rn in grp})
                if nreads >= 2:
                    pos = int(np.median([p for p, _ in grp]))
                    near_c = any(abs(pos - x) <= 50 for x in compos[gid])
                    near_a = any(abs(pos - x) <= 50 for x in allvcf[gid])
                    crow.append(dict(genome=gid, side=side, pos=pos, n_reads=nreads, aa=int(g.cov[min(max(pos, 1), g.L)]),
                                     near_complete_record=int(near_c), near_any_vcf_record=int(near_a)))
                i = j + 1
    write_tsv(os.path.join(W, 'B3_clip_clusters.tsv'), crow)
    totbp_g = sum(int((g.cov[1:g.L + 1] >= GIANT).sum()) for g in G.values())
    totbp_o = sum(g.L for g in G.values()) - totbp_g
    drows = []
    for mn in (2, 3, 5):
        for filt, key in (('no complete record within 50 bp', 'near_complete_record'), ('no VCF record at all within 50 bp', 'near_any_vcf_record'),
                          ('all clusters', None)):
            cs = [c for c in crow if c['n_reads'] >= mn and (key is None or not c[key])]
            kg = sum(1 for c in cs if c['aa'] >= GIANT)
            ko = len(cs) - kg
            ps = [float((G[c['genome']].cov[1:G[c['genome']].L + 1] >= GIANT).mean()) for c in cs]
            drows.append(dict(min_reads=mn, filter=filt, clusters=len(cs), in_giant=kg, outside=ko,
                              per_kb_giant=kg / (totbp_g / 1000), per_kb_outside=ko / (totbp_o / 1000),
                              ratio=(kg / totbp_g) / (ko / totbp_o) if ko else float('nan'), expected_in_giant=round(sum(ps), 2),
                              p_le='%.3g' % pbin_pvalue(ps, kg, True), p_ge='%.3g' % pbin_pvalue(ps, kg)))
    write_tsv(os.path.join(W, 'B3_clip_cluster_summary.tsv'), drows)
    out['B3_clips'] = md(drows)
    pg = []
    for gid, g in G.items():
        gb = int((g.cov[1:g.L + 1] >= GIANT).sum())
        for mn in (2,):
            cs = [c for c in crow if c['genome'] == gid and c['n_reads'] >= mn and not c['near_complete_record']]
            kg = sum(1 for c in cs if c['aa'] >= GIANT)
            ko = len(cs) - kg
            pg.append(dict(genome=gid, giant_kb=gb / 1000, other_kb=(g.L - gb) / 1000, clusters_giant=kg, clusters_outside=ko,
                           per_kb_giant=kg / (gb / 1000) if gb else float('nan'), per_kb_outside=ko / ((g.L - gb) / 1000)))
    write_tsv(os.path.join(W, 'B3_clip_cluster_per_genome.tsv'), pg)
    out['B3_clips_genome'] = md(pg)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--workdir', default='/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20_detectability_real')
    ap.add_argument('--prev', default=PREV)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--nperm', type=int, default=10000)
    ap.add_argument('--nctrl', type=int, default=200, help='random placements per event for the TSD control')
    ap.add_argument('--max-is', type=int, default=6000, help='longest event (bp) used as an IS query; longer transposase-only events are composite islands')
    ap.add_argument('--steps', default='A1,A2,A3,B1,B2,B3')
    ap.add_argument('--force', action='store_true', help='recompute cached BAM scans / self alignments')
    ap.add_argument('--minimap2', default='/home/shuaiw/miniconda3/envs/finddel/bin/minimap2')
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    W = a.workdir
    os.makedirs(W, exist_ok=True)
    steps = set(a.steps.split(','))
    G = load_genomes(a)
    sites = load_sites(a)
    out = collections.OrderedDict()
    if 'A1' in steps:
        step_A1(a, G, sites, W, out)
    if 'A2' in steps:
        step_A2(a, G, sites, W, out)
    if 'A3' in steps:
        step_A3(a, G, sites, W, out)
    if 'B1' in steps:
        step_B1(a, G, W, out)
    scans = None
    if steps & {'B2', 'B3'}:
        scans = run_bam(a, G, W)
    if 'B2' in steps:
        step_B2(a, G, scans, W, out)
    if 'B3' in steps:
        step_B3(a, G, scans, sites, W, out)
    with open(os.path.join(W, 'report_tables.md'), 'w') as f:
        for k, v in out.items():
            f.write('## %s\n\n%s\n\n' % (k, v))
    print('done', ','.join(sorted(steps)), file=sys.stderr)


if __name__ == '__main__':
    main()
