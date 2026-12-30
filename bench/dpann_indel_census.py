#!/usr/bin/env python
"""Census of DPANN genomes and their complete InDels in a Finddel release, against the other host groups.

Read-only: reads genomes.tsv, complete_indels_ge500bp.tsv, excluded.tsv, genomes_not_included.tsv of the release
directory and writes TSV tables. Density = rows of the release table (complete INS/DEL/REP, 500 bp-100 kb, any
FILTER but LOWER_BOUND) per Mb, per genome; a genome without a row counts as 0. Depth is used only as a covariate
of detection power, never as evidence for an InDel.
"""
import argparse, os, re
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

DPANN_RE = re.compile(r'Nanoarch|Micrarch|Aenigmatarch|Woesearch|Pacearch|Diapherot|Iainarch|Altiarch|Huberarch|'
                      r'Nanohal|Undinarch|Nanobdell|B1Sed10-29|Parvarch|Mamarch|Aenigmarch', re.I)
SIZE_BINS = [(500, 1000, '500bp-1kb'), (1000, 5000, '1-5kb'), (5000, 10000, '5-10kb'),
             (10000, 50000, '10-50kb'), (50000, 1e9, '>=50kb')]
DEPTH_BINS = [(0, 10, '<10x'), (10, 20, '10-20x'), (20, 40, '20-40x'), (40, 1e9, '>=40x')]


def binlab(x, bins):
    for lo, hi, lab in bins:
        if lo <= x < hi:
            return lab
    return 'NA'


def summ(d, key):
    """Per-group summary of per-genome density."""
    rows = []
    for k, s in d.groupby(key, dropna=False):
        q = s.per_mb.quantile([.25, .75])
        rows.append(dict(group=k, genomes=len(s), samples=s['sample'].nunique(), mb=s.mb.sum(), indels=s.n.sum(),
                         pct_genomes_with=100 * (s.n > 0).mean(), median_per_mb=s.per_mb.median(),
                         mean_per_mb=s.per_mb.mean(), q25=q[.25], q75=q[.75], pooled_per_mb=s.n.sum() / s.mb.sum(),
                         median_depth=s.depth_used.median(), min_depth=s.depth_used.min(), max_depth=s.depth_used.max()))
    return pd.DataFrame(rows)


def mwu(a, b):
    if len(a) < 3 or len(b) < 3:
        return np.nan
    return mannwhitneyu(a, b, alternative='two-sided').pvalue


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('release')
    ap.add_argument('--out', default='/groups/banfield/projects/multienv/findel/ladder/reports/dpann_2026-11-16/census')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    R = a.release
    g = pd.read_csv(f'{R}/genomes.tsv', sep='\t')
    t = pd.read_csv(f'{R}/complete_indels_ge500bp.tsv', sep='\t', low_memory=False)
    ex = pd.read_csv(f'{R}/excluded.tsv', sep='\t')
    ni = pd.read_csv(f'{R}/genomes_not_included.tsv', sep='\t')
    w = lambda df, n: df.to_csv(f'{a.out}/{n}.tsv', sep='\t', index=False)

    # taxonomy cross-check: DPANN phylum names vs host_group
    g['phylum_is_dpann'] = g.tax_phylum.fillna('').str.contains(DPANN_RE) | g.taxonomy.fillna('').str.contains(DPANN_RE)
    chk = g.groupby(['host_group', 'phylum_is_dpann']).size().rename('genomes').reset_index()
    w(chk, '00_taxonomy_check_hostgroup_vs_phylum')
    mis = g[(g.host_group == 'DPANN') != g.phylum_is_dpann][['dataset', 'sample', 'genome_id', 'host_group', 'tax_phylum']]
    w(mis, '00_taxonomy_mismatch_genomes')
    ph = g[g.host_group == 'DPANN'].groupby(['tax_domain', 'tax_phylum'], dropna=False).size().rename('genomes').reset_index()
    w(ph, '00_dpann_phyla')
    print('taxonomy mismatches:', len(mis))

    g['mb'] = g.genome_length / 1e6
    g['n'] = g.n_in_table
    g['per_mb'] = g.n / g.mb
    g['depth_bin'] = g.depth_used.apply(lambda x: binlab(x, DEPTH_BINS))
    d = g[g.host_group == 'DPANN'].copy()
    for c in ['tax_class', 'tax_order']:
        d[c] = d[c].fillna('(unassigned)').replace('', '(unassigned)')
    # ---- Q1
    w(d, '01_dpann_genomes')
    rows = []
    for key in ['dataset', 'habitat', 'sample', 'tax_phylum', 'tax_class', 'tax_order']:
        s = d.groupby(key, dropna=False).agg(genomes=('genome_id', 'size'), with_indel=('n', lambda x: (x > 0).sum()),
                                             indels=('n', 'sum'), median_len=('genome_length', 'median'),
                                             median_depth=('depth_used', 'median')).reset_index()
        s.insert(0, 'by', key); s = s.rename(columns={key: 'group'}); rows.append(s)
    w(pd.concat(rows), '01_dpann_genome_counts')
    dist = pd.DataFrame({'stat': ['median', 'min', 'max', 'q25', 'q75']}).set_index('stat')
    for c in ['genome_length', 'depth_used', 'reads_used', 'n_vcf_records', 'n_in_table', 'n_excluded']:
        dist[c] = [d[c].median(), d[c].min(), d[c].max(), d[c].quantile(.25), d[c].quantile(.75)]
    w(dist.reset_index(), '01_dpann_distributions')
    w(ni[ni.genome_id.isin(d.genome_id) | ni.genome_id.str.contains('DPANN')], '01_dpann_not_included')
    print('DPANN in genomes_not_included (by genome_id match):', ni.genome_id.isin(d.genome_id).sum(),
          '; not_included rows', len(ni))
    # ---- Q2
    td = t[t.host_group == 'DPANN'].copy()
    exd = ex[ex.host_group == 'DPANN']
    td['size_bin'] = td.event_bp.apply(lambda x: binlab(x, SIZE_BINS))
    td['filt'] = np.where(td['filter'] == 'PASS', 'PASS', 'other')
    q2 = [dict(item='n_vcf_records', value=d.n_vcf_records.sum()), dict(item='table_rows', value=len(td)),
          dict(item='excluded_rows', value=len(exd)), dict(item='genomes_n_excluded_sum', value=d.n_excluded.sum())]
    w(pd.DataFrame(q2), '02_dpann_record_totals')
    w(exd.groupby('reason').size().rename('rows').reset_index(), '02_dpann_excluded_by_reason')
    w(td.groupby('type').size().rename('rows').reset_index(), '02_dpann_by_type')
    w(td.groupby('filter').size().rename('rows').reset_index(), '02_dpann_by_filter')
    w(pd.crosstab(td.size_bin, td.type).reindex([b[2] for b in SIZE_BINS]).fillna(0).astype(int).reset_index(),
      '02_dpann_by_size_bin_type')
    w(pd.crosstab(td.size_bin, td.filt).reindex([b[2] for b in SIZE_BINS]).fillna(0).astype(int).reset_index(),
      '02_dpann_by_size_bin_filter')
    w(td.groupby('sv_class', dropna=False).size().rename('rows').reset_index(), '02_dpann_by_sv_class')
    top = td.sort_values('event_bp', ascending=False).head(10)[
        ['genome_id', 'sample', 'habitat', 'tax_order', 'type', 'start', 'end', 'event_bp', 'filter', 'support', 'af',
         'read_identity_median', 'sv_class', 'record_uid']]
    w(top, '02_dpann_top10_longest')
    # all-group size/type for comparison
    t['size_bin'] = t.event_bp.apply(lambda x: binlab(x, SIZE_BINS))
    w(pd.crosstab(t.host_group, t.size_bin)[[b[2] for b in SIZE_BINS]].reset_index(), '02_size_bin_by_hostgroup')
    w(pd.crosstab(t.host_group, t.type).reset_index(), '02_type_by_hostgroup')
    w(pd.crosstab(t.host_group, t['filter'] == 'PASS').reset_index(), '02_pass_by_hostgroup')
    # ---- Q3
    s = g[g.host_group != 'virus']
    w(summ(s, 'host_group'), '03_density_by_hostgroup_all')
    sp = g.copy()
    pt = t[t['filter'] == 'PASS'].groupby('genome_id').size()
    sp['n'] = sp.genome_id.map(pt).fillna(0)
    sp['per_mb'] = sp.n / sp.mb
    w(summ(sp[sp.host_group != 'virus'], 'host_group'), '03_density_by_hostgroup_pass_only')
    hab = set(d.habitat); smp = set(d['sample'])
    sh = s[s.habitat.isin(hab)]; ss = s[s['sample'].isin(smp)]
    w(summ(sh, 'host_group'), '03_density_by_hostgroup_dpann_habitats')
    w(summ(ss, 'host_group'), '03_density_by_hostgroup_dpann_samples')
    w(summ(s, ['depth_bin', 'host_group']).sort_values(['group']), '03_density_by_depth_bin_x_hostgroup')
    w(summ(sh, ['depth_bin', 'host_group']), '03_density_by_depth_bin_x_hostgroup_dpann_habitats')
    # depth medians of habitat-restricted
    # Mann-Whitney
    rows = []
    def add(scope, df, other, dbin=None):
        x = df[df.host_group == 'DPANN'].per_mb; y = df[df.host_group == other].per_mb
        rows.append(dict(scope=scope, depth_bin=dbin or 'all', vs=other, n_dpann=len(x), n_other=len(y),
                         median_dpann=x.median() if len(x) else np.nan, median_other=y.median() if len(y) else np.nan,
                         mean_dpann=x.mean() if len(x) else np.nan, mean_other=y.mean() if len(y) else np.nan,
                         mwu_p=mwu(x, y)))
    for other in ['CPR', 'archaea (other)', 'bacteria (other)']:
        add('all genomes', s, other); add('dpann habitats', sh, other); add('dpann samples', ss, other)
        add('depth>=5', s[s.depth_used >= 5], other)
        for _, _, lab in DEPTH_BINS:
            add('all genomes', s[s.depth_bin == lab], other, lab)
            add('dpann habitats', sh[sh.depth_bin == lab], other, lab)
    w(pd.DataFrame(rows), '03_mannwhitney_dpann_vs')
    # genomes per sample: DPANN vs CPR / other archaea in the same sample, only samples with both
    rows = []
    for smpl in sorted(smp):
        x = s[s['sample'] == smpl]
        r = dict(sample=smpl, habitat=x.habitat.iloc[0])
        for hg in ['DPANN', 'CPR', 'archaea (other)', 'bacteria (other)']:
            y = x[x.host_group == hg]
            r[f'n_{hg}'] = len(y); r[f'per_mb_{hg}'] = y.n.sum() / y.mb.sum() if len(y) else np.nan
            r[f'median_depth_{hg}'] = y.depth_used.median() if len(y) else np.nan
        rows.append(r)
    w(pd.DataFrame(rows), '03_per_sample_density')
    # ---- Q4
    w(summ(d, 'tax_order').sort_values('pooled_per_mb'), '04_dpann_by_order')
    w(summ(d, 'tax_class'), '04_dpann_by_class')
    w(summ(d, 'tax_phylum'), '04_dpann_by_phylum')
    w(summ(d, 'habitat'), '04_dpann_by_habitat')
    w(summ(d, ['habitat', 'tax_order']), '04_dpann_by_habitat_x_order')
    w(summ(d, 'sample'), '04_dpann_by_sample')
    w(summ(d, 'dataset'), '04_dpann_by_dataset')
    w(d.sort_values('per_mb', ascending=False)[['dataset', 'habitat', 'sample', 'genome_id', 'tax_order', 'genome_length',
        'depth_used', 'n_vcf_records', 'n', 'per_mb']], '04_dpann_per_genome_ranked')
    # same order, other habitats? taxonomy source columns lists
    print('done ->', a.out)


if __name__ == '__main__':
    main()
