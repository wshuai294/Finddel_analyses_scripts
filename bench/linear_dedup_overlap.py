#!/usr/bin/env python
"""Step 4 of linear_dedup: are the InDels of linear contigs (same strain, ANI >= 99) as a circle already reported on that circle?
Usage: linear_dedup_overlap.py <scratch_dir> <top_n>"""
import sys, pandas as pd, pysam, mappy
S = sys.argv[1]; TOP = int(sys.argv[2])
D = '/groups/banfield/projects/multienv/findel'; R = D + '/release/complete_indels_2026-11-20'
man = pd.read_pickle(S + '/man.pkl'); rec = pd.read_pickle(S + '/rec.pkl')
rel = pd.read_csv(R + '/complete_indels_ge500bp.tsv', sep='\t')
circ = pd.read_csv(S + '/circ.tsv', sep='\t', header=None, names=['genome_id', 'fa', 'phylum']).set_index('genome_id')
pairs = man[(man.cls == 'a_circle_species') & (man.circle_ani >= 99)].sort_values('n_rec', ascending=False).head(TOP)
def seq1(fa):
    f = pysam.FastaFile(fa); return f.fetch(f.references[0]), f.references[0]
def place(al, fl):
    h = [x for x in al if x.mapq >= 1 and x.blen >= 500 and x.mlen / x.blen >= 0.9]
    if not h: return None
    h.sort(key=lambda x: -x.mlen); return h[0]
out = []
for _, p in pairs.iterrows():
    l = p.genome_id; c = p.circle_partner
    ls, _ = seq1(f'{D}/batch/linear/genomes/{l}/{l}.fa')
    a = mappy.Aligner(circ.loc[c, 'fa'], preset='asm5'); 
    cr = rel[rel.genome_id == c]
    for _, r in rec[rec.genome_id == l].iterrows():
        left = ls[max(0, r.pos - 1000):r.pos]; right = ls[r.end:r.end + 1000]
        res = dict(linear=l, circle=c, ani=p.circle_ani, id=r.id, type=r.type, event_bp=r.event_bp, filter=r['filter'], lin_pos=r.pos, lin_end=r.end, status='')
        if len(left) < 500 or len(right) < 500: res['status'] = 'contig_end'; out.append(res); continue
        pl = place(list(a.map(left)), 'L'); pr = place(list(a.map(right)), 'R')
        if pl is None or pr is None:
            res['status'] = 'flank_unmapped'; res['left_ok'] = pl is not None; res['right_ok'] = pr is not None; out.append(res); continue
        if pl.strand != pr.strand: res['status'] = 'strand_conflict'; out.append(res); continue
        if pl.strand == 1: lb, rb = pl.r_en, pr.r_st
        else: lb, rb = pl.r_st, pr.r_en
        lo, hi = min(lb, rb), max(lb, rb)
        res.update(c_lo=lo, c_hi=hi, c_gap=hi - lo, status='mapped')
        near = cr[(cr.vcf_pos <= hi + 1000) & (cr.vcf_end >= lo - 1000)]
        res['site_any'] = len(near) > 0
        m = near[(near.type == r.type) & ((near.event_bp - r.event_bp).abs() <= 0.1 * r.event_bp)]
        res['same_event'] = len(m) > 0
        res['circle_rec'] = ','.join(m.record_id) if len(m) else ''
        res['near_types'] = ','.join(f'{t}:{b}' for t, b in zip(near.type, near.event_bp))
        out.append(res)
o = pd.DataFrame(out)
o.to_csv('/home/shuaiw/Finddel/ladder/reports/linear_dedup_2026-11-22_overlap.tsv', sep='\t', index=False)
m = o[o.status == 'mapped']
print('pairs', len(pairs), 'records', len(o), o.status.value_counts().to_dict())
print('mapped', len(m), 'same_event', int(m.same_event.sum()), 'site_any', int(m.site_any.sum()))
for name, x in (('PASS', m[m['filter'] == 'PASS']), ('>=10kb', m[m.event_bp >= 10000])):
    print(name, len(x), int(x.same_event.sum()), int(x.site_any.sum()))
print('all-records basis', len(o), int(o.same_event.fillna(False).sum()) if 'same_event' in o else 0)
print(m.groupby('type').agg(n=('id', 'size'), same=('same_event', 'sum'), site=('site_any', 'sum')))
print(m.groupby('linear').agg(n=('id', 'size'), same=('same_event', 'sum'), site=('site_any', 'sum')).head(30))
