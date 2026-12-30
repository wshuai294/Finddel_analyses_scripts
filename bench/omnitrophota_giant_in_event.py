#!/usr/bin/env python
"""Omnitrophota: giant genes (>= 2,000 aa) lying WHOLLY INSIDE a Finddel InDel event (reading B).

Usage (env finddel; imports bench/omnitrophota_giant_indels.py for its helpers):
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omnitrophota_giant_in_event.py \
        --workdir <dir for the outputs> --release <release dir> --mob <sides records.tsv> \
        [--threads 12] [--min-aa 2000]

Per record of complete_indels_ge500bp.tsv (Omnitrophota rows):
  removed segment (DEL, REP): genes of the reference gene calls (same pyrodigal single-mode model trained on the
    genome as in the main script) lying wholly inside [start, end];
  inserted sequence (INS, REP): the alternative allele (60 kb flank each side, same construction as the main
    script) is called with the same model; genes lying wholly inside the inserted sequence.
Coordinates 1-based closed (INS start = end = base before the insertion). A gene is "wholly inside" when
start >= event start and end <= event end (alt allele: inside [F+1, F+m], reported relative to the insert start).
Giant genes: hmmsearch --cut_ga vs full Pfam 36 (the same call as the main script).
Outputs (into --workdir): in_event_genes.tsv (one row per gene), in_event_records.tsv (per record with >= 1 gene),
in_event_summary.tsv, in_event.domtblout, in_event_proteins.faa.
"""
import argparse, collections, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pyrodigal
import omnitrophota_giant_indels as M


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--workdir', required=True)
    ap.add_argument('--release', required=True)
    ap.add_argument('--mob', required=True)
    ap.add_argument('--threads', type=int, default=12)
    ap.add_argument('--del-start-offset', type=int, default=0, help='as in omnitrophota_giant_indels.py')
    ap.add_argument('--min-aa', type=int, default=2000)
    ap.add_argument('--hmmsearch', default='/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmsearch')
    a = ap.parse_args()
    W = a.workdir
    os.makedirs(W, exist_ok=True)
    table = [r for r in M.tsv(a.release + '/complete_indels_ge500bp.tsv') if r['tax_phylum'] == 'Omnitrophota']
    fna = M.read_fasta(a.release + '/complete_indels_ge500bp.fna')
    cls = collections.defaultdict(set)
    clu = {}
    for r in M.tsv(a.mob):
        if r['tax_phylum'] != 'Omnitrophota':
            continue
        cls[r['record_uid']].add(r['class_in_element'])
        if r.get('cluster'):
            clu[r['record_uid']] = r['cluster']

    def mob_class(uid):  # same rule as the main script
        s = cls.get(uid, set())
        if any(('recombinase' in c) or c == 'LSR' for c in s):
            return 'recombinase'
        if any('transposase' in c for c in s):
            return 'transposase_only'
        return 'none'

    gen, seqs, gfs, refgenes = {}, {}, {}, {}
    for r in table:
        gen.setdefault(r['genome_id'], r)
    for gid, r in gen.items():
        fa = M.read_fasta(r['genome_fasta'])
        seq = fa.get(r['contig']) or list(fa.values())[0]
        assert len(seq) == int(r['genome_length'])
        gf = pyrodigal.GeneFinder(meta=False)
        gf.train(seq.encode())
        seqs[gid], gfs[gid], refgenes[gid] = seq, gf, M.call_genes(gf, seq)
        print('genome', gid, file=sys.stderr)
    rows = []
    for r in table:
        gid, typ, s, e, uid = r['genome_id'], r['type'], int(r['start']), int(r['end']), r['record_uid']
        if typ != 'INS':
            s += a.del_start_offset
        seq, gf = seqs[gid], gfs[gid]
        base = dict(record_uid=uid, genome_id=gid, type=typ, start=s, end=e, event_bp=r['event_bp'],
                    filter=r['filter'], support=r['support'], af=r['af'], mob_class=mob_class(uid),
                    cluster=clu.get(uid, ''))
        if typ in ('DEL', 'REP'):
            for g in M.overlapping(refgenes[gid], s, e):
                if g['start'] >= s and g['end'] <= e and g['aa'] >= a.min_aa:
                    rows.append(dict(base, allele='removed_ref', segment_bp=e - s + 1,
                                     gene='%s|%s' % (gid, g['gid']), gene_start=g['start'], gene_end=g['end'],
                                     strand=g['strand'], aa=g['aa'], partial=g['partial'], prot=g['prot']))
        if typ in ('INS', 'REP'):
            ins = fna[uid if typ == 'INS' else uid + '|inserted']
            m = len(ins)
            if typ == 'INS':
                left, right = seq[max(0, s - M.FLANK):s], seq[s:s + M.FLANK]
            else:
                left, right = seq[max(0, s - 1 - M.FLANK):s - 1], seq[e:e + M.FLANK]
            F = len(left)
            for g in M.call_genes(gf, left + ins + right):
                if g['start'] >= F + 1 and g['end'] <= F + m and g['aa'] >= a.min_aa:
                    rows.append(dict(base, allele='inserted_alt', segment_bp=m, gene='%s|%s_alt' % (gid, g['gid']),
                                     gene_start=g['start'] - F, gene_end=g['end'] - F, strand=g['strand'],
                                     aa=g['aa'], partial=g['partial'], prot=g['prot']))
    faa = os.path.join(W, 'in_event_proteins.faa')
    dom = os.path.join(W, 'in_event.domtblout')
    with open(faa, 'w') as f:
        for i, x in enumerate(rows):
            x['pid'] = 'E%04d' % i
            f.write('>%s\n%s\n' % (x['pid'], x['prot']))
    pf = collections.defaultdict(list)
    if rows:
        subprocess.run([a.hmmsearch, '--cut_ga', '--noali', '--cpu', str(a.threads), '-o', '/dev/null',
                        '--domtblout', dom, M.PFAM, faa], check=True)
        for l in open(dom):
            if not l.startswith('#'):
                f = l.split()
                pf[f[0]].append((int(f[19]), f[3]))
    for x in rows:
        c = collections.OrderedDict()
        for _, n in sorted(pf.get(x['pid'], [])):
            c[n] = c.get(n, 0) + 1
        x['pfam'] = ', '.join('%s x%d' % (n, k) if k > 1 else n for n, k in c.items()) or 'no Pfam GA hit'
    cols = ['record_uid', 'genome_id', 'type', 'allele', 'start', 'end', 'event_bp', 'segment_bp', 'gene',
            'gene_start', 'gene_end', 'strand', 'aa', 'partial', 'pfam', 'mob_class', 'cluster', 'filter',
            'support', 'af']
    M.write_tsv(os.path.join(W, 'in_event_genes.tsv'), rows or [dict(record_uid='none')], cols)
    per = collections.OrderedDict()
    for x in rows:
        per.setdefault(x['record_uid'], []).append(x)
    rrows = [dict(record_uid=u, genome_id=g[0]['genome_id'], type=g[0]['type'], mob_class=g[0]['mob_class'],
                  cluster=g[0]['cluster'], filter=g[0]['filter'], support=g[0]['support'],
                  n_genes=len(g), max_aa=max(x['aa'] for x in g), n_partial=sum(int(x['partial']) for x in g))
             for u, g in per.items()]
    M.write_tsv(os.path.join(W, 'in_event_records.tsv'), rrows or [dict(record_uid='none')])
    cl = {r['cluster'] or r['record_uid'] for r in rrows}
    srows = [dict(item='n_records_total', value=len(table)),
             dict(item='n_records_with_giant_gene_inside', value=len(rrows)),
             dict(item='n_elements_total(clusters of all records)',
                  value=len({clu.get(r['record_uid'], r['record_uid']) for r in table})),
             dict(item='n_elements_with_giant_gene_inside', value=len(cl)),
             dict(item='n_gene_rows', value=len(rows)),
             dict(item='n_gene_rows_partial', value=sum(int(x['partial']) for x in rows))]
    for t in ('removed_ref', 'inserted_alt'):
        srows.append(dict(item='n_gene_rows_' + t, value=sum(x['allele'] == t for x in rows)))
    for c in ('transposase_only', 'recombinase', 'none'):
        srows.append(dict(item='records_with_gene_class_' + c, value=sum(r['mob_class'] == c for r in rrows)))
    M.write_tsv(os.path.join(W, 'in_event_summary.tsv'), srows)
    print('genes %d records %d elements %d' % (len(rows), len(rrows), len(cl)), file=sys.stderr)


if __name__ == '__main__':
    main()
