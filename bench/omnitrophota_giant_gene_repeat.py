#!/usr/bin/env python
"""For the InDels inside a giant gene (giant_site_classes.tsv of omnitrophota_giant_indels.py): is the event
sequence a copy of the giant gene's OWN sequence (whole gene, not only the +-10 kb flank of the main script)?

Usage: python bench/omnitrophota_giant_gene_repeat.py --workdir W --release DIR
blastn (>= 80 % identity, word 11, no dust) of every event sequence (DEL: removed segment; INS: inserted;
REP: both) against the reference gene (the longest >= 2,000 aa gene named in records.tsv ref_bp_genes; for
the REP / DEL events wholly inside a gene's span the query is masked out of the subject by cutting the
removed interval). Output: giant_gene_repeat.tsv (union query coverage, weighted identity).
"""
import argparse, os, re, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import omnitrophota_giant_indels as M


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workdir', required=True)
    ap.add_argument('--release', required=True)
    ap.add_argument('--blastn', default='/home/shuaiw/miniconda3/envs/bakta_env/bin/blastn')
    a = ap.parse_args()
    M.ARGS = a
    W = a.workdir
    table = {r['record_uid']: r for r in M.tsv(a.release + '/complete_indels_ge500bp.tsv')}
    fna = M.read_fasta(a.release + '/complete_indels_ge500bp.fna')
    recs = {r['record_uid']: r for r in M.tsv(W + '/records.tsv')}
    out, tmp, cache = [], tempfile.mkdtemp(dir=W), {}
    for g in M.tsv(W + '/giant_site_classes.tsv'):
        uid = g['record']
        r, rec = table[uid], recs[uid]
        seq = cache.setdefault(r['genome_fasta'], M.read_fasta(r['genome_fasta']))[r['contig']]
        genes = {x['gid']: x for x in M.tsv('%s/genes_%s.tsv' % (W, r['genome_id']))}
        cand = [(i, int(n)) for i, n in re.findall(r'(g\d+):(\d+)aa', rec['ref_bp_genes']) if int(n) >= 2000]
        s, e = int(rec['start']), int(rec['end'])
        typ = rec['type']
        if not cand:
            out.append(dict(record=uid, type=typ, gene='(alt allele only)', gene_bp='', event_bp=rec['event_bp'],
                            cov='', ident=''))
            continue
        gid = max(cand, key=lambda x: x[1])[0]
        gs, ge = int(genes[gid]['start']), int(genes[gid]['end'])
        subj = seq[gs - 1:ge]
        if typ != 'INS':  # the removed interval is not part of the subject
            a0, b0 = max(gs, s) - gs, min(ge, e) - gs + 1
            subj = subj[:a0] + 'N' * 50 + subj[b0:]
        qs = [fna[uid]] if typ == 'INS' else ([seq[s - 1:e]] if typ == 'DEL' else [seq[s - 1:e], fna[uid + '|inserted']])
        best = (0.0, 0.0)
        for q in qs:
            c, i = M.blast_repeat(q, subj, tmp)
            if c > best[0]:
                best = (c, i)
        out.append(dict(record=uid, type=typ, gene='%s:%s' % (r['genome_id'], gid), gene_bp=ge - gs + 1,
                        event_bp=rec['event_bp'], cov=round(best[0], 3), ident=round(best[1], 3)))
    M.write_tsv(os.path.join(W, 'giant_gene_repeat.tsv'), out)


if __name__ == '__main__':
    main()
