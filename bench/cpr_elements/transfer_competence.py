#!/usr/bin/env python
"""Step 2b Q4: DNA-uptake / type IV pilus genes of the host genomes -> CAT/transfer/competence_genes.tsv.

Usage: python transfer_competence.py <CAT dir>
Inputs: CAT/transfer/competence/comp.domtbl = hmmsearch --cut_ga of 28 Pfam 36 models (comp.hmm, accessions in acc.txt) against
pyrodigal -p single (translation table 11) proteins of the 64 batch CPR genomes + 6 curated Saccharibacteria genomes
(competence/prot/<genome>.faa). Counts are numbers of PROTEINS with >= 1 GA-significant domain hit.
Core calls: ComEC = Competence (PF03772); DprA = DNA_processg_A (PF02481) or DprA_WH (PF17782); ComFC = PRTase_3 ComF-like
(PF15610); ComEA-like = HHH_3 (PF12836) protein <= 250 aa (weak: HHH_3 is a generic domain); T2SSE ATPase = PF00437 (PilB / PilT /
VirB11 / GspE family: Pfam cannot separate PilB from PilT); PilC-like = T2SSF (PF00482); PilQ secretin = PF00263 / PF03958;
prepilin peptidase = Peptidase_A24 (PF01478); pilin = Pilin (PF00114) or N_methyl (PF07963); PilM / PilN / PilO = PF11104 / PF05137 / PF04350.
"""
import csv
import sys
from collections import defaultdict

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
F = '/groups/banfield/projects/multienv/findel/'
FAM = [
    ('ComEC', {'PF03772'}), ('ComEC_N_DUF4131', {'PF13567'}), ('DprA', {'PF02481', 'PF17782', 'PF21102', 'PF18255'}),
    ('ComFC', {'PF15610'}), ('ComFB', {'PF10719'}), ('ComEA_like_HHH3_le250aa', {'PF12836'}), ('SLBB_ComEA_like', {'PF10531'}),
    ('T2SSE_ATPase_PilB_PilT_like', {'PF00437'}), ('T2SSF_PilC_like', {'PF00482'}), ('PilQ_secretin', {'PF00263', 'PF03958'}),
    ('prepilin_peptidase', {'PF01478'}), ('pilin', {'PF00114', 'PF07963'}), ('PilM', {'PF11104'}), ('PilN', {'PF05137'}),
    ('PilO', {'PF04350'}), ('ComGE_ComGF', {'PF11773', 'PF15980'}), ('ComP_DUS', {'PF16732'}), ('CinA', {'PF02464'}),
    ('CoiA', {'PF06054'}), ('RecA_control', {'PF00154'})]


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def main():
    plen = {}
    cur = None
    for l in open(T + 'competence/all_proteins.faa'):
        if l[0] == '>':
            cur = l[1:].split()[0]
            plen[cur] = 0
        else:
            plen[cur] += len(l.strip().rstrip('*'))
    hits = defaultdict(set)   # (genome, family) -> proteins
    for l in open(T + 'competence/comp.domtbl'):
        if l[0] == '#':
            continue
        f = l.split(None, 22)
        prot, acc = f[0], f[4].split('.')[0]
        g = prot.split('|')[0]
        for fam, S in FAM:
            if acc in S:
                if fam == 'ComEA_like_HHH3_le250aa' and plen[prot] > 250:
                    continue
                hits[(g, fam)].add(prot)
    man = {x['genome_id']: x for x in read_tsv(F + 'batch/CPR/manifest.tsv')}
    cat = read_tsv(CAT + 'catalogue.tsv')
    n_rec = defaultdict(int)
    for r in cat:
        n_rec[r['genome_id']] += 1
    genomes = [l.strip().split('/')[-1].replace('.fa', '') for l in open(T + 'ani/genomes_all.txt')]
    cols = ['genome_id', 'sample', 'classification_or_group', 'n_proteins', 'n_catalogue_records'] + [f for f, _ in FAM] + \
           ['dna_uptake_core', 'type4_pilus_machinery']
    rows = []
    for g in genomes:
        n_prot = len([p for p in plen if p.startswith(g + '|')])
        if g in man:
            smp, cl = man[g]['sample'], man[g]['classification']
        else:
            smp, cl = 'RES', 'curated Saccharibacteria ' + g
        cnt = {f: len(hits.get((g, f), ())) for f, _ in FAM}
        core = []
        if cnt['ComEC']:
            core.append('ComEC')
        if cnt['DprA']:
            core.append('DprA')
        if cnt['ComFC']:
            core.append('ComFC')
        if cnt['ComEA_like_HHH3_le250aa'] or cnt['SLBB_ComEA_like']:
            core.append('ComEA-like')
        t4p = []
        for k in ('T2SSE_ATPase_PilB_PilT_like', 'T2SSF_PilC_like', 'prepilin_peptidase', 'pilin', 'PilM', 'PilN', 'PilO', 'PilQ_secretin'):
            if cnt[k]:
                t4p.append(k.split('_')[0])
        rows.append([g, smp, cl, n_prot, n_rec.get(g, 0)] + [cnt[f] for f, _ in FAM] + [';'.join(core) or 'none', ';'.join(t4p) or 'none'])
    with open(T + 'competence_genes.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for r in rows:
            w.write('\t'.join(str(x) for x in r) + '\n')
    n = len(rows)
    both = sum(1 for r in rows if r[cols.index('ComEC')] and r[cols.index('DprA')])
    print('genomes', n, 'ComEC', sum(1 for r in rows if r[cols.index('ComEC')]), 'DprA', sum(1 for r in rows if r[cols.index('DprA')]),
          'ComEC+DprA', both, 'ComFC', sum(1 for r in rows if r[cols.index('ComFC')]),
          'T2SSE', sum(1 for r in rows if r[cols.index('T2SSE_ATPase_PilB_PilT_like')]),
          'pilin', sum(1 for r in rows if r[cols.index('pilin')]), 'prepilin_pep', sum(1 for r in rows if r[cols.index('prepilin_peptidase')]),
          'RecA', sum(1 for r in rows if r[cols.index('RecA_control')]))


main()
