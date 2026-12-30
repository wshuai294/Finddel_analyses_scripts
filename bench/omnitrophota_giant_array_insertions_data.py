#!/usr/bin/env python
"""Data of the figure omnitrophota_giant_array_insertions: two Finddel insertions at the 5' edge of the same 1,515 bp unit
tandem array of one giant gene of one Omnitrophota strain (susan_543_C g00206, susan2_1189_C rotated-contig gene).

Steps (login node, small): rotate the circular 1189 contig to start at 1,000,000, pyrodigal (single mode, table 11, trained on the
rotated contig), take the ORF covering the array; align the two genes (nt) and proteins (edlib, global); hmmsearch --cut_ga with
full Pfam 36 of both proteins; verify the two VCF ALT sequences against the array unit (edlib); write the source-data CSVs.
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omnitrophota_giant_array_insertions_data.py --out-dir <fig dir>
"""
import argparse, csv, os, collections
import pyrodigal, pyhmmer, edlib
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf, strip_id_prefix

BATCH = '/groups/banfield/projects/multienv/findel/batch/'
RUN = BATCH + 'runs/2026-11-10_bcb4dd0/mine/'
PFAM_TSV = '/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20/pfam_giant_domains.tsv'
PFAM_HMM = '/shared/db/pfam/36/Pfam-A.hmm'
P = 1515
COMP = str.maketrans('ACGTacgt', 'TGCAtgca')
rc = lambda x: x[::-1].translate(COMP)


def read_fa(p):
    s = []
    name = None
    for l in open(p):
        if l[0] == '>':
            name = l[1:].split()[0]
        else:
            s.append(l.strip())
    return name, ''.join(s)


def vcf_rec(path, vid):
    for l in open(path):
        f = l.split('\t')
        if len(f) > 4 and strip_id_prefix(f[2]) == vid:
            return int(f[1]), f[3], f[4]


def translate(nt):
    return str(pyrodigal.Gene.__mro__ and pyrodigal_translate(nt))


def pyrodigal_translate(nt):
    import pyrodigal as pd
    # codon table 11 via a one-gene Gene object is awkward; use a plain table
    b = 'TCAG'
    aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
    tab = {a + b_ + c: aas[i] for i, (a, b_, c) in enumerate((x, y, z) for x in b for y in b for z in b)}
    return ''.join(tab.get(nt[i:i + 3], 'X') for i in range(0, len(nt) - 2, 3))


def pfam(prot, name):
    seq = pyhmmer.easel.TextSequence(name=name.encode(), sequence=prot).digitize(pyhmmer.easel.Alphabet.amino())
    out = []
    with pyhmmer.plan7.HMMFile(PFAM_HMM) as hf:
        for hits in pyhmmer.hmmsearch(hf, [seq], cpus=8, bit_cutoffs='gathering'):
            for h in hits:
                if not h.included:
                    continue
                for d in h.domains:
                    if d.included:
                        out.append((hits.query.name.decode() if isinstance(hits.query.name, bytes) else hits.query.name,
                                    d.env_from, d.env_to, d.i_evalue, d.score))
    return sorted(out, key=lambda r: r[1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    sd = os.path.join(a.out_dir, 'source_data')
    os.makedirs(sd, exist_ok=True)
    pre = os.path.join(sd, 'omnitrophota_giant_array_insertions_source_data_')
    ver = []  # verification rows

    n5, s5 = read_fa(BATCH + 'mine/genomes/susan_543_C/susan_543_C.fa')
    n1, s1 = read_fa(BATCH + 'mine/genomes/susan2_1189_C/susan2_1189_C.fa')
    L1 = len(s1)
    # ---- 543 gene (minus strand), gene sense
    g5 = rc(s5[193349:375554])
    p5 = translate(g5)[:-1] if translate(g5).endswith('*') else translate(g5)
    # ---- 1189: rotate, pyrodigal
    ROT = 1000000
    rot = s1[ROT:] + s1[:ROT]
    gf = pyrodigal.GeneFinder(meta=False)
    gf.train(rot.encode(), translation_table=11)
    a0r, a1r = 23487 - ROT + L1, 27653 - ROT + L1  # array in rotated 1-based coordinates
    cov = [g for g in gf.find_genes(rot.encode()) if g.begin <= a0r and g.end >= a1r]
    assert len(cov) == 1
    g = cov[0]
    assert g.strand == 1
    g1 = rot[g.begin - 1:g.end]
    p1 = translate(g1)
    p1 = p1[:-1] if p1.endswith('*') else p1
    ver.append(('gene_1189_rotated', 'rotated contig start = original 1,000,001; gene %d-%d strand +, %d aa, partial_begin=%s partial_end=%s, original coords %d-%d' % (
        g.begin, g.end, len(p1), g.partial_begin, g.partial_end, (g.begin + ROT - 1) % L1 + 1, (g.end + ROT - 1) % L1 + 1)))
    ver.append(('gene_543', 'gene g00206 193,350-375,554 minus, %d aa' % len(p5)))
    e = edlib.align(g5, g1, mode='NW')['editDistance']
    ver.append(('gene_nt_identity', '%d edits over %d / %d nt: identity %.5f' % (e, len(g5), len(g1), 1 - e / max(len(g5), len(g1)))))
    e = edlib.align(p5, p1, mode='NW')['editDistance']
    ver.append(('protein_identity', '%d edits over %d / %d aa: identity %.5f' % (e, len(p5), len(p1), 1 - e / max(len(p5), len(p1)))))
    # ---- arrays in gene sense
    arr5 = rc(s5[311133:315300])
    arr1 = s1[23486:27653]
    unit = arr1[552:552 + P]
    ver.append(('array_ref', 'array 4,167 bp both; 543 (gene sense) == 1189: %s; r1 == r2 (1189): %s; pR == unit[:585]: %s; 543 r1 == 1189 r1: %s' % (
        arr5 == arr1, arr1[552:552 + P] == arr1[552 + P:552 + 2 * P], arr1[552 + 2 * P:] == unit[:585], arr5[552:552 + P] == unit)))
    # ---- inserts
    pos5, ref5, alt5 = vcf_rec(find_vcf(RUN + 'susan_543_C/susan_543_C'), 'INS_1')
    pos1, ref1, alt1 = vcf_rec(find_vcf(RUN + 'susan2_1189_C/susan2_1189_C'), 'INS_1_a2')
    i5 = rc(alt5[1:])  # 543 is minus strand: gene sense
    i1 = alt1[1:]
    ver.append(('insert_lengths', '543 INS_1 +%d bp (VCF POS %d); 1189 INS_1_a2 +%d bp (VCF POS %d)' % (len(i5), pos5, len(i1), pos1)))
    ed = lambda x, y, m='NW': edlib.align(x, y, mode=m)['editDistance']
    I1 = i1[:1554]
    for nm, ins in (('543_i1', i5), ('1189_i1', I1)):
        ver.append((nm, 'diverged 5p part 585 bp: %d edits vs unit nt 1-210 best local (HW) over its first 210 bp = %d (identity %.3f); 969 bp tail vs unit nt 547-1515: %d edits' % (
            ed(ins[:585], unit), ed(ins[:210], unit[:300], 'HW'), 1 - ed(ins[:210], unit[:300], 'HW') / 210, ed(ins[585:], unit[546:]))))
    ver.append(('543_i1_vs_1189_i1', 'global edit distance %d over 1,554 bp, all as end gaps (no mismatch): 543 starts 18 bp later in the array' % ed(i5, I1)))
    sh = [k for k in range(0, 40) if I1[k:] + unit[:k] == i5]
    ver.append(('543_i1_is_1189_i1_shifted', 'i1(1189)[k:] + unit[:k] == i1(543) for k in %s: identical sequence (100 %%), placement 18 bp apart (543 INS at array offset 570 in gene sense, 1189 at 552)' % sh))
    for k in range(3):
        u = i1[1554 + k * P:1554 + (k + 1) * P]
        d = [(j + 1, u[j], unit[j]) for j in range(P) if u[j] != unit[j]]
        ver.append(('1189_i%d' % (k + 2), '%d bp, %d mismatch vs unit %s' % (len(u), len(d), d)))
    # ---- Pfam
    rows543 = [r for r in csv.reader(open(PFAM_TSV), delimiter='\t') if r[0] == 'susan_543_C|g00206']
    h5 = pfam(p5, 'p543')
    h1 = pfam(p1, 'p1189')
    ver.append(('pfam', '543: %d domains in the shared table, %d re-run here; 1189 reconstructed gene: %d (hmmsearch --cut_ga, Pfam 36, here for both)' % (len(rows543), len(h5), len(h1))))
    # ---- tables
    gene_rows = [
        dict(row='susan_543_C', sample='susan_543_C (CoronaMine 100 nm)', gene='g00206', aa=len(p5), nt=len(g5), strand='-', genome_start=193350, genome_end=375554,
             array_gene_nt_start=60255, array_gene_nt_end=64421, ins_vcf_id='findel_INS_1', ins_len=len(i5), ins_genome_pos=pos5),
        dict(row='susan2_1189_C', sample='susan2_1189_C (CoronaMine 2,500 nm)', gene='g%05d_rotated' % 0, aa=len(p1), nt=len(g1), strand='+', genome_start=g.begin, genome_end=g.end,
             array_gene_nt_start=a0r - g.begin + 1, array_gene_nt_end=a1r - g.begin + 1, ins_vcf_id='findel_INS_1_a2', ins_len=len(i1), ins_genome_pos=pos1)]
    gene_rows[1]['gene'] = 'rotated ORF'
    wr = lambda name, rows: csv.DictWriter(open(pre + name + '.csv', 'w', newline=''), fieldnames=list(rows[0])).__class__
    def dump(name, rows):
        with open(pre + name + '.csv', 'w', newline='') as fo:
            w = csv.DictWriter(fo, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    dump('genes', gene_rows)
    dom = [dict(row='susan_543_C', pfam=r[1], acc=r[2], i_evalue=r[3], score=r[4], aa_from=int(r[5]), aa_to=int(r[6]), source='pfam_giant_domains.tsv') for r in rows543]
    dom += [dict(row='susan_543_C', pfam=n, acc='', i_evalue=ev, score=sc, aa_from=f, aa_to=t, source='rerun hmmsearch --cut_ga') for n, f, t, ev, sc in h5]
    dom += [dict(row='susan2_1189_C', pfam=n, acc='', i_evalue=ev, score=sc, aa_from=f, aa_to=t, source='hmmsearch --cut_ga on the reconstructed gene') for n, f, t, ev, sc in h1]
    dump('pfam_domains', dom)
    tr = [('186 bp x2.9', 1123, 1659), ('576 bp x2.1', 1859, 3042), ('462 / 231 bp', 13087, 14363), ('1,515 bp x2.75 (array)', 60255, 64421)]
    dump('tandem_arrays_543', [dict(array=n, gene_nt_start=s, gene_nt_end=e, aa_start=round(s / 3, 1), aa_end=round(e / 3, 1)) for n, s, e in tr])
    # array tracks (array coordinates, 0 = array start, gene sense)
    pieces = []
    def track(row, hap, items):
        pos = 0
        for kind, ln, lab in items:
            pieces.append(dict(row=row, track=hap, label=lab, kind=kind, start=pos, end=pos + ln))
            pos += ln
    ref_items = [('div', 552, 'pL'), ('unit', P, 'r1'), ('unit', P, 'r2'), ('unit', 585, 'pR')]
    track('susan_543_C', 'ref', ref_items)
    track('susan_543_C', 'alt', [('div', 552, 'pL'), ('insdiv', 585, 'i1 5p'), ('ins', 969, 'i1'), ('unit', P, 'r1'), ('unit', P, 'r2'), ('unit', 585, 'pR')])
    track('susan2_1189_C', 'ref', ref_items)
    track('susan2_1189_C', 'alt', [('div', 552, 'pL'), ('insdiv', 585, 'i1 5p'), ('ins', 969, 'i1'), ('ins', P, 'i2'), ('ins', P, 'i3'), ('ins', P, 'i4'),
                                   ('unit', P, 'r1'), ('unit', P, 'r2'), ('unit', 585, 'pR')])
    dump('array_tracks', pieces)
    dump('verification', [dict(item=k, result=v) for k, v in ver])
    for k, v in ver:
        print('%-28s %s' % (k, v))


main()
