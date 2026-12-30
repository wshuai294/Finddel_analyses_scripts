#!/usr/bin/env python
"""Data of the figure omnitrophota_giant10k_all: every Finddel InDel inside a > 10,000 aa gene of the circular Omnitrophota
genomes, one schematic panel per record (order = giant10k_verdicts.tsv). Writes source-data CSVs only (no drawing):
  panels.csv   one row per record: event, gene, gene-sense positions, frame analysis, sequence facts
  pfam.csv     Pfam GA domains of the gene (aa)
  tracks.csv   zoom tracks (ref / alt / alt_ctx), gene-sense, bp from the window start: label, kind, start, end
  wgenes.csv   neighbouring genes in the window (gene sense) for the element / deletion panels
  facts.csv    every verification number printed in the panels
Re-uses the 543 / 1189 reconstruction of bench/omnitrophota_giant_array_insertions_data.py (its source data) and the
del87 gene table. Coordinates 1-based closed; track coordinates are 0-based half-open bp from the window start in the
gene sense (N-terminus left).
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omnitrophota_giant10k_all_data.py --out-dir <fig dir>
"""
import argparse, csv, os, re
import edlib, mappy
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf, normalize_id, strip_id_prefix

B = '/groups/banfield/projects/multienv/findel/'
BATCH = B + 'batch/'
RUN = BATCH + 'runs/2026-11-10_bcb4dd0/mine/'
G20 = B + 'omnitrophota_giant/2026-11-20/'
AI = B + 'bench/figures/omnitrophota_giant_array_insertions/source_data/omnitrophota_giant_array_insertions_source_data_'
D87 = B + 'bench/figures/omnitrophota_giant_element_del87/source_data/genes.csv'
GI = B + 'bench/figures/omnitrophota_giant_gene_indels/source_data/omnitrophota_giant_gene_indels_source_data_'
VERD = B + 'omnitrophota_giant/2026-11-23_giant10k_audit/giant10k_verdicts.tsv'
COMP = str.maketrans('ACGTacgt', 'TGCAtgca')
rc = lambda x: x[::-1].translate(COMP)
csv.field_size_limit(10 ** 9)


def read_fa(p):
    return ''.join(l.strip() for l in open(p) if l[0] != '>')


def rd(p, d=','):
    return list(csv.DictReader(open(p), delimiter=d))


def vcf(genome, rid):
    for l in open(find_vcf(RUN + '%s/%s' % (genome, genome))):
        f = l.rstrip('\n').split('\t')
        if len(f) > 7 and normalize_id(f[2]) == normalize_id(rid):
            info = dict(kv.split('=', 1) if '=' in kv else (kv, '1') for kv in f[7].split(';'))
            return int(f[1]), f[3], f[4], info
    raise KeyError(rid)


_b = 'TCAG'
_aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: _aas[i] for i, (a, b, c) in enumerate((x, y, z) for x in _b for y in _b for z in _b)}


def orf_len(gseq):
    """aa from the first codon to the first stop (stop excluded); -1 when no stop."""
    for i in range(0, len(gseq) - 2, 3):
        if CODON.get(gseq[i:i + 3], 'X') == '*':
            return i // 3
    return -1


def gene_sense_edit(gs, ge, strand, a, b, ins):
    """genome edit (remove [a,b] 1-based, insert `ins` before a; INS: b = a-1) -> gene-sense (start0, end0, ins_gs)."""
    if strand == '+':
        return a - gs, b - gs + 1, ins
    return ge - b, ge - a + 1, rc(ins)


def frame_report(gseq, ref_aa, st0, en0, ins_gs, tail_only=False):
    alt = gseq[:st0] + ins_gs + gseq[en0:]
    n = orf_len(alt)
    d = len(ins_gs) - (en0 - st0)
    fr = 'in frame (%+d bp = %+d aa)' % (d, d // 3) if d % 3 == 0 else 'frameshift (%+d bp, %d mod 3)' % (d, d % 3)
    if tail_only:
        fr = 'one-sided junction'
    return n, fr, alt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    sd = os.path.join(a.out_dir, 'source_data')
    os.makedirs(sd, exist_ok=True)
    pre = os.path.join(sd, 'omnitrophota_giant10k_all_source_data_')
    verd = rd(VERD, '\t')
    seqs = {}

    def genome(g):
        if g not in seqs:
            seqs[g] = read_fa(BATCH + 'mine/genomes/%s/%s.fa' % (g, g))
        return seqs[g]

    pfam_tab = rd(G20 + 'pfam_giant_domains.tsv', '\t')
    PAN, PF, TR, WG, FA = [], [], [], [], []

    def fact(key, item, val):
        FA.append(dict(panel=key, item=item, value=val))

    def genetab(g):
        return {r['gid']: r for r in rd(G20 + 'genes_%s.tsv' % g, '\t')}

    def add_tracks(key, track, items, flip=False):
        """items: list of (label, kind, length) in genome order; flip -> gene sense. Unit numbering by the caller."""
        its = list(reversed(items)) if flip else list(items)
        pos = 0
        for lab, kind, ln in its:
            TR.append(dict(panel=key, track=track, label=lab, kind=kind, start=pos, end=pos + ln))
            pos += ln
        return pos

    def number_units(items, flip):
        """number the 'unit' pieces 1.. in gene-sense order (a unit split by an insertion: h1 / h2 share one number)."""
        its = list(reversed(items)) if flip else list(items)
        out, k = [], 0
        for lab, kind, ln in its:
            if kind == 'unit':
                if lab != 'h2':
                    k += 1
                out.append((str(k), kind, ln))
            else:
                out.append((lab, kind, ln))
        return out

    def pfam_of(g, gid):
        return [(r['pfam'], int(r['env_from']), int(r['env_to'])) for r in pfam_tab if r['protein'] == '%s|%s' % (g, gid)]

    def panel(v, **kw):
        row = dict(rank=v['rank'], genome=v['genome'], record=v['record'], key='%s|%s' % (v['genome'], strip_id_prefix(v['record'])))
        row.update(kw)
        PAN.append(row)
        return row['key']

    V = {(v['genome'], v['record']): v for v in verd}

    # ------------------------------------------------------------------ 543 / 1189 (reuse of the array-insertion data)
    ai_genes = {r['row']: r for r in rd(AI + 'genes.csv')}
    ai_dom = rd(AI + 'pfam_domains.csv')
    ai_trk = rd(AI + 'array_tracks.csv')

    def ai_items(row, trk):
        return [(t['label'], t['kind'], int(t['end']) - int(t['start'])) for t in ai_trk if t['row'] == row and t['track'] == trk]

    def arr_panel(v, row, domsrc, alt_row, ctx_row=None, evlen=None):
        g = ai_genes[row]
        key = panel(v, type='INS', gene_label=v['gene'], gene_id=g['gene'], aa=int(g['aa']), strand=g['strand'], gene_nt=int(g['nt']),
                    ev_aa0=int(g['array_gene_nt_start']) / 3, ev_aa1=int(g['array_gene_nt_start']) / 3, win_gnt0=int(g['array_gene_nt_start']),
                    win_gnt1=int(g['array_gene_nt_end']), ins_bp=int(evlen), pos=int(g['ins_genome_pos']), kind='array_units')
        for d in ai_dom:
            if d['row'] == row and d['source'] == domsrc:
                PF.append(dict(panel=key, pfam=d['pfam'], aa_from=d['aa_from'], aa_to=d['aa_to'], source=d['source']))
        add_tracks(key, 'ref', ai_items(alt_row, 'ref'))
        add_tracks(key, 'alt', ai_items(alt_row, 'alt'))
        if ctx_row:
            add_tracks(key, 'alt_ctx', ai_items(ctx_row, 'alt'))
        return key

    # frame check for the three array insertions (the inserts are copies of the gene's own 1,515 bp unit)
    n543 = genome('susan_543_C')
    p5, ref5, alt5, _ = vcf('susan_543_C', 'findel_INS_1')
    L1 = len(genome('susan2_1189_C'))
    s1 = genome('susan2_1189_C')
    chk = {}
    gs, ge = 193350, 375554
    gseq_ext = rc(n543[gs - 1 - 6000:ge])  # gene sense, 6 kb past the gene end
    st, en, ins = gene_sense_edit(gs, ge, '-', p5 + 1, p5, alt5[1:])
    n, fr, _ = frame_report(gseq_ext, 60734, st, en, ins)
    chk['susan_543_C|INS_1'] = (n, fr, 60734, p5)
    # 1189: gene = 2,001,567 -> contig end + 1 -> 145,437 (joined across the origin)
    g1 = s1[2001566:] + s1[:145437 + 6000]
    off = L1 - 2001566
    pos1, ref1, alt1, _ = vcf('susan2_1189_C', 'findel_INS_1_a2')
    n, fr, _ = frame_report(g1, 60734, off + pos1, off + pos1, alt1[1:])
    chk['susan2_1189_C|INS_1_a2'] = (n, fr, 60734, pos1)
    pos3, ref3, alt3, _ = vcf('susan2_1189_C', 'findel_INS_2_a3')
    n, fr, _ = frame_report(g1, 60734, off + pos3, off + pos3, alt3[1:])
    chk['susan2_1189_C|INS_2_a3'] = (n, fr, 60734, pos3)
    fact('susan2_1189_C|INS_1_a2', 'gene_seq_check', 'ref ORF %d aa (gene %d aa)' % (orf_len(g1), 60734))

    r = arr_panel(V[('susan2_1189_C', 'findel_INS_1_a2')], 'susan2_1189_C', 'hmmsearch --cut_ga on the reconstructed gene', 'susan2_1189_C', evlen=6099)
    r = arr_panel(V[('susan_543_C', 'findel_INS_1')], 'susan_543_C', 'pfam_giant_domains.tsv', 'susan_543_C', evlen=1554)
    r = arr_panel(V[('susan2_1189_C', 'findel_INS_2_a3')], 'susan2_1189_C', 'hmmsearch --cut_ga on the reconstructed gene', 'susan_543_C', ctx_row='susan2_1189_C', evlen=1554)
    for p in PAN:
        k = p['key']
        if k in chk:
            n, fr, aa, pp = chk[k]
            p['frame'] = fr
            p['alt_orf_aa'] = n
            p['pos'] = pp
            p['unit_note'] = 'insert = %s x 1,515 bp unit' % ('%.2f' % (p['ins_bp'] / 1515))
            fact(k, 'frame', '%s; alt ORF from the start codon %s aa, first stop %s' % (fr, '{:,}'.format(n), 'none' if n < 0 else 'reached'))
    for p in PAN:
        p['ref_len'] = 4167

    # ------------------------------------------------------------------ susan2_1096_C INS_92 (192 bp tandem array)
    g = 'susan2_1096_C'
    s = genome(g)
    gt = genetab(g)
    gg = gt['g01008']
    gs, ge, strand, aa = int(gg['start']), int(gg['end']), gg['strand'], int(gg['aa'])
    strand = '+' if strand == '1' else '-'
    p92, ref, alt, info = vcf(g, 'findel_INS_92')
    ins = alt[1:]
    unit = s[p92:p92 + 192]  # array starts at POS+1
    best = min((edlib.align(ins, (unit[k:] + unit[:k]) * 2, mode='NW')['editDistance'], k) for k in range(192))
    fact('susan2_1096_C|INS_92', 'insert_vs_2_units', '%d edits over %d bp vs 2 x 192 bp unit (rotation %d)' % (best[0], len(ins), best[1]))
    arr0, arr1 = [int(x) for x in info['TANDEM_REPEAT'].split(':')[0].split('-')]
    fact('susan2_1096_C|INS_92', 'TANDEM_REPEAT', info['TANDEM_REPEAT'])
    nfull = (arr1 - arr0 + 1) // 192
    part = (arr1 - arr0 + 1) - nfull * 192
    LF, RF = 700, 700
    st, en, insg = gene_sense_edit(gs, ge, strand, p92 + 1, p92, ins)
    gs_ext = rc(s[gs - 1 - 6000:ge]) if strand == '-' else s[gs - 1:ge + 6000]
    n, fr, _ = frame_report(gs_ext, aa, st, en, insg)
    gnt = (ge - p92) if strand == '-' else (p92 - gs + 1)
    key = panel(V[(g, 'findel_INS_92')], type='INS', gene_label='g01008', gene_id='g01008', aa=aa, strand=strand, gene_nt=(ge - gs + 1), ev_aa0=gnt / 3,
                ev_aa1=gnt / 3, win_gnt0=0, win_gnt1=0, ins_bp=len(ins), pos=p92, kind='array_units', frame=fr, alt_orf_aa=n,
                unit_note='insert = 2 x 192 bp units of the adjacent array (%d edits)' % best[0], ref_len=LF + arr1 - arr0 + 1 + RF)
    # window in genome coordinates: [arr0 - LF, arr1 + RF]; INS at the array start edge
    ref_items = [('', 'flank', LF)] + [('', 'unit', 192)] * nfull + [('p', 'div', part)] + [('', 'flank', RF)]
    alt_items = [('', 'flank', LF), ('i2' if strand == '-' else 'i1', 'ins', 192), ('i1' if strand == '-' else 'i2', 'ins', 192)] + [('', 'unit', 192)] * nfull + [('p', 'div', part)] + [('', 'flank', RF)]
    flip = strand == '-'
    add_tracks(key, 'ref', number_units(ref_items, flip))
    add_tracks(key, 'alt', number_units(alt_items, flip))
    wlen = LF + (arr1 - arr0 + 1) + RF
    wg0 = (ge - (arr1 + RF) + 1) if flip else (arr0 - LF - gs + 1)
    for p in PAN:
        if p['key'] == key:
            p['win_gnt0'], p['win_gnt1'] = wg0, wg0 + wlen - 1
    fact(key, 'array', '%d full 192 bp units + %d bp partial at %d-%d; INS at POS %d (array start edge)' % (nfull, part, arr0, arr1, p92))
    fact(key, 'frame', '%s; alt ORF %d aa vs gene %d aa' % (fr, n, aa))
    for d, a0, a1 in pfam_of(g, 'g01008'):
        PF.append(dict(panel=key, pfam=d, aa_from=a0, aa_to=a1, source='pfam_giant_domains.tsv'))

    # ------------------------------------------------------------------ susan2_1096_C INS_88 (novel 363 bp)
    gg = gt['g00965']
    gs, ge = int(gg['start']), int(gg['end'])
    strand = '+' if gg['strand'] == '1' else '-'
    aa = int(gg['aa'])
    p88, ref, alt, info = vcf(g, 'findel_INS_88')
    ins = alt[1:]
    win = s[p88 - 5000:p88] + s[p88:p88 + 5000]
    d1 = edlib.align(ins, win, mode='HW')['editDistance']
    d2 = edlib.align(rc(ins), win, mode='HW')['editDistance']
    fact('susan2_1096_C|INS_88', 'novelty', 'best local alignment of the 363 bp insert in +-5 kb (both strands): %d edits (identity %.2f: unrelated sequence)' % (min(d1, d2), 1 - min(d1, d2) / len(ins)))
    # genome-wide hit (mappy asm20 on the whole contig, both strands)
    al = mappy.Aligner(seq=s, preset='asm20', k=11, w=5)
    hits = [(h.r_st, h.r_en, h.strand, h.mlen, h.blen) for h in al.map(ins)]
    fact('susan2_1096_C|INS_88', 'whole_contig_minimap2_asm20', 'hits of the insert: %s' % (hits if hits else 'none'))
    st, en, insg = gene_sense_edit(gs, ge, strand, p88 + 1, p88, ins)
    ext = rc(s[gs - 1 - 6000:ge]) if strand == '-' else s[gs - 1:ge + 6000]
    n, fr, _ = frame_report(ext, aa, st, en, insg)
    gnt = (ge - p88) if strand == '-' else (p88 - gs + 1)
    W = 1500
    key = panel(V[(g, 'findel_INS_88')], type='INS', gene_label='g00965', gene_id='g00965', aa=aa, strand=strand, gene_nt=ge - gs + 1, ev_aa0=gnt / 3, ev_aa1=gnt / 3,
                win_gnt0=gnt - W + 1, win_gnt1=gnt + W, ins_bp=len(ins), pos=p88, kind='novel_ins', frame=fr, alt_orf_aa=n,
                unit_note='novel insert (identity to the best +-5 kb hit %.2f, no whole-contig hit)' % (1 - min(d1, d2) / len(ins)), ref_len=2 * W)
    add_tracks(key, 'ref', [('L', 'flank', W), ('R', 'flank', W)], strand == '-')
    add_tracks(key, 'alt', [('L', 'flank', W), ('+%d' % len(ins), 'novel', len(ins)), ('R', 'flank', W)], strand == '-')
    fact(key, 'frame', '%s; alt ORF %d aa vs gene %d aa' % (fr, n, aa))
    fact(key, 'gene_pfam', 'none (g00965 has no Pfam GA hit)')

    # ------------------------------------------------------------------ susan2_1096_C DEL_87 (element of 86,440 bp, whole gene removed)
    gg = gt['g00965']
    pd_, ref, alt, info = vcf(g, 'findel_DEL_87')
    DS, DE = pd_ + 1, int(info['END'])
    FLK = 10000
    w0, w1 = DS - FLK, DE + FLK
    key = panel(V[(g, 'findel_DEL_87')], type='DEL', gene_label='g00965', gene_id='g00965', aa=aa, strand=strand, gene_nt=ge - gs + 1, ev_aa0=0, ev_aa1=aa,
                win_gnt0=0, win_gnt1=0, ins_bp=0, pos=pd_, kind='element_del', frame='whole gene removed (no frame question)', alt_orf_aa=0,
                unit_note='86,440 bp integrative element (large serine recombinase g00969) carrying the whole gene; deleted %d-%d' % (DS, DE), ref_len=w1 - w0 + 1)
    flip = strand == '-'
    add_tracks(key, 'ref', [('L', 'flank', DS - w0), ('el', 'removed', DE - DS + 1), ('R', 'flank', w1 - DE)], flip)
    add_tracks(key, 'alt', [('L', 'flank', DS - w0), ('R', 'flank', w1 - DE)], flip)
    for r_ in rd(D87):
        s_, e_ = int(r_['start']), int(r_['end'])
        if e_ < w0 or s_ > w1:
            continue
        s_, e_ = max(s_, w0), min(e_, w1)
        x0, x1 = (w1 - e_, w1 - s_ + 1) if flip else (s_ - w0, e_ - w0 + 1)
        st_ = r_['strand'] if not flip else ('+' if r_['strand'] == '-' else '-')
        pf = r_['pfam_ga']
        cls = 'giant' if r_['gid'] == 'g00965' else 'lsr' if 'Recombinase' in pf else 'tnp' if any(k in pf for k in ('DDE_Tnp', 'Transposase', 'DEDD_Tnp', 'UPF0236')) else 'inside' if r_['inside_element'] == '1' else 'flank'
        WG.append(dict(panel=key, gid=r_['gid'], start=x0, end=x1, strand=st_, cls=cls, pfam=pf))
    fact(key, 'element', 'DEL POS %d, END %d; genes of the table %s' % (pd_, DE, D87))
    fact(key, 'frame', 'g00965 (%d aa) lies wholly inside the element' % aa)

    # ------------------------------------------------------------------ susan2_1125_C
    g = 'susan2_1125_C'
    s = genome(g)
    gt = genetab(g)
    g98, g02 = gt['g00798'], gt['g00802']

    def gdat(gg):
        return int(gg['start']), int(gg['end']), ('+' if gg['strand'] == '1' else '-'), int(gg['aa'])

    gs, ge, strand, aa = gdat(g98)
    ext = s[gs - 1:ge + 6000]
    units = [r_ for r_ in rd(GI + 'units.csv') if r_['gene_key'] == 'susan2_1125_C|g00798|ref']
    # ---- INS_61 (+570 = 5 x 114 bp), array G7_A2 at gene nt 19153-20135
    p61, ref, alt, info = vcf(g, 'findel_INS_61')
    ins = alt[1:]
    gnt = p61 - gs + 1
    unit114 = s[gs - 1 + 19152:gs - 1 + 19152 + 114]
    e61 = min(edlib.align(ins, (unit114[k:] + unit114[:k]) * 5, mode='NW')['editDistance'] for k in range(114))
    st, en, insg = gene_sense_edit(gs, ge, '+', p61 + 1, p61, ins)
    n, fr, _ = frame_report(ext, aa, st, en, insg)
    fact('susan2_1125_C|INS_61', 'insert_vs_5_units', '%d edits over 570 bp vs 5 x 114 bp unit (best rotation)' % e61)
    fact('susan2_1125_C|INS_61', 'frame', '%s; alt ORF %d aa vs gene %d aa' % (fr, n, aa))
    A0, A1 = 19153, 20135
    WL, WR = 450, 450
    key = panel(V[(g, 'findel_INS_61')], type='INS', gene_label='g00798', gene_id='g00798', aa=aa, strand='+', gene_nt=ge - gs + 1, ev_aa0=gnt / 3, ev_aa1=gnt / 3,
                win_gnt0=A0 - WL, win_gnt1=A1 + WR, ins_bp=len(ins), pos=p61, kind='array_units', frame=fr, alt_orf_aa=n,
                unit_note='insert = 5 x 114 bp units of the array (%d edits); placed at Finddel POS inside unit 3 (phase 20), equivalent anywhere in the array' % e61,
                ref_len=A1 - A0 + 1 + WL + WR)
    ph = gnt - A0 + 1  # bases of the array before the insertion
    u_before = ph // 114
    rem = ph - u_before * 114
    ref_items = [('', 'flank', WL)] + [('', 'unit', 114)] * u_before + [('h1', 'unit', rem), ('h2', 'unit', 114 - rem)] + [('', 'unit', 114)] * (7 - u_before - 1) + [('p', 'div', 185), ('', 'flank', WR)]
    sp = 1 + u_before  # index of the first half of the split unit
    alt_items = ref_items[:sp + 1] + [('i%d' % (j + 1), 'ins', 114) for j in range(5)] + ref_items[sp + 1:]
    add_tracks(key, 'ref', number_units(ref_items, False))
    add_tracks(key, 'alt', number_units(alt_items, False))
    for d, a0, a1 in pfam_of(g, 'g00798'):
        PF.append(dict(panel=key, pfam=d, aa_from=a0, aa_to=a1, source='pfam_giant_domains.tsv'))
    key61 = key

    # ---- REP_63 (4,477 -> 2,913 bp)
    p63, ref, alt, info = vcf(g, 'findel_REP_63')
    a_, b_ = p63 + 1, p63 + len(ref) - 1
    ins = alt[1:]
    st, en, insg = gene_sense_edit(gs, ge, '+', a_, b_, ins)
    n, fr, _ = frame_report(ext, aa, st, en, insg)
    gn0, gn1 = a_ - gs + 1, b_ - gs + 1
    fact('susan2_1125_C|REP_63', 'frame', '%s; alt ORF %d aa vs gene %d aa (removed gene nt %d-%d = aa %d-%d)' % (fr, n, aa, gn0, gn1, gn0 // 3 + 1, gn1 // 3 + 1))
    # identity of removed vs inserted (global, edlib)
    e63 = edlib.align(s[a_ - 1:b_], ins, mode='NW')['editDistance']
    fact('susan2_1125_C|REP_63', 'removed_vs_inserted', 'global edit distance %d (identity %.2f over max length)' % (e63, 1 - e63 / max(len(ins), b_ - a_ + 1)))
    LFt = 2500
    key = panel(V[(g, 'findel_REP_63')], type='REP', gene_label='g00798', gene_id='g00798', aa=aa, strand='+', gene_nt=ge - gs + 1, ev_aa0=gn0 / 3, ev_aa1=gn1 / 3,
                win_gnt0=gn0 - LFt, win_gnt1=gn1 + LFt, ins_bp=len(ins), pos=p63, kind='replace', frame=fr, alt_orf_aa=n,
                unit_note='removed 4,477 bp replaced by 2,913 bp, net %+d bp; the two sequences share %.0f %% identity (global), not repeat-derived' % (len(ins) - (b_ - a_ + 1), 100 * (1 - e63 / max(len(ins), b_ - a_ + 1))),
                ref_len=2 * LFt + b_ - a_ + 1)
    add_tracks(key, 'ref', [('L', 'flank', LFt), ('rem', 'removed', b_ - a_ + 1), ('R', 'flank', LFt)])
    add_tracks(key, 'alt', [('L', 'flank', LFt), ('rep', 'repl', len(ins)), ('R', 'flank', LFt)])
    for d, a0, a1 in pfam_of(g, 'g00798'):
        PF.append(dict(panel=key, pfam=d, aa_from=a0, aa_to=a1, source='pfam_giant_domains.tsv'))
    wgs = [(int(r_['start']), int(r_['end']), r_['strand'], r_['gid']) for r_ in gt.values()]
    wlo, whi = a_ - LFt, b_ + LFt
    for s_, e_, st_, gid in wgs:
        if e_ < wlo or s_ > whi:
            continue
        WG.append(dict(panel=key, gid=gid, start=max(s_, wlo) - wlo, end=min(e_, whi) - wlo + 1, strand='+' if st_ == '1' else '-', cls='giant' if gid == 'g00798' else 'flank', pfam=''))

    # ---- INS_62_a1 (+126 = 6 x 21 bp), arrays G7_A3 / G7_A4 (21 bp period)
    p62, ref, alt, info = vcf(g, 'findel_INS_62_a1')
    ins = alt[1:]
    gnt = p62 - gs + 1
    e62 = edlib.align(ins, s[p62 - 400:p62 + 400], mode='HW')['editDistance']
    loc = edlib.align(ins, s[p62 - 400:p62 + 400], mode='HW', task='locations')['locations'][0]
    fact('susan2_1125_C|INS_62_a1', 'insert_vs_array', 'best local alignment in +-400 bp: %d edits over 126 bp (identity %.2f) at %d-%d = the 126 bp array G7_A4 (gene nt 21163-21288, 21 bp period, 84 %% match)' % (e62, 1 - e62 / 126, loc[0] + p62 - 400 + 1, loc[1] + p62 - 400 + 1))
    st, en, insg = gene_sense_edit(gs, ge, '+', p62 + 1, p62, ins)
    n, fr, _ = frame_report(ext, aa, st, en, insg)
    fact('susan2_1125_C|INS_62_a1', 'frame', '%s; alt ORF %d aa vs gene %d aa' % (fr, n, aa))
    fact('susan2_1125_C|INS_62_a1', 'hap', 'VCF HAP=H5 with findel_INS_61 (HAP_MEMBERS): the +570 bp and +126 bp are on one haplotype; INS_62 lies %d bp downstream of the array end' % (gnt - 20135))
    W0, W1 = 20600, 21800
    B0, B1 = 21163, 21288
    key = panel(V[(g, 'findel_INS_62_a1')], type='INS', gene_label='g00798', gene_id='g00798', aa=aa, strand='+', gene_nt=ge - gs + 1, ev_aa0=gnt / 3, ev_aa1=gnt / 3,
                win_gnt0=W0, win_gnt1=W1, ins_bp=len(ins), pos=p62, kind='array_units', frame=fr, alt_orf_aa=n,
                unit_note='insert = 6 x 21 bp units of the adjacent 126 bp array G7_A4 (%d edits); same haplotype H5 as INS_61' % e62, ref_len=W1 - W0 + 1)
    ph = gnt - B0 + 1
    u0 = ph // 21
    r0 = ph - u0 * 21
    assert r0
    ref_items = [('', 'flank', B0 - W0)] + [('', 'unit', 21)] * u0 + [('h1', 'unit', r0), ('h2', 'unit', 21 - r0)] + [('', 'unit', 21)] * (6 - u0 - 1) + [('', 'flank', W1 - B1)]
    spl = 1 + u0
    alt_items = ref_items[:spl + 1] + [('i%d' % (j + 1), 'ins', 21) for j in range(6)] + ref_items[spl + 1:]
    add_tracks(key, 'ref', number_units(ref_items, False))
    add_tracks(key, 'alt', number_units(alt_items, False))
    for d, a0, a1 in pfam_of(g, 'g00798'):
        PF.append(dict(panel=key, pfam=d, aa_from=a0, aa_to=a1, source='pfam_giant_domains.tsv'))
    fact(key, 'window', 'gene nt %d-%d of g00798; array G7_A3 (21 bp x3, 20861-20923) lies in the window but is not drawn as units' % (W0, W1))

    # ---- DEL_64 (33,194 bp inside g00802)
    gs2, ge2, strand2, aa2 = gdat(g02)
    ext2 = s[gs2 - 1:ge2 + 6000]
    p64, ref, alt, info = vcf(g, 'findel_DEL_64')
    a_, b_ = p64 + 1, int(info['END'])
    st, en, insg = gene_sense_edit(gs2, ge2, '+', a_, b_, '')
    n, fr, _ = frame_report(ext2, aa2, st, en, insg)
    gn0, gn1 = a_ - gs2 + 1, b_ - gs2 + 1
    fact('susan2_1125_C|DEL_64', 'frame', '%s; alt ORF %d aa vs gene %d aa (removed gene nt %d-%d = aa %d-%d); HOMLEN %s' % (fr, n, aa2, gn0, gn1, gn0 // 3 + 1, gn1 // 3 + 1, info.get('HOMLEN')))
    LF, RF = 9000, 4000
    key = panel(V[(g, 'findel_DEL_64')], type='DEL', gene_label='g00802', gene_id='g00802', aa=aa2, strand='+', gene_nt=ge2 - gs2 + 1, ev_aa0=gn0 / 3, ev_aa1=gn1 / 3,
                win_gnt0=gn0 - LF, win_gnt1=gn1 + RF, ins_bp=0, pos=p64, kind='del', frame=fr, alt_orf_aa=n,
                unit_note='33,194 bp deleted; both breakpoints 10-22 kb from the diverged 321 bp array of g00802 (no repeat at the junction; HOMLEN %s)' % info.get('HOMLEN'), ref_len=LF + RF + b_ - a_ + 1)
    add_tracks(key, 'ref', [('L', 'flank', LF), ('rem', 'removed', b_ - a_ + 1), ('R', 'flank', RF)])
    add_tracks(key, 'alt', [('L', 'flank', LF), ('R', 'flank', RF)])
    for d, a0, a1 in pfam_of(g, 'g00802'):
        PF.append(dict(panel=key, pfam=d, aa_from=a0, aa_to=a1, source='pfam_giant_domains.tsv'))
    wlo, whi = a_ - LF, b_ + RF
    for s_, e_, st_, gid in wgs:
        if e_ < wlo or s_ > whi:
            continue
        WG.append(dict(panel=key, gid=gid, start=max(s_, wlo) - wlo, end=min(e_, whi) - wlo + 1, strand='+' if st_ == '1' else '-', cls='giant' if gid == 'g00802' else 'flank', pfam=''))

    # ---- BND_65 (one-sided junction, right side unresolved)
    p65, ref, alt, info = vcf(g, 'findel_BND_65')
    tail = alt[1:].rstrip('.')
    gnt = p65 - gs2 + 1
    # does the gene's reading frame continue into the novel tail?
    cont = ext2[:gnt] + tail
    n = orf_len(cont)
    fact('susan2_1125_C|BND_65', 'orf_into_tail', 'g00802 read to the junction (nt %d) then into the novel tail: first stop after %d aa (junction at aa %.0f; tail %d nt = %.0f codons)' % (gnt, n, gnt / 3, len(tail), len(tail) / 3))
    # stops of the tail in the three forward frames (a coding tail has none in the gene's frame)
    fr_stops = [sum(1 for i in range(f, len(tail) - 2, 3) if CODON.get(tail[i:i + 3], 'X') == '*') for f in range(3)]
    f0 = (-gnt) % 3
    fact('susan2_1125_C|BND_65', 'tail_stops_by_frame', 'stops in the three forward frames of the %d bp tail: %s (gene frame = offset %d: %d stops in %d codons)' % (len(tail), fr_stops, f0, fr_stops[f0], len(tail) // 3))
    al = mappy.Aligner(seq=s, preset='asm20', k=11, w=5)
    hits = [(h.r_st + 1, h.r_en, '+' if h.strand == 1 else '-', h.mlen, h.blen) for h in al.map(tail) if h.blen >= 100]
    hits2 = [(h.r_st + 1, h.r_en, '+' if h.strand == 1 else '-', h.mlen, h.blen) for h in al.map(tail[:1229])]
    fact('susan2_1125_C|BND_65', 'tail_vs_own_contig', 'minimap2 asm20 of the %d bp tail: %s; first 1,229 bp: %s' % (len(tail), hits if hits else 'no hit >= 100 bp', hits2 if hits2 else 'no hit'))
    known = int(re.search(r'novel:(\d+)', info['STATUS']).group(1))
    LF, RF = 3000, 4500
    key = panel(V[(g, 'findel_BND_65')], type='BND', gene_label='g00802', gene_id='g00802', aa=aa2, strand='+', gene_nt=ge2 - gs2 + 1, ev_aa0=gnt / 3, ev_aa1=gnt / 3,
                win_gnt0=gnt - LF + 1, win_gnt1=gnt + RF, ins_bp=len(tail), pos=p65, kind='bnd', frame='one-sided junction (single breakend, R side)', alt_orf_aa=n,
                unit_note='SUPPORT %s (L %s / R %s), AF %s; novel tail %d bp (%d bp from reads, rest by one-sided walk); inside the DEL_64 span %d-%d; partner unresolved' % (info['SUPPORT'], info['SUPPORT_L'], info['SUPPORT_R'], info['AF'], len(tail), known, 836781, 869974),
                ref_len=LF + RF)
    add_tracks(key, 'ref', [('L', 'flank', LF), ('R', 'flank', RF)])
    add_tracks(key, 'alt', [('L', 'flank', LF), ('tail', 'novel', known), ('walk', 'walk', len(tail) - known), ('?', 'unres', 600)])
    for d, a0, a1 in pfam_of(g, 'g00802'):
        PF.append(dict(panel=key, pfam=d, aa_from=a0, aa_to=a1, source='pfam_giant_domains.tsv'))
    wlo, whi = p65 - LF + 1, p65 + RF
    for s_, e_, st_, gid in wgs:
        if e_ < wlo or s_ > whi:
            continue
        WG.append(dict(panel=key, gid=gid, start=max(s_, wlo) - wlo, end=min(e_, whi) - wlo + 1, strand='+' if st_ == '1' else '-', cls='giant' if gid == 'g00802' else 'flank', pfam=''))
    # DEL_64 span in the BND window (context band)
    PAN[-1]['unit_note'] += '; the tail is open in the gene frame (%d stops in %d codons; %d and %d stops in the other two frames)' % (fr_stops[f0], len(tail) // 3, fr_stops[(f0 + 1) % 3], fr_stops[(f0 + 2) % 3])
    fact(key, 'del64_span_in_window', 'window %d-%d lies wholly inside DEL_64 836781-869974' % (wlo, whi))

    # ------------------------------------------------------------------ write
    def dump(name, rows):
        keys = []
        for r_ in rows:
            for k in r_:
                if k not in keys:
                    keys.append(k)
        with open(pre + name + '.csv', 'w', newline='') as fo:
            w = csv.DictWriter(fo, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)

    for p in PAN:
        p['rank'] = int(p['rank'])
    dump('panels', PAN)
    dump('pfam', PF)
    dump('tracks', TR)
    dump('wgenes', WG)
    dump('facts', FA)
    for r_ in FA:
        print('%-26s %-30s %s' % (r_['panel'], r_['item'], r_['value']))


main()
