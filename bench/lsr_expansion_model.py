#!/usr/bin/env python
"""Do the CPR LSR integrative elements fit the IS110 "local expansion" model?  (shuai, 2026-11-16)

Model tested (IS110 manuscript): (A) DNA acquired next to a conserved recombinase module, boundaries re-using an
authentic element end; (B) tandem non-coding repeat units; (C) tandem complete units; (D / E) statistics: boundaries
of internal segments / repeat units match ONE of the two authentic ends of the element far above a shuffled control.

Usage (python of env finddel, <= 4 threads, login node):
  P=/home/shuaiw/miniconda3/envs/finddel/bin/python
  $P bench/lsr_expansion_model.py prep        # nodes (record sides of the CPR genomes), contexts, orientation
  $P bench/lsr_expansion_model.py loci        # loci (records within 2 kb of an LSR element record), pair relations
  $P bench/lsr_expansion_model.py stats       # statistics D: boundary windows vs element ends, observed / permuted / shuffled
  $P bench/lsr_expansion_model.py modeB       # statistics E + tandem units
  $P bench/lsr_expansion_model.py modeC       # elements / loci with >= 2 LSR genes
  $P bench/lsr_expansion_model.py invjunction # internal inverted junction of the scars report vs end re-use

Outputs: /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16/expansion/<step>/*.tsv
All coordinates are 1-based closed (genome = assembly FASTA of the genome; ctx = the 5 kb | element | 5 kb context
sequence of a record side).  A boundary "after base b" is the point between ctx base b and b+1.

DEFINITIONS FIXED BEFORE LOOKING AT RESULTS (not tuned afterwards)
  window half-width n = 25 and n = 50 around a boundary (2n nt: n nt on each side).
  END WINDOWS of an element (ctx coordinates): "start end" = ctx[es-n .. es+n-1] (boundary before es), "end end"
    = ctx[ee-n+1 .. ee+n] (boundary after ee).  attP = ctx[ee-n+1..ee] + ctx[es..es+n-1] (circle junction, the
    boundary between element end and element start), attB = ctx[es-n..es-1] + ctx[ee+1..ee+n] (empty site).
  MATCH of a boundary window against an end window (both strands): an ungapped diagonal window of 20 nt with >= 17
    identities (>= 85 %), overlapping within 10 nt of the boundary index in BOTH windows ("anchored").
  WEAK: no such 20-nt window, but a 12-nt window with >= 11 identities, same anchoring (12 to 19 nt).
  Per pair (element E, segment S): S has 1 or 2 internal boundaries; LD / RD = the two ends of E.  An end is
    "matched" when >= 1 boundary of S matches it (strong).  Categories: both match / LD only / RD only /
    weak (no strong match, >= 1 weak match to any end) / both diverge.
  LD / RD convention: LD = the end of E PROXIMAL to the LSR start codon (the "5' end" upstream of the LSR gene),
    RD = the DISTAL end; the alternative axis is the tRNA-proximal / tRNA-distal end.  The mapping to the IS110 labels
    is arbitrary and only fixed here; results are shown on both axes.
  NULLS: (1) label permutation: each S is paired with the end windows of a RANDOM OTHER element (1,000 permutations,
    seed 20261116), same classification; (2) dinucleotide-shuffled boundary windows (200 shuffles per window).
"""
import os, sys, re, json, math, random, subprocess, itertools, collections
import numpy as np
import pandas as pd

ROOT = '/groups/banfield/projects/multienv/findel'
INP = f'{ROOT}/lsr_rna_scar/2026-11-16/input'
SCARS = f'{ROOT}/lsr_rna_scar/2026-11-16/scars'
REL = f'{ROOT}/release/complete_indels_2026-11-16'
SIDES = f'{ROOT}/release/indel_mobility_gene_2026-11-16_sides'
OUT = f'{ROOT}/lsr_rna_scar/2026-11-16/expansion'
SEED = 20261116
GAP = 2000          # records within 2 kb of each other form a locus
THREADS = 4

COMP = str.maketrans('ACGTacgtN', 'TGCAtgcaN')


def rc(s):
    return s.translate(COMP)[::-1]


def od(step):
    d = f'{OUT}/{step}'
    os.makedirs(d, exist_ok=True)
    return d


def read_fasta(path, keep=None):
    seqs = {}
    name = None
    buf = []
    with open(path) as fh:
        for line in fh:
            if line[0] == '>':
                if name is not None and (keep is None or name in keep):
                    seqs[name] = ''.join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                if keep is None or name in keep:
                    buf.append(line.strip())
        if name is not None and (keep is None or name in keep):
            seqs[name] = ''.join(buf).upper()
    return seqs


def write_fasta(path, seqs):
    with open(path, 'w') as fh:
        for k, v in seqs.items():
            fh.write(f'>{k}\n{v}\n')


# ----------------------------------------------------------------------------------------------- prep
def cmd_prep():
    d = od('prep')
    a = pd.read_csv(f'{REL}/complete_indels_ge500bp.tsv', sep='\t', low_memory=False)
    cg = set(pd.read_csv(f'{INP}/cpr_genomes.tsv', sep='\t').genome_id)
    a = a[a.genome_id.isin(cg)].copy()
    r = pd.read_csv(f'{SIDES}/records.tsv', sep='\t')
    r = r[r.genome_id.isin(cg)]
    m = pd.read_csv(f'{SIDES}/context_meta.tsv', sep='\t')
    n = r.merge(m[['rec', 'left_flank', 'right_flank', 'element_len', 'att_core']], on='rec')
    n = n.merge(a[['record_uid', 'contig', 'start', 'end', 'vcf_pos', 'vcf_end', 'event_bp', 'removed_bp', 'inserted_bp',
                   'support', 'af', 'genome_fasta']].rename(columns={'support': 'support_n'}), on='record_uid')
    n['gstart'] = np.where(n.type == 'INS', n.vcf_pos, n.start)
    n['gend'] = np.where(n.type == 'INS', n.vcf_pos, n.end)
    n['el_ctx_start'] = n.left_flank + 1
    n['el_ctx_end'] = n.left_flank + n.element_len
    n['is_lsr'] = (n.class_in_element == 'LSR').astype(int)
    lg = pd.read_csv(f'{INP}/lsr_genes.tsv', sep='\t')
    lg = lg[lg.place == 'in_element'].sort_values(['rec', 'ctx_start'])
    first = lg.groupby('rec').first()
    n = n.merge(first[['ctx_start', 'ctx_end', 'strand', 'aa_len']].rename(
        columns={'ctx_start': 'lsr_ctx_start', 'ctx_end': 'lsr_ctx_end', 'strand': 'lsr_strand', 'aa_len': 'lsr_aa'}),
        left_on='rec', right_index=True, how='left')
    # proximal end = end of the element on the side of the LSR start codon
    n['lsr_prox'] = np.where(n.lsr_strand == '+', 'start', np.where(n.lsr_strand == '-', 'end', ''))
    et = pd.read_csv(f'{SIDES}/empty_trna.tsv', sep='\t')
    et['mid'] = (et.begin + et.end) / 2
    nm = n.set_index('rec').tRNA.to_dict()
    side = {}
    for rec, g in et.groupby('rec'):
        want = nm.get(rec, '')
        gg = g
        if isinstance(want, str) and want.startswith('tRNA-') and '(' in want:
            aa = want.split('-')[1].split('(')[0]
            ac = want.split('(')[1].rstrip(')')
            g2 = g[(g.type == aa) & (g.anticodon == ac)]
            if len(g2):
                gg = g2
        gg = gg.assign(dist=(gg.mid - 300.5).abs()).sort_values('dist').iloc[0]
        side[rec] = 'start' if gg.mid <= 300.5 else 'end'   # window junction 300|301: tRNA left = next to element start
    n['trna_end'] = n.rec.map(side).fillna('')
    n.to_csv(f'{d}/nodes.tsv', sep='\t', index=False)
    keep = set(n.rec)
    seqs = read_fasta(f'{SIDES}/context.fna', keep)
    write_fasta(f'{d}/ctx.fna', seqs)
    print('nodes', len(n), 'uids', n.record_uid.nunique(), 'LSR nodes', n.is_lsr.sum(), 'ctx seqs', len(seqs))
    print('with LSR orientation', (n.lsr_prox != '').sum(), 'with tRNA side', (n.trna_end != '').sum())


def load_nodes():
    n = pd.read_csv(f'{OUT}/prep/nodes.tsv', sep='\t', keep_default_na=False, low_memory=False)
    for c in ['gstart', 'gend', 'el_ctx_start', 'el_ctx_end', 'element_len', 'left_flank', 'right_flank', 'is_lsr']:
        n[c] = pd.to_numeric(n[c])
    return n


def load_ctx():
    return read_fasta(f'{OUT}/prep/ctx.fna')


# ----------------------------------------------------------------------------------------------- loci
def make_loci(n):
    """Single linkage of ALL records (uid level) of a contig within GAP bp, kept when >= 1 LSR element record."""
    u = n.groupby('record_uid').agg(genome_id=('genome_id', 'first'), contig=('contig', 'first'), type=('type', 'first'),
                                    gstart=('gstart', 'first'), gend=('gend', 'first'), lsr=('is_lsr', 'max'),
                                    classes=('class_in_element', lambda s: ','.join(sorted(set(s))))).reset_index()
    loci = []
    for (g, c), d in u.groupby(['genome_id', 'contig']):
        if not d.lsr.any():
            continue
        d = d.sort_values(['gstart', 'gend'])
        cur = None
        for x in d.itertuples():
            if cur is not None and x.gstart - cur['e'] - 1 <= GAP:
                cur['u'].append(x.record_uid)
                cur['e'] = max(cur['e'], x.gend)
            else:
                if cur is not None:
                    loci.append(cur)
                cur = {'genome_id': g, 'contig': c, 's': x.gstart, 'e': x.gend, 'u': [x.record_uid]}
        loci.append(cur)
    L = pd.DataFrame(loci)
    lsr_u = set(u[u.lsr == 1].record_uid)
    L = L[L.u.map(lambda us: any(x in lsr_u for x in us))].reset_index(drop=True)
    L['locus'] = [f'L{i:04d}' for i in range(len(L))]
    L['n_records'] = L.u.map(len)
    return L, u


def map_pair(A_ctx, B_el, preset='asm20'):
    import mappy
    al = mappy.Aligner(seq=A_ctx, preset=preset, best_n=5)
    return [(h.r_st + 1, h.r_en, h.q_st + 1, h.q_en, h.strand, h.mlen / max(1, h.blen)) for h in al.map(B_el)]


def merge_blocks(bl, maxgap=200):
    out = []
    for s, e in sorted(bl):
        if out and s - out[-1][1] - 1 <= maxgap:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def relation(A, B, ctx, nb):
    """Frame = context of A.  Map the ELEMENT of B onto A's context: coverage of B, where it falls (A element /
    flank), and the uncovered stretches (>= 200 bp) of A's element = segments that B lacks."""
    a, b = nb[A], nb[B]
    sa, ea = int(a.el_ctx_start), int(a.el_ctx_end)
    Bel = ctx[B][int(b.el_ctx_start) - 1:int(b.el_ctx_end)]
    hits = [h for h in map_pair(ctx[A], Bel) if h[5] >= 0.8 and (h[3] - h[2] + 1) >= 100]
    if not hits:
        return None
    qcov = merge_blocks([(h[2], h[3]) for h in hits], 0)
    cov_b = sum(e - s + 1 for s, e in qcov) / len(Bel)
    full = [h for h in hits if (h[3] - h[2] + 1) >= 0.8 * len(Bel)]
    if full:           # B maps as a whole: one placement per hit (several = B is a repeat in A's context)
        place = merge_blocks([(h[0], h[1]) for h in full], 0)
    else:              # B maps in pieces (an insertion inside B or a rearrangement): one placement over the chain
        place = merge_blocks([(h[0], h[1]) for h in hits], 200)
    # keep placements located at the element or in flanks of A (all of them), report where each falls
    r_in = sum(max(0, min(e, ea) - max(s, sa) + 1) for s, e in place)
    r_tot = sum(e - s + 1 for s, e in place)
    in_el = r_in / max(1, r_tot)
    segs = []
    if len(place) == 1 and in_el >= 0.5 and cov_b >= 0.5:
        cur = sa
        for s, e in place:
            s2, e2 = max(s, sa), min(e, ea)
            if s2 - cur >= 200:
                segs.append((cur, s2 - 1))
            cur = max(cur, e2 + 1)
        if ea - cur + 1 >= 200:
            segs.append((cur, ea))
    return dict(A=A, B=B, cov_B=round(cov_b, 3), frac_in_Aelement=round(in_el, 3), place=place, A_el_start=sa, A_el_end=ea,
                segs=segs, aligned_ident=round(float(np.mean([h[5] for h in hits])), 3), n_place=len(place),
                where=('in_element' if in_el >= 0.8 else ('flank' if in_el <= 0.2 else 'straddles')))


def cmd_loci():
    d = od('loci')
    n = load_nodes()
    ctx = load_ctx()
    L, u = make_loci(n)
    nb = {r.rec: r for r in n.itertuples()}
    uid_recs = n.groupby('record_uid').rec.apply(list).to_dict()
    ui = u.set_index('record_uid')
    rows = []
    for l in L.itertuples():
        for uid in l.u:
            x = ui.loc[uid]
            rows.append(dict(locus=l.locus, genome_id=l.genome_id, contig=l.contig, n_records=l.n_records, record_uid=uid,
                             type=x.type, genome_start=x.gstart, genome_end=x.gend, classes=x.classes, is_lsr=x.lsr,
                             recs=','.join(uid_recs[uid])))
    S = pd.DataFrame(rows)
    S.to_csv(f'{d}/locus_records.tsv', sep='\t', index=False)
    L.drop(columns=['u']).assign(uids=L.u.map(';'.join)).to_csv(f'{d}/loci.tsv', sep='\t', index=False)
    print('loci', len(L), 'records in loci', len(S), 'size distribution', sorted(collections.Counter(L.n_records).items()))
    pr = []
    for l in L[L.n_records >= 2].itertuples():
        uids = l.u
        pairs = [(x, y) for x in uids for y in uids if x != y]
        if len(uids) > 12:
            pairs = [(x, y) for x, y in pairs
                     if ui.loc[x].gstart - GAP <= ui.loc[y].gend and ui.loc[y].gstart - GAP <= ui.loc[x].gend
                     and (ui.loc[x].lsr or ui.loc[y].lsr)]
        for x, y in pairs:
            best = None
            for ra in uid_recs[x]:
                for rb in uid_recs[y]:
                    rel = relation(ra, rb, ctx, nb)
                    if rel is None:
                        continue
                    score = rel['cov_B'] * (1 if rel['where'] == 'in_element' else 0.5)
                    if best is None or score > best[0]:
                        best = (score, rel)
            if best is not None:
                rel = best[1]
                pr.append(dict(locus=l.locus, uid_A=x, uid_B=y, recA=rel['A'], recB=rel['B'], cov_B_by_A=rel['cov_B'],
                               B_where_in_A=rel['where'], frac_in_A_element=rel['frac_in_Aelement'],
                               aln_ident=rel['aligned_ident'], A_el_ctx=f"{rel['A_el_start']}-{rel['A_el_end']}",
                               B_blocks_in_A_ctx=';'.join(f'{x}-{y}' for x, y in rel['place']), n_placements=rel['n_place'],
                               segs_of_A_not_in_B=';'.join(f'{s}-{e}' for s, e in rel['segs'])))
    P = pd.DataFrame(pr)
    P.to_csv(f'{d}/pair_relations.tsv', sep='\t', index=False)
    print('pair relations', len(P))
    if len(P):
        print(P.B_where_in_A.value_counts())


# ----------------------------------------------------------------------------------------------- match engine
_LUT = np.full(256, 4, np.uint8)
for _i, _c in enumerate('ACGT'):
    _LUT[ord(_c)] = _i


def enc(s):
    return _LUT[np.frombuffer(s.encode(), dtype=np.uint8)]


def enc_rc(x):
    return np.where(x < 4, 3 - x, 4)[::-1].astype(np.uint8)


_MASKS = {}


def anchor_mask(m, n, w):
    """start positions of a w-window that overlaps the 20 positions n-10 .. n+9 around the boundary (0-based)."""
    key = (m, n, w)
    if key not in _MASKS:
        L = m - w + 1
        i = np.arange(L)
        ok = (i <= n + 9) & (i + w - 1 >= n - 10)
        _MASKS[key] = ok[:, None] & ok[None, :]
    return _MASKS[key]


def diag_best(M, w):
    L1, L2 = M.shape[0] - w + 1, M.shape[1] - w + 1
    S = np.zeros((L1, L2), np.int16)
    for k in range(w):
        S += M[k:k + L1, k:k + L2]
    return S


def match_class(Q, T, n):
    """2 = strong (20 nt, >= 17 identities, anchored in both windows, either strand), 1 = weak (12 nt, >= 11), 0."""
    m = len(Q)
    best = 0
    valid = (Q < 4)[:, None]
    for Tt in (T, enc_rc(T)):
        M = ((Q[:, None] == Tt[None, :]) & valid).astype(np.int16)
        S20 = diag_best(M, 20)
        if (S20[anchor_mask(m, n, 20)] >= 17).any():
            return 2
        if best < 1:
            S12 = diag_best(M, 12)
            if (S12[anchor_mask(m, n, 12)] >= 11).any():
                best = 1
    return best


def longest_exact_anchored(Q, T, n):
    """longest exact identical run (both strands) that overlaps the 20 boundary positions in both windows."""
    m = len(Q)
    best = 0
    for Tt in (T, enc_rc(T)):
        M = ((Q[:, None] == Tt[None, :]) & (Q < 4)[:, None])
        for off in range(-(m - 1), m):
            dg = np.diagonal(M, offset=off)
            if not dg.any():
                continue
            i0 = max(0, -off)          # query index of dg[0]
            j0 = max(0, off)
            run = 0
            for k, v in enumerate(dg):
                if v:
                    run += 1
                    qs, qe = i0 + k - run + 1, i0 + k
                    ts, te = j0 + k - run + 1, j0 + k
                    if run > best and qe >= n - 10 and qs <= n + 9 and te >= n - 10 and ts <= n + 9:
                        best = run
                else:
                    run = 0
    return best


def end_windows(ctx_seq, es, ee, n):
    """windows (strings, 2n) of an element: 'start' end, 'end' end, attP, attB.  1-based closed ctx coordinates."""
    L = len(ctx_seq)
    def sl(a, b):   # 1-based closed, padded with N
        s = ''
        if a < 1:
            s += 'N' * (1 - a)
            a = 1
        s += ctx_seq[a - 1:min(b, L)]
        if b > L:
            s += 'N' * (b - L)
        return s
    return {'start_el': 'N' * n + sl(es, es + n - 1), 'end_el': sl(ee - n + 1, ee) + 'N' * n,
            'start': sl(es - n, es + n - 1), 'end': sl(ee - n + 1, ee + n),
            'attP': sl(ee - n + 1, ee) + sl(es, es + n - 1), 'attB': sl(es - n, es - 1) + sl(ee + 1, ee + n)}


def boundary_window(ctx_seq, b, n, mask_side=None):
    """window around the boundary AFTER ctx base b (between b and b+1); mask_side 'left' / 'right' replaces that half by N."""
    L = len(ctx_seq)
    left = ctx_seq[max(0, b - n):b]
    left = 'N' * (n - len(left)) + left
    right = ctx_seq[b:b + n]
    right = right + 'N' * (n - len(right))
    if mask_side == 'left':
        left = 'N' * n
    if mask_side == 'right':
        right = 'N' * n
    return left + right


def gene_classes():
    """protein -> class (SR / TYR / IS / other) from the mobility HMM domain tables (best domain by score)."""
    cls = {}
    sc = {}
    def cl(dom):
        if dom in ('Resolvase', 'Recombinase', 'Zn_ribbon_recom') or re.fullmatch(r'c\d_n1ser', dom):
            return 'SR'
        if dom.startswith('Phage_int') or dom.startswith('Arm-DNA') or dom.startswith('Int') or dom == 'Integron' or dom == 'Xer':
            return 'TYR'
        if dom.startswith(('DDE', 'rve', 'Transposase', 'DEDD', 'Y1_Tnp', 'TnpB', 'IstB', 'DUF772', 'DUF4096', 'LZ_Tnp', 'Zn_Tnp', 'HTH_Tnp', 'huh', 'Casposons', 'RitA', 'RitB', 'RitC', 'TnpA', 'TnpR')):
            return 'IS'
        return 'other'
    for f in ('mob.domtbl', 'promge.domtbl'):
        for line in open(f'{SIDES}/{f}'):
            if line[0] == '#':
                continue
            x = line.split()
            p, dom, score = x[0], x[3], float(x[7])
            c = cl(dom)
            if c == 'other':
                continue
            if p not in sc or score > sc[p]:
                sc[p] = score
                cls[p] = c
    return cls


def element_genes(recs):
    g = pd.read_csv(f'{SIDES}/context_genes.tsv', sep='\t', usecols=['rec', 'protein', 'start', 'end', 'strand', 'class', 'aa_len'])
    g = g[g.rec.isin(recs)]
    gc = gene_classes()
    g['gclass'] = g.protein.map(gc).fillna('none')
    return g


# ----------------------------------------------------------------------------------------------- populations
def seg_boundaries_and_annot(P, nb, ctx, genes):
    """nested relation rows (B inside A, A has segments B lacks) -> one row per segment."""
    rows = []
    P = P[(P.B_where_in_A == 'in_element') & (P.cov_B_by_A >= 0.8)]
    gi = {r: d for r, d in genes.groupby('rec')}
    seen = set()
    for r in P.itertuples():
        a, b = nb[r.recA], nb[r.recB]
        sa, ea = int(a.el_ctx_start), int(a.el_ctx_end)
        pls = [tuple(map(int, x.split('-'))) for x in r.B_blocks_in_A_ctx.split(';')]
        pls = [(x, y) for x, y in pls if min(y, ea) - max(x, sa) + 1 > 0]
        bf, bl = pls[0]
        frac = (min(bl, ea) - max(bf, sa) + 1) / (ea - sa + 1)
        touches_end = len(pls) == 1 and frac >= 0.25 and (abs(bf - sa) <= 25 or abs(bl - ea) <= 25)
        # RULE CHANGE (stated in the report, made once after the first pass): B is the conserved module and A = B + X
        # when B covers >= 50 % of A OR (>= 25 % and B sits at one end of A).  First pass: >= 50 % only, which classed the known
        # E016 8.8 kb + 9.6 kb unit element (B covers 48 %) as a nested piece.
        if len(pls) == 1 and (frac >= 0.5 or touches_end):      # B is the conserved module, A = B + extra segments
            items = [(tuple(map(int, sg.split('-'))), 'extension') for sg in str(r.segs_of_A_not_in_B).split(';')
                     if isinstance(r.segs_of_A_not_in_B, str)]
        else:                # B is a piece of A (one record per placement if it is a repeat): the segment is B itself
            items = [((max(x, sa), min(y, ea)), 'nested_piece') for x, y in pls]
        for (s, e), kind in items:
            key = (r.recA, r.recB, s, e)
            if key in seen:
                continue
            seen.add(key)
            tol = 25
            ls, le = abs(s - sa) <= tol, abs(e - ea) <= tol
            term = 'whole' if ls and le else ('left' if ls else ('right' if le else 'internal'))
            # gene content of the segment (element coordinates = ctx - el_start + 1)
            gs = gi.get(r.recA)
            cls_in = []
            if gs is not None:
                x = gs[(gs.start <= e - sa + 1) & (gs.end >= s - sa + 1)]
                cls_in = [c for c in x.gclass if c != 'none']
                n_genes = len(x)
                cod = int(sum(min(gg.end, e - sa + 1) - max(gg.start, s - sa + 1) + 1 for gg in x.itertuples()))
            else:
                n_genes, cod = 0, 0
            # side relative to the LSR gene of A (the conserved module is the LSR of B when B has one)
            side_lsr = ''
            if a.lsr_strand in ('+', '-'):
                gs_, ge_ = int(float(a.lsr_ctx_start)), int(float(a.lsr_ctx_end))
                mid = (s + e) / 2
                if s <= ge_ and e >= gs_:
                    side_lsr = 'overlaps_LSR_gene'
                else:
                    down = (mid > ge_) if a.lsr_strand == '+' else (mid < gs_)
                    side_lsr = 'downstream_of_LSR' if down else 'upstream_of_LSR'
            side_trna = ''
            if a.trna_end in ('start', 'end'):
                if term in ('left', 'right'):
                    at = 'start' if term == 'left' else 'end'
                    side_trna = 'tRNA_proximal_end' if at == a.trna_end else 'tRNA_distal_end'
                else:
                    side_trna = 'internal'
            side_prox = ''
            if a.lsr_prox in ('start', 'end') and term in ('left', 'right'):
                at = 'start' if term == 'left' else 'end'
                side_prox = 'LSR_proximal_end' if at == a.lsr_prox else 'LSR_distal_end'
            rows.append(dict(locus=r.locus, recA=r.recA, recB=r.recB, uidA=a.record_uid, uidB=b.record_uid,
                             kind=kind, B_span_frac_of_A=round(frac, 3), n_placements=len(pls), A_type=a.type, B_type=b.type, A_lsr=a.is_lsr, B_lsr=b.is_lsr, seg_ctx_start=s, seg_ctx_end=e,
                             seg_len=e - s + 1, seg_where=term, side_vs_LSR_gene=side_lsr, side_vs_tRNA=side_trna,
                             seg_end_vs_LSR_end=side_prox, n_genes_in_seg=n_genes, coding_bp_in_seg=cod,
                             seg_coding_frac=round(cod / (e - s + 1), 3), seg_gene_classes=','.join(sorted(set(cls_in))) or 'none',
                             A_class=a.class_in_element, B_class=b.class_in_element, genome_id=a.genome_id))
    return pd.DataFrame(rows)


def cmd_segments():
    """nested segments table (mode A): segments of an LSR-record element that another record of the locus lacks."""
    d = od('segments')
    n = load_nodes()
    ctx = load_ctx()
    nb = {r.rec: r for r in n.itertuples()}
    P = pd.read_csv(f'{OUT}/loci/pair_relations.tsv', sep='\t')
    recs = set(P.recA) | set(P.recB)
    genes = element_genes(recs)
    S = seg_boundaries_and_annot(P, nb, ctx, genes)
    S.to_csv(f'{d}/segments_all.tsv', sep='\t', index=False)
    print('segment rows', len(S))
    print(S.seg_where.value_counts())
    print(S.groupby(['A_lsr', 'B_lsr']).size())

# ----------------------------------------------------------------------------------------------- statistics D
def dinuc_shuffle(s, rng):
    """Altschul-Erickson dinucleotide-preserving shuffle (N stretches are shuffled separately: caller splits)."""
    if len(s) < 4:
        return s
    succ = {}
    for a, b in zip(s, s[1:]):
        succ.setdefault(a, []).append(b)
    last = s[-1]
    while True:
        edges = {v: rng.choice(l) for v, l in succ.items() if v != last}
        good = True
        for v in edges:
            seen = set()
            u = v
            while u != last:
                if u in seen or u not in edges:
                    good = False
                    break
                seen.add(u)
                u = edges[u]
            if not good:
                break
        if good:
            break
    sh = {}
    for v, l in succ.items():
        l = list(l)
        if v != last:
            l.remove(edges[v])
            rng.shuffle(l)
            l.append(edges[v])
        else:
            rng.shuffle(l)
        sh[v] = l
    out = [s[0]]
    cur = s[0]
    ptr = {v: 0 for v in sh}
    for _ in range(len(s) - 1):
        nx = sh[cur][ptr[cur]]
        ptr[cur] += 1
        out.append(nx)
        cur = nx
    return ''.join(out)


def shuffle_window(w, rng):
    """dinucleotide shuffle of a boundary window; masked halves (N) stay N, each unmasked half is shuffled alone."""
    if 'N' in w:
        return ''.join(dinuc_shuffle(x, rng) if x and x[0] != 'N' else x for x in re.findall(r'N+|[ACGT]+', w))
    h = len(w) // 2
    # the window is shuffled as a whole (the boundary is not preserved: a null for composition / dinucleotides)
    return dinuc_shuffle(w, rng)


_G = {}


def _row(args):
    qi, n = args
    Q = _G['Q'][n][qi]
    return [match_class(Q, T, n) for T in _G['T'][n]]


def class_matrix(Qs, Ts, n):
    """matrix len(Qs) x len(Ts) of match classes (0 / 1 weak / 2 strong) for window half-width n."""
    _G['Q'] = {n: [enc(q) for q in Qs]}
    _G['T'] = {n: [enc(t) for t in Ts]}
    import multiprocessing as mp
    with mp.get_context('fork').Pool(THREADS) as pool:
        rows = pool.map(_row, [(i, n) for i in range(len(Qs))], chunksize=8)
    return np.array(rows, dtype=np.int8).reshape(len(Qs), len(Ts))


def build_populations(n_nodes, ctx):
    """pair populations for statistics D.  Returns list of dict(pop, E, S_id, boundaries=[(ctx_id, b, mask, label)], ...)."""
    nb = {r.rec: r for r in n_nodes.itertuples()}
    S = pd.read_csv(f'{OUT}/segments/segments_all.tsv', sep='\t')
    P = pd.read_csv(f'{OUT}/loci/pair_relations.tsv', sep='\t')
    pairs = []
    # ---- nested / extension segments
    for r in S.itertuples():
        a, b = nb[r.recA], nb[r.recB]
        sa, ea = int(a.el_ctx_start), int(a.el_ctx_end)
        s_, e_ = r.seg_ctx_start, r.seg_ctx_end
        bnds = []                       # (ctx_b, label_side_of_seg)
        if r.kind == 'extension':
            if s_ > sa:
                bnds.append((s_ - 1, 'left_edge'))
            if e_ < ea:
                bnds.append((e_, 'right_edge'))
        else:
            if s_ - sa > 25:
                bnds.append((s_ - 1, 'left_edge'))
            if ea - e_ > 25:
                bnds.append((e_, 'right_edge'))
        if not bnds:
            continue
        if a.is_lsr:                    # E = A: the segment is internal to / flanks inside the element
            pairs.append(dict(pop='N_internal_' + r.kind, E=r.recA, S_rec=r.recB, locus=r.locus, kind=r.kind,
                              bnds=[(r.recA, b_, None, lab) for b_, lab in bnds], seg_len=r.seg_len,
                              S_class=r.B_class if r.kind == 'nested_piece' else 'extension_of_' + str(r.B_class),
                              S_genes=r.seg_gene_classes, trivial=''))
        if b.is_lsr and r.kind == 'extension':   # E = B: A = B + X; X's boundary vs B's own ends (B-side half masked)
            bb = []
            for b_, lab in bnds:
                # left edge of the seg = boundary between seg (right of it: seg is to the RIGHT of boundary? no)
                # boundary 'left_edge' lies after s-1: seg is on its right, so B-part is on the LEFT -> mask left
                mask = 'left' if lab == 'left_edge' else 'right'
                if (lab == 'left_edge' and r.seg_where == 'internal') or (lab == 'right_edge' and r.seg_where == 'internal'):
                    mask = None
                bb.append((r.recA, b_, mask, lab))
            pairs.append(dict(pop='N_external_extension', E=r.recB, S_rec=r.recA, locus=r.locus, kind='extension',
                              bnds=[(c, b_, m, l) for c, b_, m, l in bb], seg_len=r.seg_len, S_class=r.A_class,
                              S_genes=r.seg_gene_classes, trivial=''))
    # ---- adjacent records (B in the flank of A), E = A (LSR), S = B with its own termini
    seen = set()
    for r in P[(P.B_where_in_A == 'flank') & (P.cov_B_by_A >= 0.8)].itertuples():
        a, b = nb[r.recA], nb[r.recB]
        if not a.is_lsr or (r.recA, b.record_uid) in seen:
            continue
        seen.add((r.recA, b.record_uid))
        if a.record_uid == b.record_uid:
            continue
        pos_a = [a.gstart - 1, a.gend] if a.type != 'INS' else [a.gstart]
        pos_b = [(b.gstart - 1, int(b.el_ctx_start) - 1, 'start'), (b.gend, int(b.el_ctx_end), 'end')] if b.type != 'INS' else [
            (b.gstart, int(b.el_ctx_start) - 1, 'start'), (b.gstart, int(b.el_ctx_end), 'end')]
        bb = []
        for gpos, cb, lab in pos_b:
            if min(abs(gpos - x) for x in pos_a) <= 50:
                continue
            bb.append((r.recB, cb, None, lab))
        if not bb:
            continue
        triv = ''
        if b.is_lsr:
            triv = 'B_is_LSR_element'
            if a.tRNA and a.tRNA == b.tRNA:
                triv += '_same_tRNA'
        pairs.append(dict(pop='J_adjacent_' + ('LSR' if b.is_lsr else ('IS' if 'DDE' in str(b.class_in_element) else 'noLSR')),
                          E=r.recA, S_rec=r.recB, locus=r.locus, kind='adjacent', bnds=bb, seg_len=int(b.element_len),
                          S_class=b.class_in_element, S_genes='', trivial=triv))
    return pairs


def axis_ends(node, axis):
    """(LD end, RD end) of a node on an axis: 'lsr' = proximal / distal to the LSR start codon, 'trna' = tRNA-proximal / distal."""
    e = node.lsr_prox if axis == 'lsr' else node.trna_end
    if e not in ('start', 'end'):
        return None
    return (e, 'end' if e == 'start' else 'start')


CATS = ['both_match', 'LD_only', 'RD_only', 'weak', 'both_diverge']
# columns per LSR node in the class matrix.  PRIMARY end windows = element side only (the host half is N): the "authentic
# donor end".  The variants with the host half ('_ctx') are the secondary analysis: a match through the host half is the
# attB (empty site) case, i.e. the classical second integration into a reconstituted att site.
WI = {'start': 0, 'end': 1, 'attP': 2, 'attB': 3, 'start_ctx': 4, 'end_ctx': 5}
NCOL = 6


def cmd_stats():
    d = od('stats')
    n_nodes = load_nodes()
    ctx = load_ctx()
    nb = {r.rec: r for r in n_nodes.itertuples()}
    pairs = build_populations(n_nodes, ctx)
    uniq = {}
    for p in pairs:
        k = (p['pop'], p['E'], p['S_rec'], tuple((c, b, m) for c, b, m, l in p['bnds']))
        uniq.setdefault(k, p)
    pairs = list(uniq.values())
    print('pairs', len(pairs), dict(collections.Counter(p['pop'] for p in pairs)))
    lsr = n_nodes[n_nodes.is_lsr == 1].reset_index(drop=True)
    node_ix = {r.rec: i for i, r in enumerate(lsr.itertuples())}
    cluster = lsr.cluster.values
    ax_ld = {a_: np.array([(-1 if axis_ends(r, a_) is None else (0 if axis_ends(r, a_)[0] == 'start' else 1)) for r in lsr.itertuples()])
             for a_ in ('lsr', 'trna')}          # 0 = LD is the start end, 1 = LD is the end end, -1 undefined
    rows_out = []
    NPERM, NSHUF = 1000, 200
    for half in (25, 50):
        Ts = []
        for r in lsr.itertuples():
            w = end_windows(ctx[r.rec], int(r.el_ctx_start), int(r.el_ctx_end), half)
            Ts += [w['start_el'], w['end_el'], w['attP'], w['attB'], w['start'], w['end']]
        wins = {}
        for p in pairs:
            for c, b, m, l in p['bnds']:
                wins.setdefault((c, b, m), boundary_window(ctx[c], b, half, m))
        keys = list(wins)
        kidx = {k: i for i, k in enumerate(keys)}
        M = class_matrix([wins[k] for k in keys], Ts, half)       # rows: boundary windows, cols: NCOL per LSR node
        np.save(f'{OUT}/stats/matrix_n{half}.npy', M)
        rng = np.random.default_rng(SEED + half)
        py = random.Random(SEED + half)
        for pi, p in enumerate(pairs):
            E = nb[p['E']]
            ri = [kidx[(c, b, m)] for c, b, m, l in p['bnds']]
            sub = M[ri]
            own = node_ix[p['E']] * NCOL
            for axis in ('lsr', 'trna'):
                ld_is_start = ax_ld[axis][node_ix[p['E']]]
                if ld_is_start < 0:
                    continue
                pool = np.array([j for j in range(len(lsr)) if cluster[j] != E.cluster and ax_ld[axis][j] >= 0])
                pick = rng.integers(0, len(pool), NPERM)
                jj = pool[pick] * NCOL
                res = {}
                for variant, (cs, ce) in (('el', (0, 1)), ('ctx', (4, 5))):
                    o_ld, o_rd = (cs, ce) if ld_is_start == 0 else (ce, cs)
                    cLD, cRD = int(sub[:, own + o_ld].max()), int(sub[:, own + o_rd].max())
                    anyw = max(cLD, cRD) >= 1
                    cat = categorize(cLD, cRD, anyw)
                    # label permutation: end windows of a random other element (different cluster, axis defined)
                    ldp = np.where(ax_ld[axis][pool[pick]] == 0, cs, ce)
                    rdp = np.where(ax_ld[axis][pool[pick]] == 0, ce, cs)
                    cl_ld = sub[:, jj + ldp].max(axis=0)
                    cl_rd = sub[:, jj + rdp].max(axis=0)
                    anyw_p = np.maximum(cl_ld, cl_rd) >= 1
                    catp = np.where((cl_ld == 2) & (cl_rd == 2), 0, np.where(cl_ld == 2, 1, np.where(cl_rd == 2, 2, np.where(anyw_p, 3, 4))))
                    res[variant] = (cat, np.bincount(catp, minlength=5), cLD, cRD)
                # dinucleotide-shuffled boundary windows against the own element ends (element-only variant)
                Tl = enc(Ts[own + (0 if ld_is_start == 0 else 1)])
                Tr = enc(Ts[own + (1 if ld_is_start == 0 else 0)])
                shuf = np.zeros(5, int)
                for si in range(NSHUF):
                    cl = [[], []]
                    for c, b, m, l in p['bnds']:
                        q = enc(shuffle_window(wins[(c, b, m)], py))
                        cl[0].append(match_class(q, Tl, half))
                        cl[1].append(match_class(q, Tr, half))
                    ld, rd = max(cl[0]), max(cl[1])
                    shuf[CATS.index(categorize(ld, rd, max(cl[0] + cl[1]) >= 1))] += 1
                exact = 0
                if res['el'][0] in ('both_match', 'LD_only', 'RD_only'):
                    for (c, b, m, l), r_i in zip(p['bnds'], ri):
                        for w_ in ('start', 'end'):
                            if M[r_i, own + WI[w_]] == 2:
                                exact = max(exact, longest_exact_anchored(enc(wins[(c, b, m)]), enc(Ts[own + WI[w_]]), half))
                rows_out.append(dict(half=half, axis=axis, pop=p['pop'], locus=p['locus'], E=p['E'], E_uid=E.record_uid,
                                     E_cluster=E.cluster, E_genome=E.genome_id, S_rec=p['S_rec'], kind=p['kind'],
                                     n_boundaries=len(p['bnds']), seg_len=p['seg_len'], S_class=p['S_class'], S_genes=p['S_genes'],
                                     category=res['el'][0], class_LD=res['el'][2], class_RD=res['el'][3],
                                     category_with_host_half=res['ctx'][0],
                                     attP_strong=int(sub[:, own + WI['attP']].max() == 2), attB_strong=int(sub[:, own + WI['attB']].max() == 2),
                                     best_exact_len=exact, E_att_core_len=int(E.att_core) if str(E.att_core).strip() else 0,
                                     same_tRNA_trivial=p['trivial'], perm_counts=','.join(map(str, res['el'][1])),
                                     perm_counts_with_host_half=','.join(map(str, res['ctx'][1])),
                                     shuf_counts=','.join(map(str, shuf)),
                                     boundaries=';'.join(f'{c}:{b}:{m}:{l}' for c, b, m, l in p['bnds'])))
    R = pd.DataFrame(rows_out)
    R.to_csv(f'{d}/pair_categories.tsv', sep='\t', index=False)
    summarize_stats(R, d)
    return R


def summarize_stats(R, d):
    rows = []
    groups = [('all', R)]
    for pop, g in R.groupby('pop'):
        groups.append((pop, g))
    groups.append(('N_all', R[R['pop'].str.startswith('N_')]))
    groups.append(('N_ext_and_internal_LSR_only_noIS', R[R['pop'].str.startswith('N_') & ~R.S_class.astype(str).str.contains('DDE')]))
    for name, g in groups:
        for (half, axis), h in g.groupby(['half', 'axis']):
            nobs = len(h)
            if nobs == 0:
                continue
            obs = h.category.value_counts().reindex(CATS).fillna(0).astype(int)
            perm = np.sum([np.array(list(map(int, x.split(',')))) for x in h.perm_counts], axis=0)
            shuf = np.sum([np.array(list(map(int, x.split(',')))) for x in h.shuf_counts], axis=0)
            # per-pair expectations from the permutations (mean over 1000) and from the shuffles (mean over 200)
            obs2 = h.category_with_host_half.value_counts().reindex(CATS).fillna(0).astype(int)
            perm2 = np.sum([np.array(list(map(int, x.split(',')))) for x in h.perm_counts_with_host_half], axis=0)
            for i, c in enumerate(CATS):
                rows.append(dict(group=name, half=half, axis=axis, n_pairs=nobs, n_loci=h.locus.nunique(),
                                 n_E_clusters=h.E_cluster.nunique(), category=c, observed=int(obs[c]),
                                 observed_pct=round(100 * obs[c] / nobs, 1), perm_pct=round(100 * perm[i] / (1000 * nobs), 2),
                                 shuf_pct=round(100 * shuf[i] / (200 * nobs), 2),
                                 with_host_half_observed=int(obs2[c]), with_host_half_observed_pct=round(100 * obs2[c] / nobs, 1),
                                 with_host_half_perm_pct=round(100 * perm2[i] / (1000 * nobs), 2)))
    T = pd.DataFrame(rows)
    T.to_csv(f'{d}/summary_categories.tsv', sep='\t', index=False)
    print(T[T.group.isin(['all', 'N_all'])].to_string())
    print(T[(T.group.str.startswith('J'))].to_string())


def categorize(cl_ld, cl_rd, any_weak):
    if cl_ld == 2 and cl_rd == 2:
        return 'both_match'
    if cl_ld == 2:
        return 'LD_only'
    if cl_rd == 2:
        return 'RD_only'
    if any_weak:
        return 'weak'
    return 'both_diverge'

# ----------------------------------------------------------------------------------------------- mode A summary
def cmd_modeA():
    """locus / state summary: series vs single-state loci, relation types, conserved module + added segments, chains."""
    d = od('modeA')
    n = load_nodes()
    L = pd.read_csv(f'{OUT}/loci/loci.tsv', sep='\t')
    R = pd.read_csv(f'{OUT}/loci/locus_records.tsv', sep='\t')
    P = pd.read_csv(f'{OUT}/loci/pair_relations.tsv', sep='\t')
    S = pd.read_csv(f'{OUT}/segments/segments_all.tsv', sep='\t')
    out = []
    out.append(('loci_with_an_LSR_element_record', len(L)))
    out.append(('loci_single_record_(no_series)', int((L.n_records == 1).sum())))
    out.append(('loci_with_series_(>=2_records)', int((L.n_records >= 2).sum())))
    out.append(('genomes_with_an_LSR_locus', L.genome_id.nunique()))
    out.append(('genomes_with_a_series_locus', L[L.n_records >= 2].genome_id.nunique()))
    ser = R[R.n_records >= 2]
    lsrn = ser.groupby('locus').is_lsr.sum()
    out.append(('series_loci_with_>=2_LSR_records', int((lsrn >= 2).sum())))
    out.append(('series_loci_with_exactly_1_LSR_record_+_other_records', int((lsrn == 1).sum())))
    # unordered pair relation
    rel = {}
    for r in P.itertuples():
        key = tuple(sorted((r.uid_A, r.uid_B)))
        rel.setdefault(key, []).append(r)
    cnt = collections.Counter()
    rows = []
    ui = R.set_index('record_uid')
    for (x, y), rs in rel.items():
        best = None
        for r in rs:
            if r.B_where_in_A == 'in_element' and r.cov_B_by_A >= 0.8:
                nlen = r.A_el_ctx.split('-')
                alen = int(nlen[1]) - int(nlen[0]) + 1
                bl = [tuple(map(int, t.split('-'))) for t in r.B_blocks_in_A_ctx.split(';')]
                bspan = sum(e - s + 1 for s, e in bl)
                frac = bspan / alen
                kind = 'same_extent_version' if frac >= 0.9 else ('nested_B_covers_>=50%_of_A' if frac >= 0.5 else 'nested_small_piece')
                if r.n_placements >= 2:
                    kind = 'repeat_copies_of_B_in_A'
                rank = {'same_extent_version': 3, 'nested_B_covers_>=50%_of_A': 2, 'repeat_copies_of_B_in_A': 1, 'nested_small_piece': 1}[kind]
                if best is None or rank > best[0]:
                    best = (rank, kind, r)
            elif r.B_where_in_A == 'flank':
                if best is None:
                    best = (0, 'adjacent_(B_in_flank_of_A)', r)
        if best is None:
            best = (-1, 'no_alignment_or_straddles', rs[0])
        cnt[best[1]] += 1
        lx, ly = bool(ui.loc[x].is_lsr), bool(ui.loc[y].is_lsr)
        rows.append(dict(locus=ui.loc[x].locus, uid_x=x, uid_y=y, relation=best[1], x_lsr=lx, y_lsr=ly,
                         x_type=ui.loc[x].type, y_type=ui.loc[y].type, x_class=ui.loc[x].classes, y_class=ui.loc[y].classes))
    PR = pd.DataFrame(rows)
    PR.to_csv(f'{d}/pair_relation_summary.tsv', sep='\t', index=False)
    print(PR.groupby(['relation', 'x_lsr', 'y_lsr']).size())
    # conserved LSR module + added segments: extension rows
    ex = S[S.kind == 'extension']
    ex.to_csv(f'{d}/extension_segments.tsv', sep='\t', index=False)
    print('extension segments', len(ex), 'loci', ex.locus.nunique())
    print(ex.groupby(['B_lsr', 'seg_where', 'side_vs_LSR_gene', 'side_vs_tRNA'], dropna=False).size())
    # chains: records ordered by containment (A contains B, B covers >= 50 %), longest chain per locus
    chains = []
    for loc, g in S[S.kind == 'extension'].groupby('locus'):
        edges = set((r.uidB, r.uidA) for r in g.itertuples() if r.uidA != r.uidB)
        # longest path
        nodes = set(x for e in edges for x in e)
        memo = {}
        def lp(u, seen=()):
            if u in memo:
                return memo[u]
            best = 1
            for a_, b_ in edges:
                if a_ == u and b_ not in seen:
                    best = max(best, 1 + lp(b_, seen + (u,)))
            memo[u] = best
            return best
        chains.append((loc, max(lp(u) for u in nodes), len(nodes)))
    C = pd.DataFrame(chains, columns=['locus', 'longest_containment_chain_states', 'n_states'])
    C.to_csv(f'{d}/containment_chains.tsv', sep='\t', index=False)
    print(C.longest_containment_chain_states.value_counts())
    pd.DataFrame(out, columns=['item', 'value']).to_csv(f'{d}/locus_counts.tsv', sep='\t', index=False)
    for k, v in out:
        print(k, v)
    print(dict(cnt))
    # series loci composition: size classes and LSR content
    comp = R.groupby('locus').agg(n=('record_uid', 'size'), n_lsr=('is_lsr', 'sum'),
                                  n_IS=('classes', lambda s: int(s.str.contains('DDE').sum())),
                                  n_none=('classes', lambda s: int((s == 'none').sum()))).reset_index()
    comp.to_csv(f'{d}/locus_composition.tsv', sep='\t', index=False)

# ----------------------------------------------------------------------------------------------- mode C
def cmd_modeC():
    """tandem complete units / several LSR: genes per element, LSR protein identity between LSR records of one locus,
    internal copies of other elements' junctions (composites)."""
    d = od('modeC')
    n = load_nodes()
    lsr = n[n.is_lsr == 1]
    lg = pd.read_csv(f'{INP}/lsr_genes.tsv', sep='\t')
    ng = lg[lg.place == 'in_element'].groupby('rec').size()
    per = lsr[['rec', 'record_uid', 'cluster', 'is_representative']].copy()
    per['n_lsr_genes_in_element'] = per.rec.map(ng).fillna(0).astype(int)
    genes = element_genes(set(lsr.rec))
    ge = genes[genes['class'] == 'in_element']
    cc = ge.groupby(['rec', 'gclass']).size().unstack(fill_value=0)
    per = per.merge(cc, left_on='rec', right_index=True, how='left').fillna(0)
    per.to_csv(f'{d}/recombinase_genes_per_element.tsv', sep='\t', index=False)
    print('elements', len(per), 'LSR genes per element', per.n_lsr_genes_in_element.value_counts().to_dict())
    for c in ('SR', 'TYR', 'IS'):
        if c in per:
            print(c, 'genes per element: ', per[c].astype(int).value_counts().sort_index().to_dict())
    # LSR protein identity within loci
    R = pd.read_csv(f'{OUT}/loci/locus_records.tsv', sep='\t')
    PR = pd.read_csv(f'{OUT}/modeA/pair_relation_summary.tsv', sep='\t')
    rec2prot = lg[lg.place == 'in_element'].groupby('rec').protein.apply(list).to_dict()
    uid_recs = n.groupby('record_uid').rec.apply(list).to_dict()
    uidprot = {}
    for u in R[R.is_lsr == 1].record_uid:
        ps = []
        for r in uid_recs[u]:
            ps += rec2prot.get(r, [])
        uidprot[u] = sorted(set(ps))
    need = set(x for v in uidprot.values() for x in v)
    prot = {}
    name = None
    for line in open(f'{SIDES}/context_proteins.faa'):
        if line[0] == '>':
            name = line[1:].split()[0]
            prot[name] = [] if name in need else None
        elif prot.get(name) is not None:
            prot[name].append(line.strip())
    seqs = {k: ''.join(v) for k, v in prot.items() if v is not None}
    write_fasta(f'{d}/lsr_proteins_in_loci.faa', seqs)
    subprocess.run(f'/shared/software/bin/blastp -query {d}/lsr_proteins_in_loci.faa -subject {d}/lsr_proteins_in_loci.faa '
                   f'-evalue 1e-4 -outfmt "6 qseqid sseqid pident length qlen slen" -num_threads {THREADS} > {d}/lsr_blastp.tsv',
                   shell=True, check=True)
    B = pd.read_csv(f'{d}/lsr_blastp.tsv', sep='\t', names=['q', 's', 'pident', 'aln', 'qlen', 'slen'])
    B = B[B.q != B.s]
    B['cov'] = B.aln / B[['qlen', 'slen']].min(axis=1)
    B = B[B['cov'] >= 0.5].sort_values('pident', ascending=False).drop_duplicates(['q', 's'])
    best = {(r.q, r.s): r.pident for r in B.itertuples()}
    rows = []
    for loc, g in R[(R.is_lsr == 1)].groupby('locus'):
        us = list(g.record_uid)
        for i in range(len(us)):
            for j in range(i + 1, len(us)):
                ps_i, ps_j = uidprot.get(us[i], []), uidprot.get(us[j], [])
                if not ps_i or not ps_j:
                    pid = np.nan
                else:
                    pid = max([best.get((a, b), 0) for a in ps_i for b in ps_j] + [0])
                rel = PR[(PR.uid_x.isin([us[i], us[j]])) & (PR.uid_y.isin([us[i], us[j]]))]
                rows.append(dict(locus=loc, uid_i=us[i], uid_j=us[j], genome_id=g.genome_id.iloc[0], LSR_aa_identity_best=pid,
                                 relation=rel.relation.iloc[0] if len(rel) else 'none',
                                 gi=g[g.record_uid == us[i]].genome_start.iloc[0], gj=g[g.record_uid == us[j]].genome_start.iloc[0]))
    C = pd.DataFrame(rows)
    def bin_(x):
        if pd.isna(x):
            return 'no_LSR_gene_on_one_side'
        if x >= 90:
            return 'LSR_same_(>=90%_aa)'
        if x >= 50:
            return 'LSR_related_(50-90%)'
        if x >= 25:
            return 'LSR_different_(25-50%)'
        return 'LSR_no_hit_(<25%)'
    C['LSR_class'] = C.LSR_aa_identity_best.map(bin_)
    C.to_csv(f'{d}/lsr_pairs_in_loci.tsv', sep='\t', index=False)
    print(C.groupby(['LSR_class', 'relation']).size())
    print('loci with >= 2 LSR records', C.locus.nunique(), 'pairs', len(C))
    # per locus: the strongest relation (one call per locus)
    # internal copies of other elements' junctions (seams)
    h = pd.read_csv(f'{SCARS}/att/seam_hits.tsv', sep='\t')
    h = h[(h['set'] == 'elem') & (h.region == 'element') & (h.same_record == 0)]
    h = h.merge(n[['rec', 'cluster', 'genome_id', 'type']].rename(columns={'rec': 'subject', 'cluster': 'sc', 'genome_id': 'sgen', 'type': 'stype'}),
                on='subject', how='left')
    hq = n[['rec', 'genome_id']].rename(columns={'rec': 'query_rec', 'genome_id': 'qgen'})
    h = h.merge(hq, on='query_rec', how='left')
    h['same_genome_q_s'] = (h.qgen == h.sgen).astype(int)
    h.to_csv(f'{d}/seam_hits_other_elements.tsv', sep='\t', index=False)
    rep = set(n[(n.is_lsr == 1) & (n.is_representative == 1)].rec)
    hr = h[h.subject.isin(rep) & (h.ident >= 90) & (h.aln >= 30)]
    print('seam hits (junction window of another element inside an element)', len(hr), 'elements', hr.subject.nunique(),
          'same genome', int((hr.same_genome_q_s == 1).sum()), 'other genome', int((hr.same_genome_q_s == 0).sum()))
    print('elements with an internal copy of another cluster junction: ', hr.subject.nunique(), 'of', len(rep))
def cmd_modeC2():
    """elements that carry >= 2 serine-recombinase-domain genes of >= 300 aa: are the two genes / the two units copies of one
    unit (>= 90 % aa and alignable units) or different elements (25-50 %)?"""
    d = od('modeC')
    n = load_nodes()
    ctx = load_ctx()
    nb = {r.rec: r for r in n.itertuples()}
    lsr = n[n.is_lsr == 1]
    genes = element_genes(set(lsr.rec))
    g = genes[(genes['class'] == 'in_element') & (genes.gclass == 'SR') & (genes.aa_len >= 300)]
    cnt = g.groupby('rec').size()
    two = cnt[cnt >= 2].index
    g = g[g.rec.isin(two)]
    need = set(g.protein)
    prot, name = {}, None
    for line in open(f'{SIDES}/context_proteins.faa'):
        if line[0] == '>':
            name = line[1:].split()[0]
            prot[name] = [] if name in need else None
        elif prot.get(name) is not None:
            prot[name].append(line.strip())
    write_fasta(f'{d}/double_SR_proteins.faa', {k: ''.join(v) for k, v in prot.items() if v is not None})
    subprocess.run(f'/shared/software/bin/blastp -query {d}/double_SR_proteins.faa -subject {d}/double_SR_proteins.faa -evalue 1e-4 '
                   f'-outfmt "6 qseqid sseqid pident length qlen slen" > {d}/double_SR_blastp.tsv', shell=True, check=True)
    B = pd.read_csv(f'{d}/double_SR_blastp.tsv', sep='\t', names=['q', 's', 'pident', 'aln', 'qlen', 'slen'])
    rows = []
    for rec, gg in g.groupby('rec'):
        gg = gg.sort_values('start')
        a, b = gg.iloc[0], gg.iloc[1]
        h = B[(B.q == a.protein) & (B.s == b.protein)]
        pid = float(h.pident.max()) if len(h) else float('nan')
        cov = float(h.aln.max() / min(h.qlen.iloc[0], h.slen.iloc[0])) if len(h) else float('nan')
        E = nb[rec]
        es = int(E.el_ctx_start)
        sq = ctx[rec][int(E.el_ctx_start) - 1:int(E.el_ctx_end)]
        mid = int((a.end + b.start) / 2)           # element coordinates, 1 = first element base
        u1, u2 = sq[:mid], sq[mid:]
        import mappy
        al = mappy.Aligner(seq=u1, preset='asm20')
        hits = [x for x in al.map(u2) if x.blen >= 200]
        cov_nt = sum(x.blen for x in hits) / max(1, len(u2))
        idn = (sum(x.mlen for x in hits) / max(1, sum(x.blen for x in hits))) if hits else float('nan')
        rows.append(dict(rec=rec, record_uid=E.record_uid, cluster=E.cluster, is_representative=E.is_representative,
                         element_len=E.element_len, SR1=f'{a.protein}:{a.start}-{a.end}({a.strand},{a.aa_len}aa)',
                         SR2=f'{b.protein}:{b.start}-{b.end}({b.strand},{b.aa_len}aa)', SR_aa_identity=pid, SR_aln_cov=round(cov, 2),
                         split_at_element_pos=mid, unit1_len=len(u1), unit2_len=len(u2), unit_nt_cov=round(cov_nt, 2), unit_nt_ident=round(idn, 3) if idn == idn else idn,
                         tRNA=E.tRNA, att_core=E.att_core))
    X = pd.DataFrame(rows)
    X.to_csv(f'{d}/double_SR_elements.tsv', sep='\t', index=False)
    pd.set_option('display.width', 250)
    print(X.to_string())


# ----------------------------------------------------------------------------------------------- mode B
CURATED = f'{ROOT}/curated_cpr/summary/2026-11-06_50c1fe7'


def orf_stats(seq):
    import pyrodigal
    gf = pyrodigal.GeneFinder(meta=True)
    genes = gf.find_genes(seq.encode())
    cod = sum(g.end - g.begin + 1 for g in genes)
    return len(genes), round(cod / len(seq), 3), max([(g.end - g.begin + 1) // 3 for g in genes] + [0])


def cmd_modeB():
    """tandem non-coding units: TRF / locus repeats, statistics E on unit boundaries, rice short units."""
    d = od('modeB')
    n = load_nodes()
    # --- (1) TRF arrays of the scars run, by unit size
    T = pd.read_csv(f'{SCARS}/tandem/trf_arrays.tsv', sep='\t')
    summ = pd.read_csv(f'{SCARS}/tandem/trf_summary.tsv', sep='\t')
    T.to_csv(f'{d}/trf_arrays_copy.tsv', sep='\t', index=False)
    print(summ[['klass', 'region', 'elem_arrays', 'elem_seqs_with', 'elem_seqs', 'ctrl_arrays', 'ctrl_seqs_with', 'ctrl_seqs',
                'rate_ratio_elem_vs_ctrl', 'fisher_p_seqs_with_elem_vs_ctrl']].to_string())
    T = T.merge(n.drop_duplicates('rec')[['rec', 'el_ctx_start', 'el_ctx_end']].rename(columns={'rec': 'seq'}), on='seq', how='left')
    T['in_element'] = ((T.start >= T.el_ctx_start) & (T.end <= T.el_ctx_end)).astype(int)
    T.to_csv(f'{d}/trf_arrays_copy.tsv', sep='\t', index=False)
    big = T[(T['set'] == 'elem') & (T.unit >= 100) & (T.in_element == 1)]
    print('TRF arrays with unit >= 100 bp INSIDE elements:', len(big), 'elements', big.seq.nunique())
    print(big[['seq', 'start', 'end', 'unit', 'copies', 'identity']].to_string())
    # --- (2) loci: small records without a recombinase (0.5-2 kb, class none) in LSR loci: copy number of the unit
    R = pd.read_csv(f'{OUT}/loci/locus_records.tsv', sep='\t')
    nodes_uid = n.drop_duplicates('record_uid').set_index('record_uid')
    R['len'] = R.record_uid.map(nodes_uid.event_bp.astype(float))
    small = R[(R.classes == 'none') & (R.len <= 2000)]
    print('LSR loci:', R.locus.nunique(), 'records of class none <= 2 kb:', len(small), 'in', small.locus.nunique(), 'loci')
    # repeat copies of a record's sequence inside the LSR element contexts (placements >= 2) and spacing
    P = pd.read_csv(f'{OUT}/loci/pair_relations.tsv', sep='\t')
    rep = P[P.n_placements >= 2]
    rows = []
    for r in rep.itertuples():
        pl = sorted(tuple(map(int, t.split('-'))) for t in r.B_blocks_in_A_ctx.split(';'))
        gaps = [pl[i + 1][0] - pl[i][1] - 1 for i in range(len(pl) - 1)]
        rows.append(dict(locus=r.locus, uid_A=r.uid_A, uid_B=r.uid_B, n_copies=len(pl), unit_len=pl[0][1] - pl[0][0] + 1,
                         gaps_between_copies=','.join(map(str, gaps)), tandem=int(all(g_ < 100 for g_ in gaps)), placements=r.B_blocks_in_A_ctx))
    RP = pd.DataFrame(rows)
    RP.to_csv(f'{d}/repeat_copies_in_loci.tsv', sep='\t', index=False)
    print('B placed >= 2 times in an A context:', len(RP), 'tandem (all gaps < 100 bp):', int(RP.tandem.sum()) if len(RP) else 0)
    # --- (3) statistics E from the stats table: boundaries of units without a recombinase (<= 2 kb, no LSR / IS) vs LSR element ends
    sp = f'{OUT}/stats/pair_categories.tsv'
    if os.path.exists(sp):
        Sx = pd.read_csv(sp, sep='\t')
        u = Sx[(Sx.seg_len <= 2000) & (Sx['pop'].isin(['J_adjacent_noLSR', 'N_internal_nested_piece'])) & (~Sx.S_class.astype(str).str.contains('DDE|LSR|tyrosine|serine'))]
        u.to_csv(f'{d}/E_pairs.tsv', sep='\t', index=False)
        print('E population pairs', len(u), 'loci', u.locus.nunique())
        rows = []
        for (half, axis), h in u.groupby(['half', 'axis']):
            nobs = len(h)
            obs = h.category.value_counts().reindex(CATS).fillna(0).astype(int)
            perm = np.sum([np.array(list(map(int, x.split(',')))) for x in h.perm_counts], axis=0)
            shuf = np.sum([np.array(list(map(int, x.split(',')))) for x in h.shuf_counts], axis=0)
            for i, c in enumerate(CATS):
                rows.append(dict(half=half, axis=axis, n_pairs=nobs, n_loci=h.locus.nunique(), category=c, observed=int(obs[c]),
                                 observed_pct=round(100 * obs[c] / nobs, 1), perm_pct=round(100 * perm[i] / (1000 * nobs), 2),
                                 shuf_pct=round(100 * shuf[i] / (200 * nobs), 2)))
        pd.DataFrame(rows).to_csv(f'{d}/E_summary.tsv', sep='\t', index=False)
        print(pd.DataFrame(rows).to_string())
    # --- (4) rice short units at Sacchari_B tRNA-Glu(TTC)
    u = read_fasta(f'{CURATED}/trna_glu_synteny/sacchari_B_check/units.fa')
    half = 25
    unit_names = ['E028a', 'E028b', 'piece1.2', 'x0.7', 'rep667']
    refs = {'tRNA3end(hostL+tRNA end)': ('hostL+tRNA', 'end'), 'modD_start': ('modD', 'start'), 'modD_end': ('modD', 'end'),
            'hostR_start': ('hostR', 'start')}
    def win(name, which, half_):
        sq = u[name]
        return boundary_window(sq, len(sq) if which == 'end' else 0, half_, 'right' if which == 'end' else 'left')
    rows = []
    for un in unit_names:
        sq = u[un]
        ngenes, codfrac, maxorf = orf_stats(sq)
        for which in ('start', 'end'):
            for rn, (rname, rwhich) in refs.items():
                qw, tw = win(un, which, half), win(rname, rwhich, half)
                mc = match_class(enc(qw), enc(tw), half)
                ex = longest_exact_anchored(enc(qw), enc(tw), half)
                rows.append(dict(unit=un, unit_len=len(sq), orfs=ngenes, coding_frac=codfrac, longest_orf_aa=maxorf,
                                 unit_end=which, reference=rn, match_class=mc, longest_exact_anchored=ex,
                                 unit_end_seq=(sq[:25] if which == 'start' else sq[-25:]),
                                 ref_end_seq=(u[rname][:25] if rwhich == 'start' else u[rname][-25:])))
    pd.DataFrame(rows).to_csv(f'{d}/rice_units_vs_ends.tsv', sep='\t', index=False)
    X = pd.DataFrame(rows)
    print(X[['unit', 'unit_len', 'orfs', 'coding_frac', 'longest_orf_aa']].drop_duplicates().to_string())
    print(X[X.match_class > 0][['unit', 'unit_end', 'reference', 'match_class', 'longest_exact_anchored']].to_string())
    for un in unit_names:
        print(un, 'last 12:', u[un][-12:], 'first 12:', u[un][:12])
    for rn in ('hostL+tRNA', 'modD', 'hostR'):
        print(rn, 'first 12', u[rn][:12], 'last 12', u[rn][-12:])
    # copies of the tRNA 3' fragment (hostR 1-29: the att core side of the target tRNA) and of GGTCACCA inside each unit
    frag = u['hostR'][:29]
    fe, fre = enc(frag), enc(rc(frag))
    rows = []
    for nm in unit_names + ['modD', 'hostR']:
        sq = u[nm]
        e_ = enc(sq)
        hits = []
        for st in range(0, len(sq) - 28):
            seg = e_[st:st + 29]
            for strand, f in (('+', fe), ('-', fre)):
                idn = int((seg == f).sum())
                if idn >= 24:
                    hits.append((st + 1, st + 29, strand, idn))
        # merge overlapping
        m_ = []
        for h in hits:
            if m_ and h[0] <= m_[-1][1] and h[2] == m_[-1][2]:
                if h[3] > m_[-1][3]:
                    m_[-1] = h
            else:
                m_.append(h)
        gg = [(i.start() + 1, '+') for i in re.finditer('(?=GGTCACCA)', sq)] + [(i.start() + 1, '-') for i in re.finditer('(?=TGGTGACC)', sq)]
        rows.append(dict(unit=nm, unit_len=len(sq), tRNA3frag_copies_ge24of29=';'.join(f'{a}-{b}({c},{d_}/29)' for a, b, c, d_ in m_),
                         GGTCACCA_positions=';'.join(f'{a}{c}' for a, c in sorted(gg))))
    F = pd.DataFrame(rows)
    F.to_csv(f'{d}/rice_unit_tRNA_fragment_copies.tsv', sep='\t', index=False)
    print(F.to_string())
    print('tRNA 3 prime fragment query (hostR 1-29):', frag)
    # unit-unit shared sequence (mappy)
    import mappy
    rows = []
    for a_ in unit_names + ['modD', 'hostR', 'hostL+tRNA']:
        al = mappy.Aligner(seq=u[a_], preset='asm20')
        for b_ in unit_names:
            if a_ == b_:
                continue
            for h in al.map(u[b_]):
                if h.blen >= 20:
                    rows.append(dict(target=a_, query=b_, t_start=h.r_st + 1, t_end=h.r_en, q_start=h.q_st + 1, q_end=h.q_en,
                                     strand=h.strand, aligned=h.blen, ident=round(h.mlen / h.blen, 3)))
    pd.DataFrame(rows).to_csv(f'{d}/rice_unit_shared_sequence.tsv', sep='\t', index=False)
    print(pd.DataFrame(rows).to_string())

# ----------------------------------------------------------------------------------------------- core-only vs longer matches
def cmd_core():
    """for every pair of statistics D: longest exact anchored shared run between each boundary window and the element's
    two ends / attB / attP (n = 25): 'core only' (<= att_core_len + 2 nt, the few-bp scar of a site-specific event) vs longer."""
    d = od('core')
    n = load_nodes()
    ctx = load_ctx()
    nb = {r.rec: r for r in n.itertuples()}
    R = pd.read_csv(f'{OUT}/stats/pair_categories.tsv', sep='\t')
    R = R[(R.half == 25) & (R.axis == 'lsr')]
    rows = []
    for r in R.itertuples():
        E = nb[r.E]
        w = end_windows(ctx[r.E], int(E.el_ctx_start), int(E.el_ctx_end), 25)
        w['start'], w['end'] = w['start_el'], w['end_el']
        best = {}
        for part in r.boundaries.split(';'):
            c, b, m, l = part.split(':')
            q = enc(boundary_window(ctx[c], int(b), 25, None if m == 'None' else m))
            for k in ('start', 'end', 'attB', 'attP'):
                best[k] = max(best.get(k, 0), longest_exact_anchored(q, enc(w[k]), 25))
        core = int(E.att_core) if str(E.att_core).strip() else 0
        mx_end = max(best['start'], best['end'])
        rows.append(dict(pop=r.pop, locus=r.locus, E=r.E, S_rec=r.S_rec, category=r.category, att_core_len=core,
                         exact_start_end=best['start'], exact_end_end=best['end'], exact_attB=best['attB'], exact_attP=best['attP'],
                         end_class=('>=20nt' if mx_end >= 20 else ('12-19nt' if mx_end >= 12 else ('core_level(<=core+2)' if mx_end <= core + 2 else '>core+2_<12nt')))))
    X = pd.DataFrame(rows)
    X.to_csv(f'{d}/exact_runs.tsv', sep='\t', index=False)
    print(len(X), X.end_class.value_counts().to_dict())
    print(X.groupby('pop').end_class.value_counts().unstack(fill_value=0))
    # random-pair control: the same windows against ends of random other elements (200 draws each)
    rng = random.Random(SEED)
    lsr = n[n.is_lsr == 1]
    ctl = collections.Counter()
    ntot = 0
    for r in R.itertuples():
        E = nb[r.E]
        for _ in range(20):
            o = lsr.iloc[rng.randrange(len(lsr))]
            if o.cluster == E.cluster:
                continue
            w = end_windows(ctx[o.rec], int(o.el_ctx_start), int(o.el_ctx_end), 25)
            w['start'], w['end'] = w['start_el'], w['end_el']
            mx = 0
            for part in r.boundaries.split(';'):
                c, b, m, l = part.split(':')
                q = enc(boundary_window(ctx[c], int(b), 25, None if m == 'None' else m))
                for k in ('start', 'end'):
                    mx = max(mx, longest_exact_anchored(q, enc(w[k]), 25))
            core = int(o.att_core) if str(o.att_core).strip() else 0
            ctl['>=20nt' if mx >= 20 else ('12-19nt' if mx >= 12 else ('core_level(<=core+2)' if mx <= core + 2 else '>core+2_<12nt'))] += 1
            ntot += 1
    print('random other element (20 draws per pair):', {k: round(100 * v / ntot, 1) for k, v in ctl.items()}, 'n', ntot)
    json.dump({k: v for k, v in ctl.items()}, open(f'{d}/random_control_counts.json', 'w'))


# ----------------------------------------------------------------------------------------------- inverted internal junction
def match_any(Q, T, w=20, need=17):
    """unanchored: a w-nt ungapped window with >= need identities, either strand."""
    for Tt in (T, enc_rc(T)):
        M = ((Q[:, None] == Tt[None, :]) & (Q < 4)[:, None]).astype(np.int16)
        if (diag_best(M, w) >= need).any():
            return True
    return False


def cmd_invjunction():
    """the internal inverted junction copy of the scars report: does it fit 'one authentic end re-used'?  Each 100 nt
    copy is compared (unanchored, 20 nt >= 85 %, either strand) with the attL window (flank 50 + element start 50) and the
    attR window (element end 50 + flank 50) of its own element: LD only / RD only / both; control: five random interior
    100 nt windows per element; permutation: the copy against the windows of a random other element."""
    d = od('invjunction')
    n = load_nodes()
    ctx = load_ctx()
    nb = {r.rec: r for r in n.itertuples()}
    J = pd.read_csv(f'{SCARS}/summary/internal_inverted_junction.tsv', sep='\t')
    lsr = n[n.is_lsr == 1].reset_index(drop=True)
    rng = random.Random(SEED)
    rows = []
    def wins(rec):
        E = nb[rec]
        w = end_windows(ctx[rec], int(E.el_ctx_start), int(E.el_ctx_end), 50)
        return enc(w['start']), enc(w['end'])
    for r in J.itertuples():
        E = nb[r.rec]
        q = enc(ctx[r.rec][r.ctx_start - 1:r.ctx_end])
        L, Rr = wins(r.rec)
        a, b = match_any(q, L), match_any(q, Rr)
        # orientation: direct or inverted for each match (ungapped, strong 20/17) - reported by the scars run (inverted)
        # random other element
        pm = collections.Counter()
        for _ in range(200):
            o = lsr.iloc[rng.randrange(len(lsr))]
            if o.cluster == E.cluster:
                continue
            Lo, Ro = wins(o.rec)
            pm[(match_any(q, Lo), match_any(q, Ro))] += 1
        # random interior windows of the same element
        es, ee = int(E.el_ctx_start), int(E.el_ctx_end)
        ctl = collections.Counter()
        for _ in range(5):
            for _try in range(50):
                st = rng.randint(es, ee - 100)
                if abs(st - r.ctx_start) > 150:
                    break
            qq = enc(ctx[r.rec][st - 1:st + 99])
            ctl[(match_any(qq, L), match_any(qq, Rr))] += 1
        prox = E.lsr_prox
        rows.append(dict(rec=r.rec, cluster=r.cluster, ctx_start=r.ctx_start, ctx_end=r.ctx_end, matches_start_end=int(a), matches_end_end=int(b),
                         LSR_prox_end=prox, perm_both=pm[(True, True)] / max(1, sum(pm.values())),
                         perm_one=(pm[(True, False)] + pm[(False, True)]) / max(1, sum(pm.values())),
                         ctl_both=ctl[(True, True)] / 5, ctl_one=(ctl[(True, False)] + ctl[(False, True)]) / 5))
    X = pd.DataFrame(rows)
    X.to_csv(f'{d}/inverted_copy_vs_ends.tsv', sep='\t', index=False)
    both = int(((X.matches_start_end == 1) & (X.matches_end_end == 1)).sum())
    one = int(((X.matches_start_end + X.matches_end_end) == 1).sum())
    none = int(((X.matches_start_end + X.matches_end_end) == 0).sum())
    print('copies', len(X), 'both ends', both, 'one end only', one, 'neither', none)
    print('mean over copies: permuted both', X.perm_both.mean(), 'permuted one', X.perm_one.mean(),
          'random interior windows both', X.ctl_both.mean(), 'one', X.ctl_one.mean())
    one_df = X[(X.matches_start_end + X.matches_end_end) == 1]
    print('one-end copies: matches start-end', int(one_df.matches_start_end.sum()), 'end-end', int(one_df.matches_end_end.sum()))
    print('elements with the copy in representative set', X.rec.isin(set(n[n.is_representative == 1].rec)).sum(), 'clusters', X.cluster.nunique())

# ----------------------------------------------------------------------------------------------- worked examples
def best_diag(q, t):
    """best ungapped diagonal (either strand) by identities in a 20-nt window; returns printable alignment."""
    Q, T = enc(q), enc(t)
    best = (-1,)
    for strand, TT, tt in (('+', T, t), ('-', enc_rc(T), rc(t))):
        M = ((Q[:, None] == TT[None, :]) & (Q < 4)[:, None]).astype(np.int16)
        S = diag_best(M, 20)
        i, j = np.unravel_index(np.argmax(S), S.shape)
        if S[i, j] > best[0]:
            best = (int(S[i, j]), strand, int(i), int(j), tt)
    sc, strand, i, j, tt = best
    lo = min(i, j)
    qs = q[i:i + 20]
    ts = tt[j:j + 20]
    mark = ''.join('|' if a == b else ' ' for a, b in zip(qs, ts))
    return f'identities {sc}/20 strand {strand} query[{i + 1}-{i + 20}] vs target[{j + 1}-{j + 20}]\n   {qs}\n   {mark}\n   {ts}'


def cmd_examples():
    d = od('examples')
    n = load_nodes()
    ctx = load_ctx()
    nb = {r.rec: r for r in n.itertuples()}
    R = pd.read_csv(f'{OUT}/stats/pair_categories.tsv', sep='\t')
    R = R[(R.half == 25) & (R.axis == 'lsr')]
    out = []
    def rec_info(rec):
        x = nb[rec]
        return (f'{rec} {x.record_uid} {x.type}/{x.side} contig {x.contig} genome {x.gstart}-{x.gend} (1-based closed; INS = base before) '
                f'element_len {x.element_len} ctx element {x.el_ctx_start}-{x.el_ctx_end} class {x.class_in_element} tRNA {x.tRNA} '
                f'att_core {x.att_core} LSR strand {x.lsr_strand} LSR ctx {x.lsr_ctx_start}-{x.lsr_ctx_end} LSR-proximal end {x.lsr_prox} tRNA-proximal end {x.trna_end}')
    for loc in ['L0053', 'L0133', 'L0277', 'L0010']:
        out.append(f'=== locus {loc}')
        sel = R[R.locus == loc]
        recs = set()
        for r in sel.itertuples():
            recs |= {r.E, r.S_rec}
        if not len(sel):
            continue
        for r in sel.itertuples():
            E = nb[r.E]
            out.append(f'pair E={r.E} S={r.S_rec} pop {r.pop} category {r.category} (class LD {r.class_LD} RD {r.class_RD}) attP {r.attP_strong} attB {r.attB_strong} exact {r.best_exact_len}')
            out.append('  E: ' + rec_info(r.E))
            out.append('  S: ' + rec_info(r.S_rec))
            w = end_windows(ctx[r.E], int(E.el_ctx_start), int(E.el_ctx_end), 25)
            for part in r.boundaries.split(';'):
                c, b, m, l = part.split(':')
                q = boundary_window(ctx[c], int(b), 25, None if m == 'None' else m)
                out.append(f'  boundary window ({c} ctx, after base {b}, mask {m}, {l}): {q[:25]} | {q[25:]}')
                for k in ('start', 'end', 'attP', 'attB'):
                    out.append(f'   vs element {k} window {w[k][:25]} | {w[k][25:]}')
                    out.append('   ' + best_diag(q, w[k]).replace('\n', '\n   '))
    open(f'{d}/worked_examples.txt', 'w').write('\n'.join(out))
    print('\n'.join(out[:140]))

# ----------------------------------------------------------------------------------------------- tables for the report
def cmd_tables():
    d = od('tables')
    T = pd.read_csv(f'{OUT}/stats/summary_categories.tsv', sep='\t')
    lines = []
    for grp in ['all', 'N_all', 'N_internal_nested_piece', 'N_internal_extension', 'N_external_extension', 'J_adjacent_noLSR', 'J_adjacent_IS']:
        for half in (25, 50):
            for axis in ('lsr', 'trna'):
                t = T[(T.group == grp) & (T.half == half) & (T.axis == axis)]
                if not len(t):
                    continue
                n_ = int(t.n_pairs.iloc[0])
                lines.append(f'| {grp} | {half} | {axis} | {n_} / {int(t.n_loci.iloc[0])} / {int(t.n_E_clusters.iloc[0])} | ' + ' | '.join(
                    f"{int(r.observed)} ({r.observed_pct}) / {r.perm_pct} / {r.shuf_pct} / {int(r.with_host_half_observed)} ({r.with_host_half_observed_pct})"
                    for r in t.set_index('category').loc[CATS].itertuples()) + ' |')
    hdr = ('| population | n | axis | pairs / loci / E clusters | ' + ' | '.join(CATS) + ' |\n|---|---|---|---|---|---|---|---|---|')
    open(f'{d}/D_table.md', 'w').write(hdr + '\n' + '\n'.join(lines) + '\n')
    print(hdr)
    print('\n'.join(lines))


COMMANDS = {k[4:]: v for k, v in list(globals().items()) if k.startswith('cmd_')}

if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        print(__doc__)
        sys.exit(1)
    COMMANDS[sys.argv[1]]()
