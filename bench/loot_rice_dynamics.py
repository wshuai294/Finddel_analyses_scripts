#!/usr/bin/env python3
"""LOOT in the rice (RES) data: sites where different modules / alleles occupy one integration site and differ in LOOT
(RF03000), and how the states change between alleles, samples, dates and compartments (shuai 2026-11-16).

Sub-commands (env finddel python; Infernal / hmmsearch / diamond / mafft / blastn are called from their bin directories):
  modules    module library (core, A 7.1 kb, B 7.9 kb, D 15.6 kb, E011, E013, E007 / E016, E014, NACHT-IE, resident, B-species
             units ...), cmsearch RF03000 --cut_ga on each, pyrodigal + Pfam 36 (--cut_ga), gene order around the LOOT,
             protein families of the ORF after the LOOT and of the LSRs                      -> modules/
  pairs      LOOT-contrast pairs: nt-level breakpoints of the exchanged blocks (alignment identity profile + exact junction
             homology), genes of the differing blocks                                         -> pairs/
  states     site x state x sample read counts (existing curated_cpr read tables: allele_reads, allele_reads_B,
             bare_site_reads, trna_glu_synteny_B reads), sample date / compartment parsed from the name, tests  -> states/
  contigs    assembly level: contigs of the 30 RES assemblies that carry a LOOT hit (census tables, rerunnable, see below) or
             a module of the tRNA-Glu site (module_loci_RES.tsv): the contig window +- 30 kb is cut out with samtools faidx,
             cmsearch'ed, aligned to the module library and the site flanks, states are called       -> contigs/
  inventory  every LOOT locus of the rice data (curated genomes, InDel alleles, release rice genomes, assemblies), deduplicated
             by sequence + site                                                               -> inventory/
  synthesis  the site table (site_table.tsv); the report text is written by hand from these tables
  all        modules pairs states contigs inventory synthesis in this order

Rerun the assembly-level step when all 30 census tables exist (one command):
  python bench/loot_rice_dynamics.py contigs --tbl-dir /groups/banfield/projects/multienv/findel/loot_rice/2026-11-16/tbl \
      && python bench/loot_rice_dynamics.py inventory && python bench/loot_rice_dynamics.py synthesis
Options: --out DIR (default the dynamics folder), --threads N (default 3, never more than 3), --tbl-dir DIR.

Coordinates in every table are 1-based closed; the column names say which sequence they are on. Element coordinates:
1 = first base of the element (the tRNA side is the element's last base when the element sits on the tRNA's minus strand,
as in the Sacchari_3 windows). Read depth is never used as evidence: states are called from reads that span / bridge the
state's diagnostic junctions (curated_cpr/summary/*/allele_reads*) or from contiguous assembly contigs.
"""
import argparse
import collections
import csv
import datetime
import glob
import math
import os
import re
import subprocess
import sys

import edlib
import mappy
import pandas as pd
import pyrodigal

R = '/groups/banfield/projects/multienv/findel'
CUR = R + '/curated_cpr'
SUM = CUR + '/summary/2026-11-06_50c1fe7'
SEAM = SUM + '/loot/seam'
GLUE = SUM + '/trna_glu_synteny'
OUTD = R + '/loot_rice/2026-11-16/dynamics'
CENSUS = R + '/loot_rice/2026-11-16'
BAKTA = '/home/shuaiw/miniconda3/envs/bakta_env/bin'
SB = '/shared/software/bin'
CM = R + '/cpr_elements/2026-11-09/pattern/RF03000.cm'
PFAM = '/shared/db/pfam/36/Pfam-A.hmm'
MINIMAP2 = '/home/shuaiw/miniconda3/envs/finddel/bin/minimap2'
SAMTOOLS = '/home/shuaiw/miniconda3/envs/finddel/bin/samtools'
RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def rc(s):
    return s[::-1].translate(RC)


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, executable='/bin/bash', **kw)


def fasta(fn):
    d, k = {}, None
    for line in open(fn):
        if line.startswith('>'):
            k = line[1:].split()[0]
            d[k] = []
        else:
            d[k].append(line.strip())
    return {k: ''.join(v).upper() for k, v in d.items()}


def write_fa(fn, d):
    with open(fn, 'w') as o:
        for k, v in d.items():
            o.write('>%s\n%s\n' % (k, v))


def fisher_2x2(a, b, c, d):
    """two-sided Fisher exact P for [[a, b], [c, d]] (no scipy in env finddel)"""
    n, r1, c1 = a + b + c + d, a + b, a + c

    def p(x):
        return math.comb(r1, x) * math.comb(n - r1, c1 - x) / math.comb(n, c1)
    p0 = p(a)
    lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
    return min(1.0, sum(p(x) for x in range(lo, hi + 1) if p(x) <= p0 * (1 + 1e-9)))


def sample_meta(name):
    """RES_22_06_09_W1_D1_B_MG_PACBIO -> date, compartment (from the name only: _B = bulk soil, RHZ = rhizosphere), plot code"""
    s = re.sub(r'_MG_PACBIO.*$', '', name)
    m = re.match(r'RES_(RHZ_)?(\d\d)_(\d\d)_(\d\d)_(\w+)', s)
    if not m:
        return dict(sample=s, date='', compartment='', plot='')
    date = '20%s-%s-%s' % (m.group(2), m.group(3), m.group(4))
    return dict(sample=s, date=date, compartment='rhizosphere' if m.group(1) else 'bulk', plot=m.group(5))


# ------------------------------------------------------------------------------------------------ module library
def element_seqs():
    """name -> (sequence, source).  Element = the catalogue element WITHOUT flanks.  reps.fna = element + 5,000 bp each side."""
    reps = fasta(SEAM + '/reps.fna')
    meta = pd.read_csv(SEAM + '/reps.tsv', sep='\t').set_index('element')
    win = fasta(SUM + '/site_gene_maps/windows.fna')
    wt = pd.read_csv(SUM + '/site_gene_maps/windows.tsv', sep='\t').set_index('allele')
    q = fasta(GLUE + '/modules_elsewhere/queries.fna')
    out = {}
    for e, s in reps.items():
        out[e] = (s[5000:5000 + int(meta.loc[e, 'elen'])], 'reps.fna %s' % e)
    # figure names: core = Cu-ICE core (34,377 bp), A = 7,095 bp module (E020), B = 7,874 bp module (E018), D = 15,618 bp element
    core = out['E001'][0][:34377]
    out['CORE'] = (core, 'E001[1:34377]')
    out['A71'] = (out['E020'][0], 'E020 (module A of the 2026-11-07 reports = "module B" of the figure)')
    out['B79'] = (out['E018'][0], 'E018 (module B of the reports = "module C" of the figure)')
    out['D156'] = (out['E004'][0][:15618], 'E004[1:15618] = IE-15.6')
    for a in ('E021_resident',):
        w = win[a]
        out['NACHT_res'] = (w[int(wt.loc[a, 'el_start']) - 1:int(wt.loc[a, 'el_end'])], 'windows.fna E021_resident')
    for k in ('B_0.6kb_unit', 'B_1.4kb_unit', 'B_1.2kb_unit', 'B_0.7kb_unit', 'B_667bp_unit', 'S3_1.2kb_segment'):
        out[k] = (q[k].upper(), 'queries.fna')
    return out


MOD_ORDER = ['CORE', 'A71', 'B79', 'D156', 'E004', 'E001', 'E011', 'E013', 'E007', 'E016', 'E014', 'E021', 'NACHT_res', 'E009',
             'E015', 'E018', 'E020', 'B_0.6kb_unit', 'B_1.4kb_unit', 'B_1.2kb_unit', 'B_0.7kb_unit', 'B_667bp_unit']
CTX_FLANK = 1500   # flank added for the gene call so that edge genes are complete


def cmd_modules(a):
    o = a.out + '/modules'
    os.makedirs(o, exist_ok=True)
    el = element_seqs()
    mods = {k: el[k][0] for k in MOD_ORDER if k in el}
    write_fa(o + '/modules.fna', mods)
    # LOOT on every module (both strands, GA cutoff)
    sh('%s/cmsearch --cut_ga --noali --cpu %d --tblout %s/loot.tbl %s %s/modules.fna > %s/loot.cmsearch.log' % (BAKTA, a.threads, o, CM, o, o))
    rows = []
    for line in open(o + '/loot.tbl'):
        if line[0] == '#':
            continue
        f = line.split()
        s, e = sorted((int(f[7]), int(f[8])))
        rows.append(dict(module=f[0], loot_start=s, loot_end=e, loot_strand=f[9], bits=float(f[14]), evalue=f[15]))
    loot = pd.DataFrame(rows, columns=['module', 'loot_start', 'loot_end', 'loot_strand', 'bits', 'evalue'])
    loot.to_csv(o + '/loot_in_modules.tsv', sep='\t', index=False)
    print('LOOT hits (GA):\n', loot.to_string())
    # genes: pyrodigal meta on the module, plus no flanks (the modules are element sequences); partial genes at the ends kept
    orfs = {}
    faa = open(o + '/orfs.faa', 'w')
    gf = pyrodigal.GeneFinder(meta=True)
    grows = []
    alias = {'E004', 'E001', 'E020', 'E018', 'E016'}     # identical to D156+B79 / CORE+A71 / A71 / B79 / the start of E007
    for m, s in mods.items():
        if m in alias:
            continue
        genes = gf.find_genes(s.encode())
        for i, g in enumerate(genes, 1):
            name = '%s|%d' % (m, i)
            prot = g.translate().rstrip('*')
            orfs[name] = prot
            faa.write('>%s\n%s\n' % (name, prot))
            grows.append(dict(module=m, orf=name, start=g.begin, end=g.end, strand='+' if g.strand == 1 else '-', aa=len(prot)))
    faa.close()
    genes = pd.DataFrame(grows)
    sh('%s/hmmsearch --cut_ga --cpu %d --noali --domtblout %s/orfs.pfam.domtbl %s %s/orfs.faa > /dev/null' % (SB, a.threads, o, PFAM, o))
    pf = collections.defaultdict(list)
    for line in open(o + '/orfs.pfam.domtbl'):
        if line[0] == '#':
            continue
        f = line.split()
        pf[f[0]].append((float(f[19]), int(f[17]), f[3]))      # ali_from-ordered below
    ann = {}
    for k, v in pf.items():
        seen = []
        for _, st, n in sorted(v, key=lambda x: x[1]):
            if n not in seen:
                seen.append(n)
        ann[k] = ','.join(seen)
    genes['pfam'] = [ann.get(x, '') for x in genes.orf]
    # weak Pfam hits (domain i-evalue <= 1e-3, not at GA): context only, never a call
    sh('%s/hmmsearch -E 1e-3 --domE 1e-3 --cpu %d --noali --domtblout %s/orfs.pfam_weak.domtbl %s %s/orfs.faa > /dev/null' % (SB, a.threads, o, PFAM, o))
    wk = collections.defaultdict(list)
    for line in open(o + '/orfs.pfam_weak.domtbl'):
        if line[0] == '#':
            continue
        f = line.split()
        if f[3] not in wk[f[0]]:
            wk[f[0]].append(f[3])
    genes['pfam_weak'] = [','.join(n for n in wk.get(x, []) if n not in ann.get(x, '').split(',')) for x in genes.orf]
    # LSR = Resolvase / Recombinase / Zn_ribbon_recom (large serine recombinase)
    genes['is_lsr'] = (genes.pfam.str.contains('Resolvase') | genes.pfam.str.contains('Recombinase') | genes.pfam.str.contains('Zn_ribbon_recom')) & (genes.aa >= 250)
    # relation to the LOOT of the module: signed order along the LOOT strand: downstream = after the 3' end of the LOOT RNA
    rel = []
    for _, g in genes.iterrows():
        L = loot[loot.module == g.module]
        if L.empty:
            rel.append(('', ''))
            continue
        L = L.iloc[0]
        s = 1 if L.loot_strand == '+' else -1
        mid = (g.start + g.end) / 2
        lm = (L.loot_start + L.loot_end) / 2
        side = 'downstream' if (mid - lm) * s > 0 else 'upstream'
        # gene strand relative to the LOOT strand
        same = 'same' if ((g.strand == '+') == (s == 1)) else 'opposite'
        rel.append((side, same))
    genes['loot_side'] = [r[0] for r in rel]
    genes['strand_vs_loot'] = [r[1] for r in rel]
    genes.to_csv(o + '/genes.tsv', sep='\t', index=False)
    # protein families of the LOOT-downstream ORF, the ORF upstream of it, and every LSR
    sh('%s/diamond makedb --in %s/orfs.faa -d %s/orfs --quiet && %s/diamond blastp -q %s/orfs.faa -d %s/orfs --very-sensitive -e 1e-5 '
       '--threads %d -o %s/orfs.self.tsv --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore --quiet' % (SB, o, o, SB, o, o, a.threads, o))
    sh('rm -f %s/orfs.dmnd' % o)
    # protein families: connected components of diamond hits >= 40 % identity over >= 50 % of the longer protein
    d_all = pd.read_csv(o + '/orfs.self.tsv', sep='\t', header=None, names='q s pid alen qlen slen e bits'.split())
    d = d_all
    d = d[(d.pid >= 40) & (d.alen / d[['qlen', 'slen']].max(axis=1) >= 0.5)]
    par = {x: x for x in genes.orf}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for q, t in zip(d.q, d.s):
        if q in par and t in par:
            par[find(q)] = find(t)
    root = {}
    genes['family'] = ['F%02d' % root.setdefault(find(x), len(root) + 1) for x in genes.orf]
    cnt = genes.family.value_counts()
    genes['family_size'] = [int(cnt[f]) for f in genes.family]
    genes.to_csv(o + '/genes.tsv', sep='\t', index=False)
    print('genes:', len(genes), ' LSR ORFs:', int(genes.is_lsr.sum()))
    loot_neighbours(o, genes, loot, d)
    lsr_matrix(o, genes, d_all)


def loot_neighbours(o, genes, loot, d):
    """for every LOOT: the nearest ORFs downstream (in the LOOT's own direction) and upstream, their strand relative to the LOOT,
    gap to the LOOT, protein family (>= 40 % identity, >= 50 % of the longer), Pfam, and the LSR (distance, strand)"""
    rows = []
    for m in loot.module.unique():
        if m in ('E001', 'E004', 'E020', 'E016'):
            continue
        L = loot[loot.module == m].iloc[0]
        sgn = 1 if L.loot_strand == '+' else -1
        g = genes[genes.module == m].copy()
        # coordinate along the LOOT direction: x = sgn * pos
        g['x0'] = [min(sgn * a_, sgn * b_) for a_, b_ in zip(g.start, g.end)]
        g['x1'] = [max(sgn * a_, sgn * b_) for a_, b_ in zip(g.start, g.end)]
        lo, hi = sorted((sgn * L.loot_start, sgn * L.loot_end))
        down = g[g.x0 >= hi - 60].sort_values('x0')
        up = g[g.x1 <= lo + 30].sort_values('x1', ascending=False)
        lsr = g[g.is_lsr]
        def desc(r, rel):
            if r is None:
                return ''
            gap = (r.x0 - hi) if rel == 'down' else (lo - r.x1)
            return '%s %daa %s %s gap %d bp %s %s' % (r.orf.split('|')[1], r.aa, 'same strand' if r.strand_vs_loot == 'same' else 'opposite strand', r.family, gap,
                                                      r.pfam, ('weak:' + r.pfam_weak) if r.pfam_weak and not r.pfam else '')
        dn = [down.iloc[i] for i in range(min(3, len(down)))]
        un = [up.iloc[i] for i in range(min(2, len(up)))]
        rows.append(dict(module=m, loot_start=int(L.loot_start), loot_end=int(L.loot_end), loot_strand=L.loot_strand, bits=L.bits,
                         down1=desc(dn[0] if dn else None, 'down'), down2=desc(dn[1] if len(dn) > 1 else None, 'down'), down3=desc(dn[2] if len(dn) > 2 else None, 'down'),
                         up1=desc(un[0] if un else None, 'up'), up2=desc(un[1] if len(un) > 1 else None, 'up'),
                         lsr='%s %daa %s, %d bp from the LOOT' % (lsr.iloc[0].orf.split('|')[1], lsr.iloc[0].aa, lsr.iloc[0].strand_vs_loot + ' strand',
                                                                  abs(((lsr.iloc[0].start + lsr.iloc[0].end) / 2) - (L.loot_start + L.loot_end) / 2)) if len(lsr) else 'no LSR ORF at GA'))
    pd.DataFrame(rows).to_csv(o + '/loot_neighbours.tsv', sep='\t', index=False)
    print(pd.DataFrame(rows)[['module', 'down1', 'down2', 'up1']].to_string())


def lsr_matrix(o, genes, d):
    lsr = list(genes[genes.is_lsr].orf) + ['B79|8']
    lsr = list(dict.fromkeys(lsr))
    x = d[d.q.isin(lsr) & d.s.isin(lsr)]
    best = {(q, t): (pid, al) for q, t, pid, al in zip(x.q, x.s, x.pid, x.alen)}
    with open(o + '/lsr_identity.tsv', 'w') as f:
        f.write('lsr\t' + '\t'.join(lsr) + '\n')
        for q in lsr:
            f.write(q + '\t' + '\t'.join('%.1f/%d' % best[(q, t)] if (q, t) in best else ('100' if q == t else '-') for t in lsr) + '\n')


# ------------------------------------------------------------------------------------------------ pairs
FLANK = 5000    # flank of the reps.fna sequences (element = reps[5000:5000+elen])
PAIRS = [
    # name, X, Y, category, what
    ('E011_vs_E013', 'E011', 'E013', 'ii', 'same element, with LOOT (E011) and without (E013): flanks and LSR 95 % nt'),
    ('A_vs_B', 'E020', 'E018', 'i', '7.1 kb module with LOOT (A) vs 7.9 kb module without LOOT (B) at the same tRNA-Glu(TTC)'),
    ('E007_vs_E016', 'E007', 'E016', 'iv', 'tandem array: LOOT unit (E016, 8.8 kb) + 9.6 kb LOOT-less unit (E007 = both)'),
]


def mafft_pair(x, y, thr):
    tmp = '%s/work_pair_%d.fa' % (OUTD, os.getpid())
    write_fa(tmp, {'X': x, 'Y': y})
    out = subprocess.run('%s/mafft --auto --thread %d --quiet %s' % (SB, thr, tmp), shell=True, check=True, capture_output=True, text=True).stdout
    os.remove(tmp)
    d, k = {}, None
    for line in out.splitlines():
        if line.startswith('>'):
            k = line[1:].strip()
            d[k] = []
        else:
            d[k].append(line.strip())
    return ''.join(d['X']).upper(), ''.join(d['Y']).upper()


def profile(ax, ay, win=101):
    """per alignment column: identity in a centred window of `win` columns (gap columns count as mismatches)"""
    n = len(ax)
    m = [1 if (ax[i] == ay[i] and ax[i] != '-') else 0 for i in range(n)]
    both = [1 if (ax[i] != '-' or ay[i] != '-') else 0 for i in range(n)]
    cm, cb = [0], [0]
    for i in range(n):
        cm.append(cm[-1] + m[i])
        cb.append(cb[-1] + both[i])
    h = win // 2
    prof = []
    for i in range(n):
        lo, hi = max(0, i - h), min(n, i + h + 1)
        prof.append((cm[hi] - cm[lo]) / max(1, cb[hi] - cb[lo]))
    return prof, m


def col_to_pos(ax):
    """alignment column -> 1-based residue position (0 for a gap column)"""
    pos, r = [], 0
    for c in ax:
        if c != '-':
            r += 1
            pos.append(r)
        else:
            pos.append(0)
    return pos


def diverged_segments(ax, ay, low=0.60, minlen=60, merge=60):
    """segments (alignment columns) whose window identity is < low, merged within `merge` columns, >= minlen columns long;
    every end is refined to the nearest column where the following 25 columns hold >= 24 identities on the conserved side"""
    prof, m = profile(ax, ay, 51)
    n = len(ax)
    seg, i = [], 0
    while i < n:
        if prof[i] < low:
            j = i
            while j + 1 < n and prof[j + 1] < low:
                j += 1
            seg.append([i, j])
            i = j + 1
        else:
            i += 1
    mg = []
    for s_ in seg:
        if mg and s_[0] - mg[-1][1] <= merge:
            mg[-1][1] = s_[1]
        else:
            mg.append(s_)
    mg = [s_ for s_ in mg if s_[1] - s_[0] + 1 >= minlen]
    out = []
    for s0, s1 in mg:
        # walk the left end back to the last column that ends a conserved stretch (24 / 25 identities), the right end forward
        l = s0
        while l > 25 and sum(m[l - 25:l]) < 24:
            l -= 1
        r = s1
        while r < n - 26 and sum(m[r + 1:r + 26]) < 24:
            r += 1
        out.append((l, r))
    # merge segments that overlap after refinement
    res = []
    for l, r in sorted(out):
        if res and l <= res[-1][1]:
            res[-1] = (res[-1][0], max(res[-1][1], r))
        else:
            res.append((l, r))
    return res


def exact_ext(ax, ay, col, step):
    """number of consecutive identical (non-gap) columns starting at `col` and moving by `step` (+1 / -1)"""
    k, i = 0, col
    while 0 <= i < len(ax) and ax[i] == ay[i] and ax[i] != '-':
        k += 1
        i += step
    return k


def cmd_pairs(a):
    o = a.out + '/pairs'
    os.makedirs(o, exist_ok=True)
    reps = fasta(SEAM + '/reps.fna')
    meta = pd.read_csv(SEAM + '/reps.tsv', sep='\t').set_index('element')
    genes = pd.read_csv(a.out + '/modules/genes.tsv', sep='\t', keep_default_na=False)
    loot = pd.read_csv(a.out + '/modules/loot_in_modules.tsv', sep='\t').set_index('module')
    rows = []
    for name, X, Y, cat, what in PAIRS:
        x, y = reps[X], reps[Y]
        ax, ay = mafft_pair(x, y, a.threads)
        px, py = col_to_pos(ax), col_to_pos(ay)
        prof, _ = profile(ax, ay)
        # profile table in 200-column steps
        with open('%s/%s.profile.tsv' % (o, name), 'w') as f:
            f.write('column\t%s_pos_elem\t%s_pos_elem\twindow_identity\n' % (X, Y))
            for i in range(0, len(ax), 100):
                f.write('%d\t%d\t%d\t%.3f\n' % (i + 1, px[i] - FLANK if px[i] else 0, py[i] - FLANK if py[i] else 0, prof[i]))
        for l, r in diverged_segments(ax, ay):
            def span(p, c0, c1):
                v = [q for q in p[c0:c1 + 1] if q]
                return (min(v), max(v)) if v else (None, None)
            xs, xe = span(px, l, r)
            ys, ye = span(py, l, r)
            # junction homology: exact identical columns running INTO the diverged segment from the left conserved side
            hl = exact_ext(ax, ay, l, +1)
            hr = exact_ext(ax, ay, r, -1)
            seq = lambda s_, a_, b_: (s_[a_ - 1:b_] if a_ else '')
            rows.append(dict(pair=name, category=cat, X=X, Y=Y,
                             X_start_elem=(xs - FLANK) if xs else '', X_end_elem=(xe - FLANK) if xe else '',
                             Y_start_elem=(ys - FLANK) if ys else '', Y_end_elem=(ye - FLANK) if ye else '',
                             X_len=(xe - xs + 1) if xs else 0, Y_len=(ye - ys + 1) if ys else 0,
                             kind='', identity_in_segment=round(sum(1 for i in range(l, r + 1) if ax[i] == ay[i] and ax[i] != '-') / (r - l + 1), 3),
                             exact_homology_left_bp=hl, exact_homology_right_bp=hr,
                             X_left40=seq(x, xs - 40 if xs else 0, xs - 1 if xs else 0) if xs else '',
                             X_right40=x[xe:xe + 40] if xe else '', Y_left40=seq(y, ys - 40, ys - 1) if ys else '', Y_right40=y[ye:ye + 40] if ye else ''))
        print(name, what, 'segments:', sum(1 for r in rows if r['pair'] == name))
    seg = pd.DataFrame(rows)
    # kind: only in one sequence (the other has <= 20 bp), non-homologous replacement (identity < 0.55 over both), or divergent homologue
    seg['kind'] = ['only in X' if r.Y_len <= 20 else 'only in Y' if r.X_len <= 20 else
                   'non-homologous replacement' if r.identity_in_segment < 0.55 else 'divergent homologue' for r in seg.itertuples()]
    seg.to_csv(o + '/diverged_segments.tsv', sep='\t', index=False)
    print(seg[['pair', 'kind', 'X_start_elem', 'X_end_elem', 'Y_start_elem', 'Y_end_elem', 'X_len', 'Y_len', 'identity_in_segment',
               'exact_homology_left_bp', 'exact_homology_right_bp']].to_string())
    # genes of every diverged segment (element coordinates) with their families
    gl = []
    for _, sg in seg.iterrows():
        for side, mod, s0, e0 in (('X', sg.X, sg.X_start_elem, sg.X_end_elem), ('Y', sg.Y, sg.Y_start_elem, sg.Y_end_elem)):
            if s0 == '':
                continue
            m = {'E020': 'A71', 'E018': 'B79', 'E016': 'E007'}.get(mod, mod)
            for _, g in genes[genes.module == m].iterrows():
                if g.end >= s0 and g.start <= e0:
                    gl.append(dict(pair=sg.pair, segment='%s:%d-%d' % (mod, s0, e0), side=side, module=mod, orf=g.orf, start=g.start, end=g.end,
                                   strand=g.strand, aa=g.aa, pfam=g.pfam, pfam_weak=g.pfam_weak, family=g.family, family_size=g.family_size))
    pd.DataFrame(gl).to_csv(o + '/segment_genes.tsv', sep='\t', index=False)


# ------------------------------------------------------------------------------------------------ states (reads)
# site_id: (species, reference genome, tRNA, junction text)
SITES = collections.OrderedDict([
    ('PB_Glu', dict(species='PB species (Sacchari_3 frame)', trna='tRNA-Glu(TTC)', where='Sacchari_3 313,031-355,669 (junctions 313,031 / 348,574 / 355,669)',
                    table='allele_reads', site='tRNA-Glu(TTC)')),
    ('PB_Gly', dict(species='PB species (Sacchari_3 frame)', trna='tRNA-Gly(GCC)', where='Sacchari_3 207,285', table='allele_reads', site='tRNA-Gly(GCC)')),
    ('PB_Asn', dict(species='PB species (Sacchari_3 frame)', trna='tRNA-Asn(GTT)', where='Sacchari_3 676,060', table='allele_reads', site='tRNA-Asn(GTT)')),
    ('B_Gly', dict(species='B-type Sacchari_B', trna='tRNA-Gly(GCC)', where='Sacchari_B 280,342', table='allele_reads_B', site='tRNA-Gly(GCC)')),
    ('B_Tyr', dict(species='B-type Sacchari_B', trna='tRNA-Tyr(GTA)', where='Sacchari_B 513,066', table='allele_reads_B', site='tRNA-Tyr(GTA)')),
    ('B_Glu', dict(species='B-type Sacchari_B', trna='tRNA-Glu(TTC)', where='Sacchari_B 191,815-193,913 (tRNA 191,815-191,889)', table='B_Glu', site='tRNA-Glu(TTC)')),
])
# state_id: (site_id, source allele id, label, LOOT module present, LOOT-covering rule (column of read_assignments, minimum bp) or None)
STATES = collections.OrderedDict([
    ('PB_Glu:empty', ('PB_Glu', 'GLU_empty', 'empty site (no Cu-ICE core)', False, None)),
    ('PB_Glu:core', ('PB_Glu', 'E001', 'Cu-ICE core only', False, None)),
    ('PB_Glu:core+A', ('PB_Glu', 'E020', 'core + 7.1 kb module A', True, ('left', 2271))),
    ('PB_Glu:core+B', ('PB_Glu', 'E018', 'core + 7.9 kb module B', False, None)),
    ('PB_Glu:D+B', ('PB_Glu', 'E004', 'IE-23.5 = 15.6 kb element D + module B (E004)', True, ('right', 9076))),
    ('PB_Gly:empty', ('PB_Gly', 'GLY_empty', 'empty site', False, None)),
    ('PB_Gly:E011', ('PB_Gly', 'E011', 'E011 (13.4 kb, LOOT)', True, ('right', 3276))),
    ('PB_Gly:E013', ('PB_Gly', 'E013', 'E013 (10.8 kb, LOOT-less sibling)', False, None)),
    ('PB_Asn:resident', ('PB_Asn', 'E021_resident', 'resident 8.9 kb element (LOOT-less)', False, None)),
    ('PB_Asn:NACHT', ('PB_Asn', 'E021', 'NACHT-IE (6.8 kb, LOOT)', True, ('right', 1839))),
    ('B_Gly:empty', ('B_Gly', 'GLY_empty', 'empty site', False, None)),
    ('B_Gly:unit9.6', ('B_Gly', 'E007_noE016', '9.6 kb LOOT-less unit alone (E016 unit absent)', False, None)),
    ('B_Gly:E016+unit9.6', ('B_Gly', 'E007', 'E007 = LOOT unit E016 (8.8 kb) + 9.6 kb unit', True, ('right', 2047))),
    ('B_Tyr:empty', ('B_Tyr', 'TYR_empty', 'empty site', False, None)),
    ('B_Tyr:E014', ('B_Tyr', 'E014', 'E014 (10.1 kb, LOOT)', True, ('right', 4270))),
    ('B_Glu:empty', ('B_Glu', 'empty site', 'empty site', False, None)),
    ('B_Glu:E028', ('B_Glu', '0.6 kb + 1.4 kb unit (E028, the assembly)', 'E028 = 0.6 kb + 1.4 kb units (assembly state)', False, None)),
    ('B_Glu:unit1.2', ('B_Glu', '1.2 kb unit alone', '1.2 kb unit alone', False, None)),
    ('B_Glu:unit0.7+1.2', ('B_Glu', '0.7 kb + 1.2 kb unit', '0.7 kb + 1.2 kb units', False, None)),
    ('B_Glu:unit667', ('B_Glu', '667 bp unit', '667 bp unit', False, None)),
    ('B_Glu:D', ('B_Glu', 'module D', 'module D (15.6 kb, LOOT) + 1.2 kb unit', True, ('D', 0))),
])
D_LOOT = (8949, 9076)     # LOOT in the E004 / D element coordinates (modules/loot_in_modules.tsv)


def sample_key(x):
    return re.sub(r'_MG_PACBIO$', '', x)


def load_state_reads():
    rows = []
    for table in ('allele_reads', 'allele_reads_B'):
        ar = pd.read_csv('%s/%s/allele_reads.tsv' % (SUM, table), sep='\t')
        ra = pd.read_csv('%s/%s/read_assignments.tsv' % (SUM, table), sep='\t')
        ra['sample'] = ra['sample'].map(sample_key)
        for sid, (site_id, allele, label, loot, rule) in STATES.items():
            sd = SITES[site_id]
            if sd['table'] != table:
                continue
            x = ar[(ar.site == sd['site']) & (ar.allele == allele)]
            for _, r in x.iterrows():
                cov = 0
                if rule and r.reads:
                    y = ra[(ra.site == sd['site']) & (ra.allele == allele) & (ra['sample'] == sample_key(r['sample']))]
                    cov = int((pd.to_numeric(y[rule[0]], errors='coerce') >= rule[1]).sum())
                rows.append(dict(site_id=site_id, state_id=sid, sample=sample_key(r['sample']), reads=int(r.reads), reads_covering_loot=cov,
                                 site_reads_total=int(r.reads_total), site_reads_other=int(r.other)))
    # B tRNA-Glu: the read chains of bench/cpr_trna_glu_synteny_B.py and the D reads of pb_elements_on_B
    rc_ = pd.read_csv(R + '/../findel/bench/figures/cpr_trna_glu_synteny_B/cpr_trna_glu_synteny_B_reads.csv') if False else \
        pd.read_csv('/home/shuaiw/Finddel/bench/figures/cpr_trna_glu_synteny_B/cpr_trna_glu_synteny_B_reads.csv')
    rc_['sample'] = rc_['sample'].map(sample_key)
    dreads = pd.read_csv(GLUE + '/pb_elements_on_B/reads_with_pb_element.tsv', sep='\t')
    dreads['sample'] = dreads['sample'].map(sample_key)
    dreads['covers'] = (dreads.el_start <= D_LOOT[0]) & (dreads.el_end >= D_LOOT[1])
    tot = rc_[~rc_.allele.str.startswith('uninformative')].groupby('sample').size()
    tot_all = rc_.groupby('sample').size()
    smp = sorted(set(rc_['sample']) | set(sample_list()))
    for sid, (site_id, allele, label, loot, rule) in STATES.items():
        if site_id != 'B_Glu':
            continue
        for smp_ in smp:
            n = int(((rc_['sample'] == smp_) & (rc_.allele == allele)).sum())
            cov = int(dreads[(dreads['sample'] == smp_)].covers.sum()) if allele == 'module D' else 0
            rows.append(dict(site_id=site_id, state_id=sid, sample=smp_, reads=n, reads_covering_loot=cov,
                             site_reads_total=int(tot.get(smp_, 0)), site_reads_other=int(tot_all.get(smp_, 0) - tot.get(smp_, 0))))
    return pd.DataFrame(rows)


def sample_list():
    return [sample_key(x.split()[0]) for x in open(CUR + '/samples.tsv').read().splitlines()[1:] if x.strip()]


def cmd_states(a):
    o = a.out + '/states'
    os.makedirs(o, exist_ok=True)
    long = load_state_reads()
    meta = pd.DataFrame([sample_meta(x) for x in sample_list()])
    meta.to_csv(o + '/samples.tsv', sep='\t', index=False)
    long = long.merge(meta, on='sample', how='left')
    long.insert(2, 'loot', [STATES[s][3] for s in long.state_id])
    long.insert(3, 'state_label', [STATES[s][2] for s in long.state_id])
    long.to_csv(o + '/state_reads_long.tsv', sep='\t', index=False)
    # per state summary
    summ = []
    for sid, g in long.groupby('state_id', sort=False):
        g1 = g[g.reads > 0]
        summ.append(dict(state_id=sid, site_id=g.site_id.iloc[0], label=STATES[sid][2], loot_module=STATES[sid][3], reads=int(g.reads.sum()),
                         reads_covering_loot=int(g.reads_covering_loot.sum()), samples=g1['sample'].nunique(), dates=g1.date.nunique(),
                         reads_bulk=int(g[g.compartment == 'bulk'].reads.sum()), reads_rhizosphere=int(g[g.compartment == 'rhizosphere'].reads.sum()),
                         samples_bulk=g1[g1.compartment == 'bulk']['sample'].nunique(), samples_rhizosphere=g1[g1.compartment == 'rhizosphere']['sample'].nunique(),
                         first_date=g1.date.min() if len(g1) else '', last_date=g1.date.max() if len(g1) else ''))
    summ = pd.DataFrame(summ)
    summ.to_csv(o + '/state_summary.tsv', sep='\t', index=False)
    print(summ.to_string())
    # site x sample matrices and coexistence
    co = []
    for site_id, g in long.groupby('site_id', sort=False):
        mat = g.pivot_table(index='sample', columns='state_id', values='reads', aggfunc='sum', fill_value=0)
        mat = mat.merge(meta.set_index('sample')[['date', 'compartment', 'plot']], left_index=True, right_index=True).sort_values(['date', 'compartment', 'plot'])
        mat['site_informative_reads'] = g.groupby('sample').site_reads_total.first()
        mat.to_csv('%s/matrix_%s.tsv' % (o, site_id), sep='\t')
        sts = [c for c in mat.columns if c.startswith(site_id + ':')]
        for smp, r in mat.iterrows():
            have = [c for c in sts if r[c] > 0]
            loot_have = [c for c in have if STATES[c][3]]
            co.append(dict(site_id=site_id, sample=smp, date=r.date, compartment=r.compartment, plot=r.plot, informative_reads=int(r.site_informative_reads),
                           n_states=len(have), states=';'.join('%s:%d' % (c.split(':')[1], r[c]) for c in have),
                           loot_state_present=int(bool(loot_have)) if have else '', lootless_state_present=int(len(have) > len(loot_have)) if have else '',
                           both=int(bool(loot_have) and len(have) > len(loot_have))))
    co = pd.DataFrame(co)
    co.to_csv(o + '/coexistence_per_sample.tsv', sep='\t', index=False)
    print(co.groupby('site_id').agg(samples_with_reads=('n_states', lambda x: int((x > 0).sum())), with_2plus_states=('n_states', lambda x: int((x >= 2).sum())),
                                    loot_and_lootless_in_one_sample=('both', lambda x: int(pd.to_numeric(x, errors='coerce').sum()))).to_string())
    # by date
    bd = long[long.reads > 0].groupby(['site_id', 'date', 'state_id']).agg(reads=('reads', 'sum'), samples=('sample', 'nunique')).reset_index()
    bd.to_csv(o + '/by_date.tsv', sep='\t', index=False)
    # compartment and date tests on the sample-level presence of the LOOT state (informative samples only)
    tests = []
    rng = __import__('random').Random(20261116)
    dates = sorted(meta.date.unique())
    dix = {d: i for i, d in enumerate(dates)}
    for site_id, g in co[co.n_states > 0].groupby('site_id', sort=False):
        g = g.copy()
        g['loot'] = g.loot_state_present.astype(int)
        b = g[g.compartment == 'bulk']
        r_ = g[g.compartment == 'rhizosphere']
        a_, b_, c_, d_ = int(b.loot.sum()), int(len(b) - b.loot.sum()), int(r_.loot.sum()), int(len(r_) - r_.loot.sum())
        pf = fisher_2x2(a_, b_, c_, d_) if min(a_ + b_, c_ + d_) else float('nan')
        # date: permutation test of the mean date index of samples with vs without the LOOT state
        x = [dix[d] for d in g.date]
        y = list(g.loot)
        def stat(yy):
            w = [xi for xi, yi in zip(x, yy) if yi]
            n = [xi for xi, yi in zip(x, yy) if not yi]
            return (sum(w) / len(w) - sum(n) / len(n)) if w and n else 0.0
        obs = stat(y)
        ge = sum(1 for _ in range(10000) if abs(stat(rng.sample(y, len(y)))) >= abs(obs) - 1e-12)
        # reads-level: LOOT reads / informative state reads, bulk vs rhizosphere (descriptive; reads of one sample are not independent)
        gl = long[(long.site_id == site_id)]
        lr = gl[gl.loot].groupby('compartment').reads.sum()
        ar_ = gl.groupby('compartment').reads.sum()
        tests.append(dict(site_id=site_id, samples_informative=len(g), loot_present_bulk='%d/%d' % (a_, a_ + b_), loot_present_rhizosphere='%d/%d' % (c_, c_ + d_),
                          fisher_P_compartment=round(pf, 3) if pf == pf else '', loot_reads_bulk='%d/%d' % (lr.get('bulk', 0), ar_.get('bulk', 0)),
                          loot_reads_rhizosphere='%d/%d' % (lr.get('rhizosphere', 0), ar_.get('rhizosphere', 0)),
                          mean_date_index_diff_loot_minus_not=round(obs, 2), permutation_P_date=round((ge + 1) / 10001, 3)))
    tests = pd.DataFrame(tests)
    tests.to_csv(o + '/tests.tsv', sep='\t', index=False)
    print(tests.to_string())
    # cross-site: sample presence of a LOOT state at each site
    pres = co.pivot_table(index='sample', columns='site_id', values='loot_state_present', aggfunc='first')
    pres = pres.apply(pd.to_numeric, errors='coerce')
    pres = pres.merge(meta.set_index('sample'), left_index=True, right_index=True)
    pres.to_csv(o + '/loot_presence_by_sample.tsv', sep='\t')
    cs = []
    sites = [c for c in pres.columns if c in SITES]
    for i, s1 in enumerate(sites):
        for s2 in sites[i + 1:]:
            x = pres[[s1, s2]].dropna()
            if len(x) < 4:
                continue
            a_ = int(((x[s1] == 1) & (x[s2] == 1)).sum()); b_ = int(((x[s1] == 1) & (x[s2] == 0)).sum())
            c_ = int(((x[s1] == 0) & (x[s2] == 1)).sum()); d_ = int(((x[s1] == 0) & (x[s2] == 0)).sum())
            cs.append(dict(site_a=s1, site_b=s2, samples_both_informative=len(x), both_LOOT=a_, a_only=b_, b_only=c_, neither=d_, fisher_P=round(fisher_2x2(a_, b_, c_, d_), 3)))
    pd.DataFrame(cs).to_csv(o + '/cross_site_loot_presence.tsv', sep='\t', index=False)
    print(pd.DataFrame(cs).to_string())


# ------------------------------------------------------------------------------------------------ contigs (assemblies)
WIN = 30000       # window around a LOOT hit / around the modules of a contig
GENOMES = {'Sacchari_3': 'Complete_PB_Saccharibacteria-3-RHA_A145__s577.ctg000583c', 'Sacchari_B': 'Complete_B-type_Saccharibacteria-B-RHA_A167__s3961.ctg003980c'}
# site junctions on the two reference genomes (1-based; the base before the element / the last base of a resident element):
# allele_reads/constructs.tsv + allele_reads_B/constructs.tsv, README.md of both
SITE_JUNCTIONS = [
    ('PB_Pro', 'Sacchari_3', 157908), ('PB_Pro', 'Sacchari_3', 161173), ('PB_Arg', 'Sacchari_3', 173233), ('PB_Arg', 'Sacchari_3', 183242),
    ('PB_Gly', 'Sacchari_3', 207285), ('PB_Glu', 'Sacchari_3', 313031), ('PB_Glu', 'Sacchari_3', 314197), ('PB_Glu', 'Sacchari_3', 348574),
    ('PB_Gln385', 'Sacchari_3', 385417), ('PB_Gln631', 'Sacchari_3', 631419), ('PB_Asn', 'Sacchari_3', 676060), ('PB_Asn', 'Sacchari_3', 684990),
    ('PB_ychF', 'Sacchari_3', 936445),
    ('B_Lys109', 'Sacchari_B', 109974), ('B_Pro', 'Sacchari_B', 138634), ('B_Lys176', 'Sacchari_B', 176102), ('B_Glu', 'Sacchari_B', 191890),
    ('B_Glu', 'Sacchari_B', 193913), ('B_Gly', 'Sacchari_B', 280342), ('B_Gly', 'Sacchari_B', 298734), ('B_Gln', 'Sacchari_B', 388032),
    ('B_Tyr', 'Sacchari_B', 513066), ('B_Asn', 'Sacchari_B', 614045), ('B_ychF', 'Sacchari_B', 854106)]
SITE_TOL = 1500
# non-redundant module library for the assembly step (name -> sequence); E016 unit = first 8,803 bp of E007
ALIGN_MODULES = ['CORE', 'A71', 'B79', 'D156', 'E011', 'E013', 'E014', 'E021', 'NACHT_res', 'E009', 'E015', 'E002', 'E003', 'E005', 'E006', 'E008', 'E010',
                 'E012', 'E017', 'E019', 'E022', 'E023', 'B_0.6kb_unit', 'B_1.4kb_unit', 'B_1.2kb_unit', 'B_0.7kb_unit', 'B_667bp_unit']
# modules whose presence / absence is the state of a LOOT site; any other library module that lies INSIDE one contiguous host alignment is a resident
# element of the reference genome (e.g. the UmuC-IE E015 at tRNA-Arg in Sacchari_3), not an allele of the site
SITE_MODULES = {'CORE', 'A71', 'B79', 'D156', 'E011', 'E013', 'E016unit', 'E007unit2', 'E014', 'E021', 'NACHT_res', 'E009', 'B_0.6kb_unit', 'B_1.4kb_unit',
                'B_1.2kb_unit', 'B_0.7kb_unit', 'B_667bp_unit'}


def assembly_paths():
    d = {}
    for line in open(CENSUS + '/assemblies.txt'):
        p = line.strip()
        if p:
            d[os.path.basename(os.path.dirname(p))] = p
    return d


def asm_sample(asm):
    m = re.match(r'RHA_A\d+_(RES_.*)_MG_PACBIO', asm)
    return m.group(1) if m else asm


def module_library(a):
    el = element_seqs()
    lib = {}
    for k in ALIGN_MODULES:
        if k == 'CORE':
            lib[k] = el['CORE'][0]
        elif k == 'A71':
            lib[k] = el['A71'][0]
        elif k == 'B79':
            lib[k] = el['B79'][0]
        elif k == 'D156':
            lib[k] = el['D156'][0]
        elif k in el:
            lib[k] = el[k][0]
    lib['E016unit'] = el['E007'][0][:8803]
    lib['E007unit2'] = el['E007'][0][8803:]
    return lib


def paf_rows(cmd):
    out = subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout
    for line in out.splitlines():
        p = line.split('\t')
        de = [x for x in p[12:] if x.startswith('de:f:')]
        cg = [x for x in p[12:] if x.startswith('cg:Z:')]
        yield dict(q=p[0], ql=int(p[1]), qs=int(p[2]) + 1, qe=int(p[3]), strand=p[4], t=p[5], tl=int(p[6]), ts=int(p[7]) + 1, te=int(p[8]),
                   bl=int(p[10]), mapq=int(p[11]), ident=1 - float(de[0][5:]) if de else int(p[9]) / int(p[10]), cg=cg[0][5:] if cg else '')


def core_overlap(r, cq, ct):
    """aligned columns of a PAF row (cigar walk) whose query AND target positions are both outside (out) / both inside (inn) the given
    core intervals (1-based closed).  A single long alignment that runs through the LOOT core and on into the flanks on both sides counts
    for BOTH the site (out) and the element (inn); the earlier test (block entirely outside / inside) never grouped such windows."""
    out = inn = 0
    q = r['qs'] if r['strand'] == '+' else r['qe']
    t = r['ts']
    dq = 1 if r['strand'] == '+' else -1
    for n, op in re.findall(r'(\d+)([MIDN=X])', r['cg']):
        n = int(n)
        if op in 'M=X':
            # split the run at the core borders: sample in 100 bp steps (resolution is enough for kb-scale criteria)
            for k in range(0, n, 100):
                m = min(100, n - k)
                qm = q + dq * (k + m // 2)
                tm = t + k + m // 2
                iq = cq[0] <= qm <= cq[1]
                it = ct[0] <= tm <= ct[1]
                if iq and it:
                    inn += m
                elif not iq and not it:
                    out += m
            q += dq * n
            t += n
        elif op == 'I':
            q += dq * n
        else:
            t += n
    return out, inn


def split_blocks(h, qname, minindel=300):
    """a mappy hit cut at every insertion / deletion >= minindel: a long insertion of an element (module) inside an alignment to a
    genome that lacks it must not count as host"""
    out, r, q = [], h.r_st, (h.q_st if h.strand == 1 else h.q_en)
    cur = None
    longind = sum(n for n, op in h.cigar if op in (1, 2) and n >= minindel)
    ident = 1 - (h.NM - longind) / max(1, h.blen - longind)      # edit distance without the long insertions / deletions
    for n, op in h.cigar:
        if op == 0:
            if cur is None:
                cur = [r, q]
            r += n
            q += n if h.strand == 1 else -n
            end = (r, q)
        elif (op == 1 or op == 2) and n >= minindel:
            if cur is not None:
                out.append((cur, end))
                cur = None
            if op == 1:
                q += n if h.strand == 1 else -n
            else:
                r += n
        else:
            if cur is None:
                cur = [r, q]
            if op == 1:
                q += n if h.strand == 1 else -n
            elif op == 2:
                r += n
            end = (r, q)
    if cur is not None:
        out.append((cur, end))
    res = []
    for (r0, q0), (r1, q1) in out:
        qs, qe = (q0, q1) if h.strand == 1 else (q1, q0)
        res.append(dict(q=qname, ql=h.q_en, qs=qs + 1, qe=qe, strand='+' if h.strand == 1 else '-', t=h.ctg, tl=h.ctg_len, ts=r0 + 1, te=r1,
                        bl=r1 - r0, mapq=h.mapq, ident=ident))
    return res


def read_tbl(fn):
    for line in open(fn):
        if line[0] == '#' or not line.strip():
            continue
        f = line.split()
        s, e = sorted((int(f[7]), int(f[8])))
        yield dict(contig=f[0], start=s, end=e, strand=f[9], score=float(f[14]), evalue=f[15])


def merge_windows(items, flank):
    """items: (contig, start, end) -> merged windows per contig"""
    by = collections.defaultdict(list)
    for c, s_, e in items:
        by[c].append((s_, e))
    out = []
    for c, v in by.items():
        v.sort()
        cur = [v[0][0] - flank, v[0][1] + flank]
        for s_, e in v[1:]:
            if s_ - flank <= cur[1]:
                cur[1] = max(cur[1], e + flank)
            else:
                out.append((c, cur[0], cur[1]))
                cur = [s_ - flank, e + flank]
        out.append((c, cur[0], cur[1]))
    return out


def group_windows(a, w, wins, df, mods, loot_hits):
    """site groups and element groups across ALL windows (also the census windows at sites that are not among the curated ones):
    windows are aligned to each other (minimap2 asm20, all-vs-all); two windows are the SAME SITE when they share a block >= 2 kb at
    >= 95 % identity that lies outside the 'core' of both (the LOOT hit +- 8 kb and the module blocks +- 1 kb), the SAME ELEMENT when
    they share >= 3 kb at >= 98 % inside both cores.  Adds columns site_group / element_group to df, writes the flank sequences of every
    site group (site_group_flanks.fna) so that a SLURM search of the 30 assemblies for LOOT-less alleles of the same site can start from them."""
    keys = ['%s|%s:%d-%d' % (x['assembly'], x['contig'], x['win_start'], x['win_end']) for x in wins]
    core = {}
    for k in keys:
        iv = [(h['start'] - 8000, h['end'] + 8000) for h in loot_hits.get(k, [])] + [(b['ts'] - 1000, b['te'] + 1000) for b in mods.get(k, [])
                                                                                    if b['bl'] >= 300 and b['ident'] >= 0.9]
        core[k] = (min(i[0] for i in iv), max(i[1] for i in iv)) if iv else (1, 1)
    sh('%s -x asm20 -c -N 200 -p 0.1 -t %d %s/windows.fna %s/windows.fna > %s/win_vs_win.paf 2> /dev/null' % (MINIMAP2, a.threads, w, w, w))
    par = {k: k for k in keys}
    parE = {k: k for k in keys}

    def find(p_, x):
        while p_[x] != x:
            p_[x] = p_[p_[x]]
            x = p_[x]
        return x
    for r in paf_rows('cat %s/win_vs_win.paf' % w):
        if r['q'] == r['t']:
            continue
        cq, ct = core[r['q']], core[r['t']]
        if r['cg']:
            out, inn = core_overlap(r, cq, ct)
            same_site = out >= 2000 and r['ident'] >= 0.95
            same_el = inn >= 3000 and r['ident'] >= 0.98
        else:
            inq = r['qs'] >= cq[0] and r['qe'] <= cq[1]
            int_ = r['ts'] >= ct[0] and r['te'] <= ct[1]
            outq = r['qe'] < cq[0] or r['qs'] > cq[1]
            outt = r['te'] < ct[0] or r['ts'] > ct[1]
            same_site = outq and outt and r['bl'] >= 2000 and r['ident'] >= 0.95
            same_el = inq and int_ and r['bl'] >= 3000 and r['ident'] >= 0.98
        if same_site:
            par[find(par, r['q'])] = find(par, r['t'])
        if same_el:
            parE[find(parE, r['q'])] = find(parE, r['t'])
    gid, eid = {}, {}
    sg, eg = [], []
    for k in keys:
        sg.append('SG%02d' % gid.setdefault(find(par, k), len(gid) + 1))
        eg.append('EG%02d' % eid.setdefault(find(parE, k), len(eid) + 1))
    df['site_group'] = sg
    df['element_group'] = eg
    cnt = df.site_group.value_counts()
    df['site_group_size'] = [int(cnt[g]) for g in df.site_group]
    # flanks of every site group with > 1 window: the two core-free ends of its longest window
    fl = {}
    for g, grp in df.groupby('site_group'):
        if len(grp) < 2:
            continue
        i = grp.index[0]
        k = keys[i]
        seq = wins[i]['seq']
        c0, c1 = core[k]
        if c0 > 2000:
            fl['%s|left_flank|%s' % (g, k)] = seq[:max(0, c0 - 1)]
        if len(seq) - c1 > 2000:
            fl['%s|right_flank|%s' % (g, k)] = seq[c1:]
    write_fa(a.out + '/contigs/site_group_flanks.fna', fl)


def cmd_contigs(a):
    import pysam
    o = a.out + '/contigs'
    w = o + '/work'
    os.makedirs(w, exist_ok=True)
    os.makedirs(w + '/fai', exist_ok=True)
    asm = assembly_paths()
    # ---- 1. the contigs to look at: (a) the contigs that carry a module of the tRNA-Glu site (module_loci_RES.tsv), (b) every census LOOT hit
    ml = pd.read_csv(GLUE + '/modules_elsewhere/module_loci_RES.tsv', sep='\t')
    jobs = collections.defaultdict(list)           # assembly -> [(contig, start, end, why)]
    for asm_id, g in ml.groupby('assembly'):
        for c, gg in g.groupby('contig'):
            jobs[asm_id].append((c, int(gg.contig_start.min()), int(gg.contig_end.max()), 'module_loci_RES'))
    covered = []
    tbls = sorted(glob.glob(a.tbl_dir + '/*.tbl'))
    for fn in tbls:
        stem = os.path.basename(fn)[:-4]
        asm_id = next((k for k, v in asm.items() if stem in (k, os.path.basename(v), os.path.basename(v).replace('.fa', ''))
                       or asm_sample(k) == stem.replace('_MG_PACBIO', '') or stem.startswith(k)), None)
        if asm_id is None:
            print('census table without a matching assembly:', fn)
            continue
        covered.append(asm_id)
        for h in read_tbl(fn):
            jobs[asm_id].append((h['contig'], h['start'], h['end'], 'census'))
    # a window: merged per contig, +-WIN
    wins = []
    for asm_id, lst in jobs.items():
        fa = asm[asm_id]
        idx = fa + '.fai'
        if not os.path.exists(idx):
            idx = '%s/fai/%s.fai' % (w, asm_id)
            if not os.path.exists(idx):
                sh('%s faidx --fai-idx %s %s' % (SAMTOOLS, idx, fa))   # index copy under the output folder, assembly folders are read-only
        ff = pysam.FastaFile(fa, filepath_index=idx)
        why = {}
        for c, s_, e, y in lst:
            why.setdefault(c, set()).add(y)
        for c, s_, e in merge_windows([(c, s_, e) for c, s_, e, _ in lst], WIN):
            L = ff.get_reference_length(c)
            s1, e1 = max(1, s_), min(L, e)
            wins.append(dict(assembly=asm_id, sample=asm_sample(asm_id), contig=c, contig_len=L, win_start=s1, win_end=e1,
                             why=','.join(sorted(why[c])), seq=ff.fetch(c, s1 - 1, e1).upper()))
    print('windows:', len(wins), ' total bp:', sum(len(x['seq']) for x in wins), ' census tables used:', len(covered))
    wfa = {'%s|%s:%d-%d' % (x['assembly'], x['contig'], x['win_start'], x['win_end']): x['seq'] for x in wins}
    write_fa(w + '/windows.fna', wfa)
    sh('%s/cmsearch --cut_ga --noali --cpu %d --tblout %s/windows.loot.tbl %s %s/windows.fna > %s/windows.cmsearch.log' % (BAKTA, a.threads, w, CM, w, w))
    loot_hits = collections.defaultdict(list)
    for h in read_tbl(w + '/windows.loot.tbl'):
        loot_hits[h['contig']].append(h)
    # ---- 2. alignments of every window to the two reference genomes and to the module library
    gen = {}
    for g, c in GENOMES.items():
        gen[g] = fasta('%s/genomes/%s.fasta' % (CUR, c))[c]
    write_fa(w + '/refs.fna', {g: s_ for g, s_ in gen.items()})
    lib = module_library(a)
    write_fa(w + '/modlib.fna', lib)
    sh('%s -x asm20 -c -N 1000 -p 0.1 -t %d %s/windows.fna %s/modlib.fna > %s/modlib_vs_win.paf 2> /dev/null' % (MINIMAP2, a.threads, w, w, w))
    refs = collections.defaultdict(list)
    al = mappy.Aligner(w + '/refs.fna', preset='asm20', n_threads=a.threads)
    for key_, seq_ in wfa.items():
        for h in al.map(seq_):
            if not h.is_primary:
                continue
            for r in split_blocks(h, key_):
                if r['bl'] >= 1000 and r['ident'] >= 0.85:
                    refs[key_].append(r)
    mods = collections.defaultdict(list)
    for r in paf_rows('cat %s/modlib_vs_win.paf' % w):          # query = module, target = window
        if r['bl'] >= 300 and r['ident'] >= 0.90:
            mods[r['t']].append(r)
    # ---- 3. per window: module chain (best non-overlapping module blocks along the window), host blocks, LOOT, site
    rows, brows = [], []
    for x in wins:
        key = '%s|%s:%d-%d' % (x['assembly'], x['contig'], x['win_start'], x['win_end'])
        L = len(x['seq'])
        blocks = []
        for r in sorted(mods.get(key, []), key=lambda r: -r['bl'] * r['ident']):
            # window coordinates are in the target of this paf (t*): 1-based within the window
            if any(min(r['te'], b['te']) - max(r['ts'], b['ts']) > 0.5 * min(r['te'] - r['ts'], b['te'] - b['ts']) for b in blocks):
                continue
            blocks.append(r)
        raw_hosts = [r for r in refs.get(key, []) if r['bl'] >= 2000]
        resident = [b for b in blocks if b['q'] not in SITE_MODULES and any(
            min(b['te'], r['qe']) - max(b['ts'], r['qs']) >= 0.8 * (b['te'] - b['ts']) for r in raw_hosts)]
        blocks = [b for b in blocks if b not in resident]
        blocks.sort(key=lambda r: r['ts'])
        hosts = []
        for r in sorted(refs.get(key, []), key=lambda r: -r['bl']):
            if any(min(r['qe'], b['te']) - max(r['qs'], b['ts']) > 0.5 * (r['qe'] - r['qs']) for b in blocks):
                continue          # a reference block inside a module block is the module, not host
            hosts.append(r)
        hosts.sort(key=lambda r: r['qs'])
        loot = [h for h in loot_hits.get(key, [])]
        # flip so that the window reads as in the Sacchari_3 windows (host | modules | tRNA) when the host aligns on the - strand
        # orientation: the module library is written in the Sacchari_3 window orientation (host | modules | tRNA); the modules' strands decide,
        # the host blocks' strands only when no module aligned
        if blocks:
            flip = sum(b['bl'] for b in blocks if b['strand'] == '-') > sum(b['bl'] for b in blocks if b['strand'] == '+')
        else:
            hs = [r for r in hosts if r['bl'] >= 2000]
            flip = bool(hs) and sum(r['bl'] for r in hs if r['strand'] == '-') > sum(r['bl'] for r in hs if r['strand'] == '+')
        genome = collections.Counter()
        for r in hosts:
            genome[r['t']] += r['bl']
        host_genome = genome.most_common(1)[0][0] if genome else ''
        feats = []
        for b in blocks:
            feats.append((b['ts'], b['te'], b['q'], 'module', round(b['ident'], 4), b['strand']))
        for h in loot:
            feats.append((h['start'], h['end'], 'LOOT', 'loot', h['score'], h['strand']))
        feats.sort()
        if flip:
            feats = [(L - e + 1, L - s_ + 1, n, k, i, '+' if st == '-' else '-') for s_, e, n, k, i, st in feats[::-1]]
        # site: boundaries of host blocks (genome coordinates) next to the nearest known junction
        sites = collections.Counter()
        for r in hosts:
            if r['bl'] < 2000:
                continue
            for pos in (r['ts'], r['te']):
                for site, g, j in SITE_JUNCTIONS:
                    if g == r['t'] and abs(pos - j) <= SITE_TOL:
                        sites[site] += 1
        site = sites.most_common(1)[0][0] if sites else ''
        edge_left = bool(hosts) and min(r['qs'] for r in hosts) <= 1 + 50
        chain = ' | '.join('%s%s' % (n, '(LOOT@%d-%d)' % (s_, e) if k == 'loot' else '') if k == 'loot' else '%s[%d-%d,%.3f]' % (n, s_, e, i)
                           for s_, e, n, k, i, st in feats)
        # LOOT inside which module block
        # state = the module blocks in tRNA-proximal-last order (host | CORE > A71 | tRNA) with LOOT marked on the module that holds it
        mod_order = [b for b in (blocks[::-1] if flip else blocks)]
        loot_mods = set()
        for h in loot:
            for b in blocks:
                if b['ts'] <= (h['start'] + h['end']) // 2 <= b['te']:
                    loot_mods.add(b['q'])
        state = '>'.join(b['q'] + ('*' if b['q'] in loot_mods else '') for b in mod_order)
        left_trunc = x['win_start'] == 1 and bool(blocks) and min(b['ts'] for b in blocks) <= 50
        right_trunc = x['win_end'] == x['contig_len'] and bool(blocks) and max(b['te'] for b in blocks) >= L - 50
        loot_in = []
        for h in loot:
            m = [b['q'] for b in blocks if b['ts'] <= (h['start'] + h['end']) // 2 <= b['te']]
            loot_in.append(m[0] if m else 'no module block')
        rows.append(dict(assembly=x['assembly'], sample=x['sample'], contig=x['contig'], contig_len=x['contig_len'], win_start=x['win_start'], win_end=x['win_end'],
                         why=x['why'], n_loot=len(loot), loot_in_window_bp='; '.join('%d-%d%s(%.1f)' % (h['start'], h['end'], h['strand'], h['score']) for h in loot),
                         loot_in_module='; '.join(loot_in), module_blocks=';'.join(b['q'] for b in sorted(blocks, key=lambda r: r['ts'])), resident_host_elements=';'.join(b['q'] for b in resident),
                         host_genome=host_genome, host_ident=round(sum(r['ident'] * r['bl'] for r in hosts) / max(1, sum(r['bl'] for r in hosts)), 4) if hosts else '',
                         site=site, state_tRNA_proximal_last=state, contig_end_inside_module=('left' if left_trunc else '') + ('right' if right_trunc else ''),
                         has_host_flank=bool(hosts), window_flipped=flip, chain_window_coordinates=chain))
        for b in blocks:
            brows.append(dict(window=key, module=b['q'], win_start=b['ts'], win_end=b['te'], strand=b['strand'], aligned_bp=b['bl'], identity=round(b['ident'], 4)))
        for r in hosts:
            brows.append(dict(window=key, module='HOST:' + r['t'], win_start=r['qs'], win_end=r['qe'], strand=r['strand'], aligned_bp=r['bl'], identity=round(r['ident'], 4),
                              ref_start=r['ts'], ref_end=r['te']))
    df = pd.DataFrame(rows)
    group_windows(a, w, wins, df, mods, loot_hits)
    df.to_csv(o + '/windows.tsv', sep='\t', index=False)
    pd.DataFrame(brows).to_csv(o + '/blocks.tsv', sep='\t', index=False)
    open(o + '/coverage.txt', 'w').write('assemblies with a census table read: %d of %d\n%s\nassemblies with module-site windows only: %d\n' % (
        len(set(covered)), len(asm), '\n'.join(sorted(set(covered))), len(set(df.assembly)) if len(df) else 0))
    print(df[['sample', 'contig', 'contig_len', 'n_loot', 'state_tRNA_proximal_last', 'contig_end_inside_module', 'host_genome', 'site']].to_string())


# ------------------------------------------------------------------------------------------------ inventory
ELEMENT_LEN = {'E001': (41472, 42638), 'E004': (23482,), 'E007': (18392,), 'E016': (8803,), 'E011': (13384, 13387), 'E014': (10086,), 'E020': (7095,), 'E021': (6827,)}
LEN_TOL = 60
ELEMENT_NAME = {'E001': 'core + module A (7.1 kb, LOOT)', 'E004': 'IE-23.5 = D (LOOT) + module B', 'E007': 'LOOT unit E016 + 9.6 kb unit', 'E016': 'LOOT unit (8.8 kb)',
                'E011': 'E011 (LOOT)', 'E014': 'E014 (LOOT)', 'E020': 'module A 7.1 kb (LOOT)', 'E021': 'NACHT-IE (LOOT)'}
CURATED_SITE = {'E001': 'PB_Glu', 'E004': 'PB_Glu', 'E020': 'PB_Glu', 'E011': 'PB_Gly', 'E021': 'PB_Asn', 'E007': 'B_Gly', 'E016': 'B_Gly', 'E014': 'B_Tyr'}


def cmd_inventory(a):
    o = a.out + '/inventory'
    os.makedirs(o, exist_ok=True)
    rows = []
    # 1. the six curated genomes (cmsearch --cut_ga, curated_cpr/summary/loot/curated6.tbl)
    for line in open(SUM + '/loot/curated6.tbl'):
        if line[0] == '#' or not line.strip():
            continue
        f = line.split()
        s_, e = sorted((int(f[7]), int(f[8])))
        g = re.search(r'Saccharibacteria-?(B|\d)', f[0])
        gid = 'Sacchari_' + g.group(1)
        el_, st_, nt_ = (('E007', 'B_Gly', 'LOOT unit E016 of E007 (resident in the Sacchari_B reference, 1,932 bp after the tRNA-Gly junction 280,342)') if gid == 'Sacchari_B' else
                         ('E020', 'PB_Glu', 'LOOT in module A of the resident Cu-ICE composite (core + A) at tRNA-Glu(TTC); Sacchari_1 / _2 / _3 lack module A'))
        rows.append(dict(source='curated genome', object=gid, sample='', coord_system='%s (curated genome), 1-based' % gid, start=s_, end=e, strand=f[9], score=float(f[14]),
                         element=el_, site=st_, note=nt_))
    # 2. the InDel alleles Finddel called on the curated genomes (catalogue.tsv, class loot = in_element)
    cat = pd.read_csv(R + '/cpr_elements/2026-11-09/catalogue.tsv', sep='\t', low_memory=False)
    cat = cat[(cat.source == 'curated_xs') & cat.loot.notna()]
    for el, g in cat.groupby('curated_element'):
        rows.append(dict(source='Finddel InDel alleles (curated x 30 samples, xs arm)', object='%s: %d records' % (el, len(g)),
                         sample=','.join(sorted(set(sample_key(x) for x in g['sample']))), coord_system='element coordinates (reps.tsv), 1-based',
                         start=int(pd.read_csv(SEAM + '/reps.tsv', sep='\t').set_index('element').loc[el, 'loot_b']),
                         end=int(pd.read_csv(SEAM + '/reps.tsv', sep='\t').set_index('element').loc[el, 'loot_e']),
                         strand=pd.read_csv(SEAM + '/reps.tsv', sep='\t').set_index('element').loc[el, 'loot_strand'],
                         score=float(str(g.loot.iloc[0]).split(':')[1]), element=el, site=CURATED_SITE.get(el, ''),
                         note='%s in %d samples, genomes %s, types %s' % (ELEMENT_NAME.get(el, el), g['sample'].nunique(), ','.join(sorted(set(g.genome_id))), ','.join(sorted(set(g.type))))))
    # 3. the release rice CPR genomes (loot_lsr_indels_2026-11-16/manifest.txt, habitat rice)
    m = pd.read_csv(R + '/release/loot_lsr_indels_2026-11-16/manifest.txt', sep='\t')
    m = m[m.habitat.str.contains('rice')]
    for _, r in m.iterrows():
        el = next((k for k, v in ELEMENT_LEN.items() if any(abs(int(r.segment_bp) - x) <= LEN_TOL for x in v)), '')
        rows.append(dict(source='release rice genome', object='%s %s %s' % (r.locus, r.genome_id, r.record_uid.split('|')[-1]), sample=sample_key(r['sample']),
                         coord_system='segment window of the GenBank file (%s segment %d-%d on %s), 1-based' % (r.segment, r.start, r.end, r.genome_id),
                         start=int(r.loot_window_start), end=int(r.loot_window_end), strand=r.loot_strand, score=float(r.loot_bits),
                         element=(el + ' (by segment length %d)' % r.segment_bp) if el else 'length %d' % r.segment_bp,
                         site='PB_Asn' if el == 'E021' else {'tRNA-Glu(TTC)': 'PB_Glu', 'tRNA-Gly(GCC)': 'B_Gly' if 'Sacchari_B' in r.genome_id or '3980' in r.genome_id else 'PB_Gly'}.get(r.trna_at_segment_end, r.trna_at_segment_end),
                         note='%s %s %d bp, support %d, AF %.2f' % (r.type, r.segment, r.segment_bp, r.support, r.af)))
    inv = pd.DataFrame(rows)
    # 4. assemblies: windows of step contigs
    wf = a.out + '/contigs/windows.tsv'
    if os.path.exists(wf):
        w = pd.read_csv(wf, sep='\t', keep_default_na=False)
        wfa = fasta(a.out + '/contigs/work/windows.fna')
        arows = []
        for _, r in w[w.n_loot > 0].iterrows():
            key = '%s|%s:%d-%d' % (r.assembly, r.contig, r.win_start, r.win_end)
            for tok, mod in zip(r.loot_in_window_bp.split('; '), r.loot_in_module.split('; ')):
                mm = re.match(r'(\d+)-(\d+)([+-])\(([\d.]+)\)', tok)
                s_, e, st, sc = int(mm.group(1)), int(mm.group(2)), mm.group(3), float(mm.group(4))
                seq = wfa[key][s_ - 1:e]
                seq = seq if st == '+' else rc(seq)
                arows.append(dict(source='assembly contig', object='%s' % r.contig, sample=r['sample'], coord_system='%s, 1-based, window starts at %d' % (r.contig, r.win_start),
                                  start=s_ + r.win_start - 1, end=e + r.win_start - 1, strand=st, score=sc, element={'A71': 'E020', 'D156': 'E004'}.get(mod, mod),
                                  site=r.site or ('B_Glu' if r.host_genome == 'Sacchari_B' else 'PB_Glu (module-site contig, no host junction resolved)'),
                                  note='state %s; host %s; LOOT sequence %s' % (r.state_tRNA_proximal_last, r.host_genome or 'none aligned', seq)))
        inv = pd.concat([inv, pd.DataFrame(arows)], ignore_index=True)
    # sequence classes of the LOOT (the 121 nt of each hit, from the sequences themselves)
    seqs = {}
    mods = fasta(a.out + '/modules/modules.fna')
    lm = pd.read_csv(a.out + '/modules/loot_in_modules.tsv', sep='\t')
    for _, r in lm.iterrows():
        x = mods[r.module][r.loot_start - 1:r.loot_end]
        seqs[r.module] = x if r.loot_strand == '+' else rc(x)
    cls = {}
    for k, v in seqs.items():
        cls.setdefault(v, []).append(k)
    with open(o + '/loot_sequence_classes.tsv', 'w') as f:
        f.write('class\tmodules\tlength\tsequence_5to3\n')
        for i, (v, ks) in enumerate(cls.items(), 1):
            f.write('S%d\t%s\t%d\t%s\n' % (i, ','.join(ks), len(v), v))
    uniq = [(ks[0], v) for v, ks in cls.items()]
    with open(o + '/loot_identity.tsv', 'w') as f:
        f.write('LOOT sequence (pairwise global identity = 1 - edit distance / longer length, edlib NW)\t' + '\t'.join(k for k, _ in uniq) + '\n')
        for k1, v1 in uniq:
            f.write(k1 + '\t' + '\t'.join('%.3f' % (1 - edlib.align(v1, v2, mode='NW')['editDistance'] / max(len(v1), len(v2))) for _, v2 in uniq) + '\n')
    inv.to_csv(o + '/loot_loci_all_sources.tsv', sep='\t', index=False)
    # deduplicate: one row per (element / module, site); sources and counts collapsed
    inv['dedup_key'] = [str(x).split(' ')[0] + '@' + str(y).split(' ')[0] for x, y in zip(inv.element, inv.site)]
    dd = inv.groupby('dedup_key').agg(n_rows=('source', 'size'), sources=('source', lambda x: '; '.join(sorted(set(x)))),
                                       samples=('sample', lambda x: len(set(','.join(x).split(',')) - {''}))).reset_index()
    dd.to_csv(o + '/loot_loci_dedup.tsv', sep='\t', index=False)
    print(inv.groupby('source').size().to_string())
    print(dd.to_string())


# ------------------------------------------------------------------------------------------------ synthesis
CATEGORY = collections.OrderedDict([
    ('PB_Glu', ('i + iv + iii', 'LOOT module A (7.1 kb) vs unrelated LOOT-less module B (7.9 kb) behind one Cu-ICE core (i); D (LOOT) + B array vs core + B (iv); '
                'empty site (iii)')),
    ('PB_Gly', ('ii + iii', 'E011 (LOOT) vs its LOOT-less sibling E013 (LSR 94.4 % aa, flanks 99.8 % nt); empty site (iii)')),
    ('PB_Asn', ('i (related LSR)', 'NACHT-IE (LOOT, LSR 65.8 % aa to the resident LSR) replaces the resident LOOT-less 8.9 kb element (REP)')),
    ('B_Gly', ('iv', 'array [LOOT unit E016][9.6 kb LOOT-less unit]: the LOOT unit is lost, the LOOT-less unit stays (E007_noE016); empty site')),
    ('B_Tyr', ('iii', 'E014 (LOOT) vs empty; a single read')),
    ('B_Glu', ('i + iii', 'module D (LOOT) + 1.2 kb unit vs LOOT-less unit arrays (E028 0.6 + 1.4 kb, 1.2 kb, 0.7 + 1.2 kb, 667 bp) vs empty site')),
])


def cmd_synthesis(a):
    o = a.out + '/synthesis'
    os.makedirs(o, exist_ok=True)
    st = pd.read_csv(a.out + '/states/state_summary.tsv', sep='\t')
    co = pd.read_csv(a.out + '/states/coexistence_per_sample.tsv', sep='\t')
    tests = pd.read_csv(a.out + '/states/tests.tsv', sep='\t').set_index('site_id')
    rows = []
    wf = a.out + '/contigs/windows.tsv'
    w = pd.read_csv(wf, sep='\t', keep_default_na=False) if os.path.exists(wf) else pd.DataFrame()
    for site_id, sd in SITES.items():
        g = st[st.site_id == site_id]
        c = co[co.site_id == site_id]
        loot_states = g[g.loot_module]
        n_inf = int((c.n_states > 0).sum())
        n_both = int(pd.to_numeric(c.both, errors='coerce').sum())
        asm = ''
        if len(w):
            sub = w[(w.site == site_id) | ((w.host_genome == 'Sacchari_B') & (site_id == 'B_Glu') & (w.module_blocks.str.contains('D156')))]
            asm = '; '.join('%s x%d' % (k, v) for k, v in sub.state_tRNA_proximal_last.replace('', 'host only').value_counts().items())
        rows.append(dict(site_id=site_id, host_species=sd['species'], trna=sd['trna'], position=sd['where'],
                         states='; '.join('%s%s (%d reads / %d samples)' % (r.label, ' [LOOT]' if r.loot_module else '', r.reads, r.samples) for r in g.itertuples()),
                         states_with_LOOT=len(loot_states), states_without_LOOT=len(g) - len(loot_states), category=CATEGORY[site_id][0], category_basis=CATEGORY[site_id][1],
                         samples_with_site_reads=n_inf, samples_with_LOOT_state_and_another_state=n_both,
                         loot_reads_total='%d of %d state reads' % (int(loot_states.reads.sum()), int(g.reads.sum())),
                         loot_state_reads_covering_the_LOOT=int(loot_states.reads_covering_loot.sum()),
                         compartment_test='bulk %s vs rhizosphere %s samples with the LOOT state, Fisher P %s' % (tests.loc[site_id, 'loot_present_bulk'], tests.loc[site_id, 'loot_present_rhizosphere'], tests.loc[site_id, 'fisher_P_compartment']),
                         assembly_contig_states=asm))
    pd.DataFrame(rows).to_csv(o + '/site_table.tsv', sep='\t', index=False)
    print(pd.DataFrame(rows)[['site_id', 'category', 'states_with_LOOT', 'states_without_LOOT', 'samples_with_site_reads', 'samples_with_LOOT_state_and_another_state']].to_string())
    # figure-ready gene orders of every module (element coordinates, 1-based closed; orientation of the module library)
    genes = pd.read_csv(a.out + '/modules/genes.tsv', sep='\t', keep_default_na=False)
    loot = pd.read_csv(a.out + '/modules/loot_in_modules.tsv', sep='\t').set_index('module')
    with open(o + '/gene_orders.tsv', 'w') as f:
        f.write('module\tfeature\tstart\tend\tstrand\taa\tfamily\tpfam_GA\tpfam_weak_E1e-3\tnote\n')
        for m in ['CORE', 'A71', 'B79', 'D156', 'E011', 'E013', 'E007', 'E014', 'E021', 'NACHT_res', 'E009']:
            rows_ = [(r.start, r.end, 'ORF', r.strand, r.aa, r.family, r.pfam, r.pfam_weak, 'LSR' if r.is_lsr else '') for r in genes[genes.module == m].itertuples()]
            if m in loot.index:
                L = loot.loc[m]
                rows_.append((int(L.loot_start), int(L.loot_end), 'LOOT', L.loot_strand, '', '', '', '', 'RF03000 %.1f bits' % L.bits))
            for st_, en_, ft, sd_, aa_, fam_, pf_, pw_, nt_ in sorted(rows_):
                f.write('%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n' % (m, ft, st_, en_, sd_, aa_, fam_, pf_, pw_, nt_))
    # assembly states of the tRNA-Glu site per sample (contigs)
    if len(w):
        x = w[(w.module_blocks != '')].copy()
        x['date'] = [sample_meta(s_)['date'] for s_ in x['sample']]
        x['compartment'] = [sample_meta(s_)['compartment'] for s_ in x['sample']]
        x['LOOT'] = x.n_loot > 0
        x[['sample', 'date', 'compartment', 'contig', 'contig_len', 'state_tRNA_proximal_last', 'LOOT', 'contig_end_inside_module', 'has_host_flank', 'host_genome', 'site']].sort_values(['date', 'sample']).to_csv(
            o + '/assembly_states_per_contig.tsv', sep='\t', index=False)
        per = x.groupby('sample').agg(states=('state_tRNA_proximal_last', lambda v: '; '.join(sorted(set(v)))), n_contigs=('contig', 'size'),
                                      loot_contigs=('LOOT', 'sum')).reset_index()
        per['date'] = [sample_meta(s_)['date'] for s_ in per['sample']]
        per['compartment'] = [sample_meta(s_)['compartment'] for s_ in per['sample']]
        per.to_csv(o + '/assembly_states_per_sample.tsv', sep='\t', index=False)
        print(per.to_string())




# ------------------------------------------------------------------------------------------------ alleles (phase 2)
ALLELE_DIR = CENSUS + '/alleles'
LSR_TIPS = R + '/release/fig3_lsr_tree_2026-11-16'


def cigar_blocks(qs0, qe0, strand, ts0, cg, minindel=300):
    """PAF cg string -> blocks (qs, qe, ts, te) 1-based closed, cut at indels >= minindel; ident = matches / (M + indels < minindel)"""
    out = []
    q, t = qs0, ts0
    cur = None
    for n, op in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if op in 'M=X':
            if cur is None:
                cur = [q, t, 0, 0]
            q += n
            t += n
            cur[2] = q
            cur[3] = t
        elif op in 'ID' and n >= minindel:
            if cur is not None:
                out.append(tuple(cur))
                cur = None
            if op == 'I':
                q += n
            else:
                t += n
        else:
            if cur is None:
                cur = [q, t, 0, 0]
            if op == 'I':
                q += n
            elif op == 'D':
                t += n
            cur[2] = q
            cur[3] = t
    if cur is not None:
        out.append(tuple(cur))
    return [(a + 1, b, c + 1, d) for a, c, b, d in [(x[0], x[1], x[2], x[3]) for x in out]]


def load_allele_blocks(w_keys):
    """window -> list of dict(assembly, target, tl, strand, qs, qe, ts, te, ident)"""
    res = collections.defaultdict(list)
    for fn in sorted(glob.glob(ALLELE_DIR + '/paf/*.paf')):
        asm = os.path.basename(fn)[:-4]
        for line in open(fn):
            p = line.rstrip('\n').split('\t')
            if p[0] not in w_keys:
                continue
            cg = next((x[5:] for x in p[12:] if x.startswith('cg:Z:')), None)
            if not cg:
                continue
            strand = p[4]
            qs, qe, ts, te = int(p[2]), int(p[3]), int(p[7]), int(p[8])
            # blocks in query coordinates; for a - strand hit the cigar runs along the target (query reversed)
            if strand == '+':
                bl = cigar_blocks(qs, qe, '+', ts, cg)
            else:
                # walk the cigar along the target with the query running backwards from qe
                bl = []
                q, t = qe, ts
                cur = None
                for n, op in re.findall(r'(\d+)([MIDN=X])', cg):
                    n = int(n)
                    if op in 'M=X':
                        if cur is None:
                            cur = [q, t]
                        q -= n
                        t += n
                        cur += [q, t]
                        cur = cur[:2] + [q, t]
                    elif op in 'ID' and n >= 300:
                        if cur is not None:
                            bl.append(cur)
                            cur = None
                        if op == 'I':
                            q -= n
                        else:
                            t += n
                    else:
                        if cur is None:
                            cur = [q, t]
                        if op == 'I':
                            q -= n
                        elif op == 'D':
                            t += n
                        cur = cur[:2] + [q, t]
                if cur is not None:
                    bl.append(cur)
                bl = [(c[2] + 1, c[0], c[1] + 1, c[3]) for c in bl if len(c) == 4]
            de = next((float(x[5:]) for x in p[12:] if x.startswith('de:f:')), 0.1)
            for (a_, b_, c_, d_) in bl:
                if b_ - a_ + 1 >= 300:
                    res[p[0]].append(dict(assembly=asm, target=p[5], tl=int(p[6]), strand=strand, qs=a_, qe=b_, ts=c_ if strand == '+' else c_, te=d_, ident=1 - de))
    return res


def census_loot():
    d = collections.defaultdict(list)
    for fn in glob.glob(CENSUS + '/tbl/*.tbl'):
        asm = os.path.basename(fn)[:-4]
        for h in read_tbl(fn):
            d[(asm, h['contig'])].append(h)
    return d


def classify_allele(L, loots, core, blocks, tl, strand):
    """blocks of ONE target contig and strand.  Returns (class, detail dict)"""
    ls, le = min(h[0] for h in loots), max(h[1] for h in loots)
    through = [b for b in blocks if b['qs'] <= ls - 100 and b['qe'] >= le + 100]
    left = [b for b in blocks if b['qe'] < core[0] or b['qs'] < core[0] and b['qe'] <= ls]
    right = [b for b in blocks if b['qs'] > core[1] or b['qe'] > core[1] and b['qs'] >= le]
    lflank = [b for b in blocks if b['qe'] <= core[0] + 1000]
    rflank = [b for b in blocks if b['qs'] >= core[1] - 1000]
    lside = [b for b in blocks if b['qe'] <= ls + 100]          # aligned stretch ending left of / at the LOOT
    rside = [b for b in blocks if b['qs'] >= le - 100]
    det = {}
    if through:
        b = max(through, key=lambda x: x['qe'] - x['qs'])
        det.update(through_q='%d-%d' % (b['qs'], b['qe']), through_t='%d-%d' % (b['ts'], b['te']), ident=round(b['ident'], 3))
        fl = [x for x in blocks if (x['qe'] < core[0] or x['qs'] > core[1])]
        if fl:
            return 'a', det
        # no flank aligned: does the target contig end near the aligned stretch?
        tend = min(b['ts'], b['te']) <= 1500 or max(b['ts'], b['te']) >= tl - 1500
        return ('a_contig_ends' if tend else 'd'), det
    if lside and rside:
        # nearest pair on both sides of the LOOT with the same orientation
        best = None
        for x in lside:
            for y in rside:
                if x is y or x['qe'] >= y['qs']:
                    continue
                if strand == '+':
                    tg = y['ts'] - x['te'] - 1
                else:
                    tg = x['ts'] - y['te'] - 1
                gap_q = y['qs'] - x['qe'] - 1
                sc = -abs(gap_q) - abs(tg) / 4
                if -50 <= tg <= 60000 and (best is None or sc > best[0]):
                    best = (sc, x, y, tg, gap_q)
        if best:
            _, x, y, tg, gq = best
            det.update(left_block_q='%d-%d' % (x['qs'], x['qe']), right_block_q='%d-%d' % (y['qs'], y['qe']), absent_window_segment='%d-%d' % (x['qe'] + 1, y['qs'] - 1),
                       window_segment_bp=gq, replacing_target_bp=tg, left_t='%d-%d' % (x['ts'], x['te']), right_t='%d-%d' % (y['ts'], y['te']),
                       target_gap=('%d-%d' % (x['te'] + 1, y['ts'] - 1)) if strand == '+' else ('%d-%d' % (y['te'] + 1, x['ts'] - 1)))
            return 'b', det
    if lside or rside:
        side = lside if lside else rside
        b = max(side, key=lambda x: x['qe'] - x['qs'])
        # where does the alignment stop on the side facing the LOOT
        if lside:
            edge_q = max(x['qe'] for x in lside)
            edge_t = max(x['te'] for x in lside) if strand == '+' else min(x['ts'] for x in lside)
            ends = (edge_t >= tl - 200) if strand == '+' else (edge_t <= 200)
        else:
            edge_q = min(x['qs'] for x in rside)
            edge_t = min(x['ts'] for x in rside) if strand == '+' else max(x['te'] for x in rside)
            ends = (edge_t <= 200) if strand == '+' else (edge_t >= tl - 200)
        det.update(side='left' if lside else 'right', edge_q=edge_q, edge_t=edge_t)
        return ('c_contig_ends' if ends else 'c_continues_different'), det
    return 'none', det


def flank_check(a, wseq, wa, wb, asm, contig, strand, exp_gap, min_flank=1000, min_ident=0.95):
    """Verification of a class b call by alignment of the actual flank sequences (not of the PAF blocks): the window's 1 kb slice
    adjacent to the absent segment [wa, wb] (1-based, window coordinates) on each side must be available (window not truncated), map to the
    target contig with identity >= min_ident over >= 90 % of the slice, uniquely (no second hit >= 80 % of the best), on one common strand,
    in the order left < right, with a target gap within 50 bp of the PAF-derived gap.  Also reports the 1-3 kb slice identity.  Returns dict."""
    ff = asm_fasta(a, asm)
    t = ff.fetch(contig).upper()
    al = mappy.Aligner(seq=t, preset='asm10', best_n=5)
    res = {}
    ok = True
    why = []
    for nm, (s0, e0), (s1, e1) in (('L', (wa - 1 - min_flank, wa - 1), (wa - 1 - 3 * min_flank, wa - 1 - min_flank)),
                                   ('R', (wb, wb + min_flank), (wb + min_flank, wb + 3 * min_flank))):
        if s0 < 0 or e0 > len(wseq):
            res[nm] = None
            ok = False
            why.append('window flank %s < %d bp (contig end)' % (nm, min_flank))
            continue
        q = wseq[s0:e0]
        hs = sorted([h for h in al.map(q) if h.blen >= 0.5 * len(q)], key=lambda h: -h.mlen)
        if not hs or hs[0].mlen < 0.9 * len(q) or hs[0].mlen / hs[0].blen < min_ident:
            res[nm] = None
            ok = False
            why.append('flank %s does not align at >= %.2f' % (nm, min_ident))
            continue
        h = hs[0]
        rep = len(hs) > 1 and hs[1].mlen >= 0.8 * h.mlen
        if rep:
            ok = False
            why.append('flank %s repeated' % nm)
        d = dict(ident=round(h.mlen / h.blen, 3), t=(h.r_st + 1, h.r_en), s=h.strand)
        q2 = wseq[max(0, s1):max(0, e1)] if (e1 > 0 and s1 < len(wseq)) else ''
        q2 = wseq[max(0, s1):min(len(wseq), e1)] if nm == 'R' else q2
        if len(q2) >= 300:
            h2 = max([x for x in al.map(q2) if x.blen >= 0.5 * len(q2)], key=lambda x: x.mlen, default=None)
            d['ident_1_3kb'] = round(h2.mlen / h2.blen, 3) if h2 else 0.0
            d['len_1_3kb'] = len(q2)
        res[nm] = d
    gap = None
    if res.get('L') and res.get('R'):
        l, r = res['L'], res['R']
        if l['s'] != r['s']:
            ok = False
            why.append('strand mismatch')
        else:
            gap = (r['t'][0] - l['t'][1] - 1) if l['s'] == 1 else (l['t'][0] - r['t'][1] - 1)
            if abs(gap - exp_gap) > 50:
                ok = False
                why.append('gap %d vs %d' % (gap, exp_gap))
            if gap < -50:
                ok = False
                why.append('flanks overlap in the target by %d' % -gap)
    return dict(ok=ok, why='; '.join(why), res=res, gap=gap, tlen=len(t))


def cmd_alleles(a):
    o = a.out + '/alleles'
    os.makedirs(o, exist_ok=True)
    w = pd.read_csv(a.out + '/contigs/windows.tsv', sep='\t', keep_default_na=False)
    wfa = fasta(a.out + '/contigs/work/windows.fna')
    keys = ['%s|%s:%d-%d' % (r.assembly, r.contig, r.win_start, r.win_end) for r in w.itertuples()]
    w['key'] = keys
    nov = w[(w.n_loot > 0) & (w.module_blocks == '') & (w.host_genome == '')].copy()
    blocks = load_allele_blocks(set(nov.key))
    lootcen = census_loot()
    rows = []
    for r in nov.itertuples():
        L = len(wfa[r.key])
        loots = []
        for tok in r.loot_in_window_bp.split('; '):
            m = re.match(r'(\d+)-(\d+)([+-])\(([\d.]+)\)', tok)
            loots.append((int(m.group(1)), int(m.group(2)), m.group(3)))
        core = (max(1, min(l[0] for l in loots) - 8000), min(L, max(l[1] for l in loots) + 8000))
        by = collections.defaultdict(list)
        for b in blocks.get(r.key, []):
            if b['assembly'] == r.assembly and b['target'] == r.contig:
                continue
            by[(b['assembly'], b['target'])].append(b)
        for (asm, tgt), bl in by.items():
            for strand in ('+', '-'):
                bs = [b for b in bl if b['strand'] == strand]
                if sum(b['qe'] - b['qs'] for b in bs) < 1000:
                    continue
                if any(b['ident'] < 0.85 for b in bs):
                    bs = [b for b in bs if b['ident'] >= 0.85]
                    if not bs:
                        continue
                cls, det = classify_allele(L, loots, core, bs, bs[0]['tl'], strand)
                if cls == 'b':
                    wa_, wb_ = [int(v) for v in det['absent_window_segment'].split('-')]
                    fc = flank_check(a, wfa[r.key], wa_, wb_, asm, tgt, strand, det['replacing_target_bp'])
                    det['flank_check'] = 'ok' if fc['ok'] else fc['why']
                    for nm_ in 'LR':
                        x_ = fc['res'].get(nm_)
                        det['flank%s_ident_0_1kb' % nm_] = x_['ident'] if x_ else ''
                        det['flank%s_ident_1_3kb' % nm_] = x_.get('ident_1_3kb', '') if x_ else ''
                    if not fc['ok']:
                        cls = 'b_flank_fail'
                # does the target contig carry a census LOOT hit, and where relative to the aligned blocks
                th = lootcen.get((asm, tgt), [])
                if cls == 'b' and th:
                    g0, g1 = [int(v) for v in det['target_gap'].split('-')]
                    det['loot_in_replacing_segment'] = sum(1 for h in th if h['start'] >= g0 - 100 and h['end'] <= g1 + 100)
                rows.append(dict(window=r.key, window_sample=r.sample, window_site_group=r.site_group, loot_window_coords='; '.join('%d-%d%s' % l for l in loots),
                                 target_assembly=asm, target_contig=tgt, target_len=bs[0]['tl'], strand=strand, cls=cls,
                                 aligned_window_bp=sum(b['qe'] - b['qs'] + 1 for b in bs), identity=round(sum(b['ident'] * (b['qe'] - b['qs']) for b in bs) / max(1, sum(b['qe'] - b['qs'] for b in bs)), 4),
                                 target_census_loot_hits='; '.join('%d-%d%s' % (h['start'], h['end'], h['strand']) for h in th),
                                 **{k: v for k, v in det.items()}))
    df = pd.DataFrame(rows)
    df.to_csv(o + '/target_contigs_per_window.tsv', sep='\t', index=False)
    cnt = df.cls.value_counts()
    print(cnt.to_string())
    per = df.groupby('window').cls.agg(lambda x: ','.join(sorted(set(x)))).reset_index()
    print('windows with any partner:', len(per), 'of', len(nov))
    gdf, trna, lhits, dd, stat = cmd_alleles_annotate(a, nov, wfa)
    cmd_alleles_pairs(a, nov, wfa, df, gdf, trna, lhits)
    cmd_alleles_rest(a, nov, wfa, df, gdf, trna, lhits, dd, stat)


# HTH-type DNA-binding regulator domains only (2026-11-16: sigma factors, ParB, Peptidase_M78 (ImmA) and Tn916 domains are NOT counted; Pfam CAP = PF00188 is SCP / CRISP, not a regulator)
HTH_RE = re.compile(r'^(HTH_|LexA_DNA_bind|Phage_AlpA|AbrB|Cro|MerR|TetR|LysR|GntR|MarR|ArsR|AraC|Rrf2|HxlR|Trans_reg|LacI|IclR|Crp|FUR|Fe_dep|Helix_turn|Homeodomain|Cro_C1|Phage_CI|Phage_pRha)')


def blast_cover(tseq, wseq, wd):
    """dc-megablast (E <= 1e-5) of the target segment against the window segment: fraction of each covered, number of hits"""
    write_fa(wd + '/bc_t.fa', {'t': tseq})
    write_fa(wd + '/bc_w.fa', {'w': wseq})
    out = subprocess.run('/shared/software/bin/blastn -task dc-megablast -query %s/bc_t.fa -subject %s/bc_w.fa -evalue 1e-5 -outfmt "6 qstart qend sstart send pident length"' % (wd, wd),
                         shell=True, capture_output=True, text=True).stdout
    ct, cw, n = [0] * len(tseq), [0] * len(wseq), 0
    for line in out.strip().splitlines():
        f = line.split('\t')
        n += 1
        for i in range(min(int(f[0]), int(f[1])) - 1, max(int(f[0]), int(f[1]))):
            ct[i] = 1
        for i in range(min(int(f[2]), int(f[3])) - 1, max(int(f[2]), int(f[3]))):
            cw[i] = 1
    return sum(ct) / max(1, len(tseq)), sum(cw) / max(1, len(wseq)), n


def loot_relaxed(seq, wd):
    """RF03000 hits with E <= 1e-2 in a sequence (GA-free, context for 'the LOOT-less version really lacks LOOT')"""
    write_fa(wd + '/lr.fa', {'s': seq})
    sh('%s/cmsearch -E 1e-2 --noali --tblout %s/lr.tbl %s %s/lr.fa > /dev/null' % (BAKTA, wd, CM, wd))
    return [(int(l.split()[7]), int(l.split()[8]), float(l.split()[14])) for l in open(wd + '/lr.tbl') if l[0] != '#' and len(l.split()) > 15]



def pyro_genes(seq, off, tag):
    """pyrodigal meta on seq; coordinates shifted by off (window coordinates, 1-based); returns list of dict and fasta text"""
    gf = pyrodigal.GeneFinder(meta=True)
    out = []
    for i, g in enumerate(gf.find_genes(seq.encode()), 1):
        prot = g.translate().rstrip('*')
        out.append(dict(orf='%s|%d' % (tag, i), start=g.begin + off, end=g.end + off, strand='+' if g.strand == 1 else '-', aa=len(prot), prot=prot))
    return out


def pfam_of(orfs, wd, name, thr):
    """GA Pfam names per orf id (ordered by position in the protein)"""
    faa = '%s/%s.faa' % (wd, name)
    with open(faa, 'w') as f:
        for g in orfs:
            f.write('>%s\n%s\n' % (g['orf'], g['prot']))
    dom = '%s/%s.domtbl' % (wd, name)
    sh('%s/hmmsearch --cut_ga --cpu %d --noali --domtblout %s %s %s > /dev/null' % (SB, thr, dom, PFAM, faa))
    pf = collections.defaultdict(list)
    for line in open(dom):
        if line[0] == '#':
            continue
        f = line.split()
        pf[f[0]].append((int(f[17]), f[3]))
    res = {}
    for k, v in pf.items():
        names = []
        for _, n in sorted(v):
            if n not in names:
                names.append(n)
        res[k] = ','.join(names)
    return res


def trna_scan(regions, wd, thr):
    """regions: name -> seq.  tRNAscan-SE -B on three chunks in parallel; returns list of (name, begin, end, strand, type, anticodon, score)"""
    names = list(regions)
    chunks = [names[i::thr] for i in range(thr)]
    procs = []
    for i, ch in enumerate(chunks):
        fa = '%s/trna_chunk%d.fa' % (wd, i)
        write_fa(fa, {k: regions[k] for k in ch})
        for ext in ('out', 'log'):
            if os.path.exists('%s/trna_chunk%d.%s' % (wd, i, ext)):
                os.remove('%s/trna_chunk%d.%s' % (wd, i, ext))     # tRNAscan-SE prompts (forever, into the log) when the output exists
        procs.append(subprocess.Popen('/shared/software/bin/tRNAscan-SE -B -q -o %s/trna_chunk%d.out %s < /dev/null > %s/trna_chunk%d.log 2>&1' % (wd, i, fa, wd, i), shell=True, executable='/bin/bash'))
    for pr in procs:
        pr.wait()
    res = []
    for i in range(len(chunks)):
        fn = '%s/trna_chunk%d.out' % (wd, i)
        if not os.path.exists(fn):
            continue
        for line in open(fn):
            f = line.split()
            if len(f) < 9 or not f[1].isdigit():
                continue
            b, e = int(f[2]), int(f[3])
            res.append((f[0], min(b, e), max(b, e), '+' if b < e else '-', f[4], f[5], float(f[8])))
    return res


def annotate_novel(a, nov, wfa, thr, tag=''):
    """genes (pyrodigal meta), Pfam, tRNAs around every LOOT hit of the novel windows; summary per window; downstream ORF of every LOOT"""
    o = a.out + '/alleles'
    wd = o + '/work'
    os.makedirs(wd, exist_ok=True)
    regs, offs, genes = {}, {}, []
    lhits = {}
    for r in nov.itertuples():
        seq = wfa[r.key]
        L = len(seq)
        loots = []
        for tok in r.loot_in_window_bp.split('; '):
            m = re.match(r'(\d+)-(\d+)([+-])\(([\d.]+)\)', tok)
            loots.append((int(m.group(1)), int(m.group(2)), m.group(3), float(m.group(4))))
        lhits[r.key] = loots
        s0, e0 = max(1, min(l[0] for l in loots) - 12000), min(L, max(l[1] for l in loots) + 12000)
        regs[r.key] = seq[s0 - 1:e0]
        offs[r.key] = s0 - 1
    if os.path.exists(o + '/window_genes%s.tsv' % tag) and not getattr(a, 'reannotate', False):
        gdf = pd.read_csv(o + '/window_genes%s.tsv' % tag, sep='\t', keep_default_na=False)
        trna = pd.read_csv(o + '/window_trna%s.tsv' % tag, sep='\t', keep_default_na=False)
        return gdf, trna, lhits
    allg = []
    for k, seq in regs.items():
        for g in pyro_genes(seq, offs[k], k):
            g['window'] = k
            allg.append(g)
    pf = pfam_of(allg, wd, 'window_orfs' + tag, thr)
    for g in allg:
        g['pfam'] = pf.get(g['orf'], '')
        g['is_lsr'] = bool(re.search('Resolvase|Recombinase|Zn_ribbon_recom', g['pfam'])) and g['aa'] >= 250
    gdf = pd.DataFrame(allg)
    gdf.drop(columns=['prot']).to_csv(o + '/window_genes%s.tsv' % tag, sep='\t', index=False)
    with open(o + '/window_orfs%s.faa' % tag, 'w') as f:
        for g in allg:
            f.write('>%s\n%s\n' % (g['orf'], g['prot']))
    tr = trna_scan(regs, wd, thr)
    trna = pd.DataFrame([dict(window=n, start=b + offs[n], end=e + offs[n], strand=st, type=t, anticodon=ac, score=sc) for n, b, e, st, t, ac, sc in tr],
                        columns=['window', 'start', 'end', 'strand', 'type', 'anticodon', 'score'])
    trna.to_csv(o + '/window_trna%s.tsv' % tag, sep='\t', index=False)
    gdf = pd.read_csv(o + '/window_genes%s.tsv' % tag, sep='\t', keep_default_na=False)
    return gdf, trna, lhits


def downstream_orf(gdf_w, loot, window=300):
    """nearest ORF whose start lies downstream of the LOOT 3' end (within `window` bp; an ORF overlapping the LOOT end by <= 60 bp counts), either strand"""
    ls, le, st = loot[0], loot[1], loot[2]
    best = None
    for g in gdf_w.itertuples():
        # position of the ORF start in the LOOT direction
        if st == '+':
            start = g.start if g.strand == '+' else g.end
            gap = start - le
        else:
            start = g.end if g.strand == '-' else g.start
            gap = ls - start
        if g.strand == st:
            pass
        if -60 <= gap <= window and (best is None or abs(gap) < abs(best[0])):
            best = (gap, g)
    return best


def cmd_alleles_annotate(a, nov, wfa):
    thr = a.threads
    o = a.out + '/alleles'
    gdf, trna, lhits = annotate_novel(a, nov, wfa, thr)
    # downstream ORF of every novel LOOT hit + the six known modules
    rows = []
    for r in nov.itertuples():
        gw = gdf[gdf.window == r.key]
        for lt in lhits[r.key]:
            bd = downstream_orf(gw, lt)
            if bd is None:
                rows.append(dict(source='novel', window=r.key, sample=r.sample, loot='%d-%d%s' % lt[:3], loot_bits=lt[3], down_orf='', gap='', same_strand='', aa='', pfam=''))
                continue
            gap, g = bd
            rows.append(dict(source='novel', window=r.key, sample=r.sample, loot='%d-%d%s' % lt[:3], loot_bits=lt[3], down_orf=g.orf, gap=gap,
                             same_strand=int(g.strand == lt[2]), aa=g.aa, pfam=g.pfam))
    km = pd.read_csv(a.out + '/modules/loot_neighbours.tsv', sep='\t')
    dd = pd.DataFrame(rows)
    # null: random positions and strands in the same regions: ORF starting within [-60, 300] downstream on the same strand within <= 150 bp
    rng = __import__('random').Random(20261116)
    hit_obs = sum(1 for r in rows if r['down_orf'] != '' and r['same_strand'] == 1 and r['gap'] <= 150)
    n_obs = len(rows)
    null_hits = 0
    n_null = 0
    keys = list(nov.key)
    for _ in range(5000):
        k = rng.choice(keys)
        gw = gdf[gdf.window == k]
        if gw.empty:
            continue
        pos = rng.randint(int(gw.start.min()) + 500, int(gw.end.max()) - 500)
        st = rng.choice('+-')
        bd = downstream_orf(gw, (pos, pos + 120, st))
        n_null += 1
        if bd is not None and bd[1].strand == st and bd[0] <= 150:
            null_hits += 1
    dd.to_csv(o + '/loot_downstream_orfs_novel.tsv', sep='\t', index=False)
    print('downstream ORF on the LOOT strand within 150 bp: novel %d / %d; random positions %d / %d (%.3f)' % (hit_obs, n_obs, null_hits, n_null, null_hits / max(1, n_null)))
    return gdf, trna, lhits, dd, (hit_obs, n_obs, null_hits, n_null)


_FA = {}


def asm_fasta(a, asm_id):
    import pysam
    if asm_id not in _FA:
        fa = assembly_paths()[asm_id]
        idx = fa + '.fai'
        if not os.path.exists(idx):
            idx = '%s/contigs/work/fai/%s.fai' % (a.out, asm_id)
            if not os.path.exists(idx):
                os.makedirs(os.path.dirname(idx), exist_ok=True)
                sh('%s faidx --fai-idx %s %s' % (SAMTOOLS, idx, fa))
        _FA[asm_id] = pysam.FastaFile(fa, filepath_index=idx)
    return _FA[asm_id]


def cover(qseq, tseq, preset='asm10'):
    """fraction of tseq covered by alignments of qseq (>= 300 bp), identity-weighted, and of qseq"""
    if len(qseq) < 200 or len(tseq) < 200:
        return 0.0, 0.0, 0.0
    al = mappy.Aligner(seq=tseq, preset=preset)
    cq, ct, idn, tot = [0] * len(qseq), [0] * len(tseq), 0.0, 0
    for h in al.map(qseq):
        if h.blen < 300:
            continue
        for i in range(h.q_st, h.q_en):
            cq[i] = 1
        for i in range(h.r_st, h.r_en):
            ct[i] = 1
        idn += h.mlen
        tot += h.blen
    return sum(cq) / len(qseq), sum(ct) / len(tseq), (idn / tot if tot else 0.0)


def cmd_alleles_pairs(a, nov, wfa, df, gdf, trna, lhits):
    o = a.out + '/alleles'
    wd = o + '/work'
    thr = a.threads
    b = df[df.cls == 'b'].copy()
    b['tg0'] = b.replacing_target_bp <= 50
    chosen = []
    for k, g in b.groupby('window'):
        for flag, gg in g.groupby('tg0'):
            gg = gg.sort_values('target_len', ascending=False).drop_duplicates('replacing_target_bp')
            chosen.append(gg.head(1 if flag else 3))
    ch = pd.concat(chosen).reset_index(drop=True)
    print('class b pairs chosen:', len(ch), ' windows:', ch.window.nunique())
    rows, grows, orfs = [], [], []
    seg_regions = {}
    seg_bounds = {}
    for i, r in ch.iterrows():
        wseq = wfa[r.window]
        wa, wb = [int(x) for x in r.absent_window_segment.split('-')]
        wsegx = wseq[max(0, wa - 1 - 1500):min(len(wseq), wb + 1500)]
        wsegc = wseq[wa - 1:wb]
        ws_off = max(0, wa - 1 - 1500)
        tseg, tsegc = '', ''
        pid = 'P%03d' % i
        if r.replacing_target_bp > 50:
            g0, g1 = [int(x) for x in r.target_gap.split('-')]
            ff = asm_fasta(a, r.target_assembly)
            tsegx = ff.fetch(r.target_contig, max(0, g0 - 1 - 1500), min(r.target_len, g1 + 1500)).upper()
            tsegc = ff.fetch(r.target_contig, g0 - 1, g1).upper()
            if r.strand == '-':
                tsegx, tsegc = rc(tsegx), rc(tsegc)
                offL = min(r.target_len, g1 + 1500) - g1
            else:
                offL = (g0 - 1) - max(0, g0 - 1 - 1500)
            seg_bounds[pid + 'T'] = (offL + 1, offL + len(tsegc))
        else:
            tsegx = ''
        seg_bounds[pid + 'W'] = (wa, wb)
        ct, cw, nbl = blast_cover(tsegc, wsegc, wd) if tsegc else (0.0, 0.0, 0)
        idn = 0.0
        lrel = loot_relaxed(tsegc, wd) if tsegc else []
        # genes on both versions
        gw = [g for g in pyro_genes(wsegx, ws_off, pid + 'W')]
        gt = [g for g in pyro_genes(tsegx, 0, pid + 'T')] if tsegx else []
        orfs += gw + gt
        lw = [h for h in lhits[r.window] if h[0] >= wa - 100 and h[1] <= wb + 100]
        lt = r.get('loot_in_replacing_segment', 0)
        lt = 0 if pd.isna(lt) else int(lt)
        rows.append(dict(pair=pid, window=r.window, sample=r.window_sample, site_group=r.window_site_group, target_assembly=r.target_assembly, target_contig=r.target_contig,
                         strand=r.strand, window_segment=r.absent_window_segment, window_segment_bp=wb - wa + 1, left_block_q=r.left_block_q, right_block_q=r.right_block_q,
                         target_gap=r.target_gap if r.replacing_target_bp > 50 else '', replacing_bp=int(r.replacing_target_bp), window_loot_in_segment=len(lw), target_loot_in_segment=lt,
                         homology_cover_of_window_segment=round(cw, 3), homology_cover_of_target_segment=round(ct, 3), homology_identity=round(idn, 3),
                         blast_hits=nbl, target_loot_relaxed_E1e2='; '.join('%d-%d(%.1f)' % x for x in lrel),
                         window_segment_seq_len_with_flank=len(wsegx), target_segment_seq_len_with_flank=len(tsegx)))
        seg_regions[pid + 'W'] = wsegx
        if tsegx:
            seg_regions[pid + 'T'] = tsegx
    if not orfs:
        return
    pf = pfam_of(orfs, wd, 'pair_orfs', thr)
    og = pd.DataFrame([{k: v for k, v in g.items() if k != 'prot'} for g in orfs])
    og['pfam'] = [pf.get(x, '') for x in og.orf]
    og['is_lsr'] = [bool(re.search('Resolvase|Recombinase|Zn_ribbon_recom', x)) and aa >= 250 for x, aa in zip(og.pfam, og.aa)]
    og['hth'] = [bool(any(HTH_RE.match(n) for n in x.split(','))) for x in og.pfam]
    og['version'] = ['window (LOOT)' if x.split('|')[0].endswith('W') else 'target' for x in og.orf]
    og['pair'] = [x.split('|')[0][:-1] for x in og.orf]
    og['in_segment'] = [bool(seg_bounds.get(x.split('|')[0]) and seg_bounds[x.split('|')[0]][0] <= (st + en) / 2 <= seg_bounds[x.split('|')[0]][1]) for x, st, en in zip(og.orf, og.start, og.end)]
    og.to_csv(o + '/pairs_b_genes.tsv', sep='\t', index=False)
    pr = pd.DataFrame(rows)
    # tRNA at the boundaries: tRNAscan-SE on the segment sequences with flank
    tr = trna_scan(seg_regions, wd, thr)
    trd = collections.defaultdict(list)
    for n, bgn, en, st, t, ac, sc in tr:
        trd[n].append((bgn, en, st, '%s(%s)' % (t, ac)))
    cat, tdesc = [], []
    for r in pr.itertuples():
        gw, gt = og[(og.pair == r.pair) & (og.version.str.startswith('window'))], og[(og.pair == r.pair) & (og.version == 'target')]
        r_tr = trd.get(r.pair + 'W', [])
        t_tr = trd.get(r.pair + 'T', [])
        tdesc.append('window: %s; target: %s' % (','.join('%d-%d%s %s' % x for x in r_tr) or 'none', ','.join('%d-%d%s %s' % x for x in t_tr) or 'none'))
        if r.replacing_bp <= 50:
            cat.append('iii')
        elif r.target_loot_in_segment or r.target_loot_relaxed_E1e2:
            cat.append('v (LOOT-LOOT, ' + ('same family' if r.homology_cover_of_window_segment > 0.5 else 'partly homologous, %.0f %% / %.0f %%' % (100 * r.homology_cover_of_window_segment, 100 * r.homology_cover_of_target_segment)) + ')')
        elif r.homology_cover_of_target_segment >= 0.5 or r.homology_cover_of_window_segment >= 0.4:
            cat.append('ii (remnant: target segment is a fragment of the window element)' if r.homology_cover_of_window_segment < 0.4 else 'ii')
        else:
            cat.append('i')
    pr['category'] = cat
    pr['tRNA_in_segment_sequences_1based_within_segment'] = tdesc
    for k, name in (('lsr_window', 'W'), ('lsr_target', 'T')):
        pr[k] = [int(og[(og.pair == p_) & (og.orf.str.contains('%s\\|' % name)) & og.is_lsr].shape[0]) for p_ in pr.pair]
    for k, name in (('hth_window', 'W'), ('hth_target', 'T')):
        pr[k] = [int(og[(og.pair == p_) & (og.orf.str.contains('%s\\|' % name)) & og.hth].shape[0]) for p_ in pr.pair]
    for k, name in (('hth_window_in_segment', 'W'), ('hth_target_in_segment', 'T')):
        pr[k] = [int(og[(og.pair == p_) & (og.orf.str.contains('%s\\|' % name)) & og.hth & og.in_segment].shape[0]) for p_ in pr.pair]
    for k, name in (('lsr_window_in_segment', 'W'), ('lsr_target_in_segment', 'T')):
        pr[k] = [int(og[(og.pair == p_) & (og.orf.str.contains('%s\\|' % name)) & og.is_lsr & og.in_segment].shape[0]) for p_ in pr.pair]
    pr['pfam_window'] = [';'.join(sorted(set(x for x in ','.join(og[(og.pair == p_) & og.orf.str.contains('W\\|')].pfam).split(',') if x))) for p_ in pr.pair]
    pr['pfam_target'] = [';'.join(sorted(set(x for x in ','.join(og[(og.pair == p_) & og.orf.str.contains('T\\|')].pfam).split(',') if x))) for p_ in pr.pair]
    pr.to_csv(o + '/pairs_b.tsv', sep='\t', index=False)
    print(pr.category.value_counts().to_string())
    print(pr[['pair', 'site_group', 'window_segment_bp', 'replacing_bp', 'window_loot_in_segment', 'target_loot_in_segment', 'homology_cover_of_window_segment', 'category', 'lsr_window', 'lsr_target', 'hth_window', 'hth_target']].to_string())


def cmd_alleles_rest(a, nov, wfa, df, gdf, trna, lhits, dd, stat):
    o = a.out + '/alleles'
    wd = o + '/work'
    thr = a.threads
    prot = fasta(o + '/window_orfs.faa')
    tips = pd.read_csv(LSR_TIPS + '/lsr_tree_tips.csv').set_index('tip')
    # ---- 3. host evidence per novel window
    sh('%s/diamond makedb --in %s/tips.faa -d %s/tips --quiet' % (SB, LSR_TIPS, wd))
    lsr_rows = gdf[gdf.is_lsr.astype(str) == 'True']
    write_fa(wd + '/lsr_q.faa', {r.orf: prot[r.orf] for r in lsr_rows.itertuples()})
    sh('%s/diamond blastp -q %s/lsr_q.faa -d %s/tips --very-sensitive -e 1e-5 --max-target-seqs 3 --threads %d -o %s/lsr_vs_tips.tsv --outfmt 6 qseqid sseqid pident length qlen slen evalue --quiet' % (SB, wd, wd, thr, wd))
    best = {}
    if os.path.getsize(wd + '/lsr_vs_tips.tsv'):
        t = pd.read_csv(wd + '/lsr_vs_tips.tsv', sep='\t', header=None, names='q s pid alen qlen slen e'.split())
        for q, g in t.groupby('q'):
            x = g.sort_values('pid', ascending=False).iloc[0]
            hg = tips.loc[x.s] if x.s in tips.index else None
            best[q] = (x.pid, x.alen, x.s, hg.host_group if hg is not None else '', hg.phylum if hg is not None else '', hg.tRNA if hg is not None else '')
    rows = []
    for r in nov.itertuples():
        seq = wfa[r.key]
        gc = (seq.count('G') + seq.count('C')) / max(1, len(seq) - seq.count('N'))
        gw = gdf[gdf.window == r.key]
        loots = lhits[r.key]
        lm = (min(l[0] for l in loots) + max(l[1] for l in loots)) / 2
        reg0, reg1 = int(gw.start.min()), int(gw.end.max())
        dens = min(1.0, (gw.end - gw.start + 1).sum() / max(1, reg1 - reg0 + 1))
        ls = gw[gw.is_lsr.astype(str) == 'True'].copy()
        ls['d'] = [abs((x.start + x.end) / 2 - lm) for x in ls.itertuples()]
        ls = ls.sort_values('d')
        tr = trna[trna.window == r.key].copy()
        tr['d'] = [abs((x.start + x.end) / 2 - lm) for x in tr.itertuples()]
        tr = tr.sort_values('d')
        lsr = ls.iloc[0] if len(ls) else None
        gcw = [(x.start, x.end) for x in gw.itertuples()]
        bh = best.get(lsr.orf) if lsr is not None else None
        rows.append(dict(window=r.key, sample=r.sample, contig_len=r.contig_len, loot=r.loot_in_window_bp, n_loot=r.n_loot, site_group=r.site_group, element_group=r.element_group,
                         GC=round(gc, 3), coding_density_region=round(dens, 3), n_orfs_region=len(gw),
                         LSR_orf=lsr.orf if lsr is not None else '', LSR_aa=int(lsr.aa) if lsr is not None else '', LSR_dist_to_LOOT=int(lsr.d) if lsr is not None else '',
                         LSR_strand=lsr.strand if lsr is not None else '', LSR_pfam=lsr.pfam if lsr is not None else '',
                         LSR_best_tip=bh[2] if bh else '', LSR_best_identity=round(bh[0], 1) if bh else '', LSR_best_aligned_aa=int(bh[1]) if bh else '', LSR_best_tip_host=bh[3] if bh else '',
                         LSR_best_tip_phylum=bh[4] if bh else '', LSR_best_tip_tRNA=bh[5] if bh else '',
                         nearest_tRNA=('%s(%s) %d-%d%s' % (tr.iloc[0].type, tr.iloc[0].anticodon, tr.iloc[0].start, tr.iloc[0].end, tr.iloc[0].strand)) if len(tr) else '',
                         nearest_tRNA_dist=int(tr.iloc[0].d) if len(tr) else ''))
    ws = pd.DataFrame(rows)
    ws.to_csv(o + '/window_summary.tsv', sep='\t', index=False)
    print('GC median %.3f (IQR %.3f-%.3f); coding density median %.3f; LSR in region for %d / %d windows; LSR with a tip hit >= 40 %% id: %d' % (
        ws.GC.median(), ws.GC.quantile(.25), ws.GC.quantile(.75), ws.coding_density_region.median(), (ws.LSR_orf != '').sum(), len(ws),
        (pd.to_numeric(ws.LSR_best_identity, errors='coerce') >= 40).sum()))
    # ---- 2b. downstream ORF families, novel (one LOOT per element group) + the six known
    nm = nov[['key', 'element_group']].drop_duplicates('element_group')
    dsel = dd[dd.window.isin(set(nm.key)) & (dd.down_orf != '')]
    fam = {}
    for r in dsel.itertuples():
        fam[r.down_orf] = ('novel ' + r.window.split('|')[1].split(':')[0].split('_PACBIO_')[1], prot[r.down_orf])
    modp = fasta(a.out + '/modules/orfs.faa')
    kn = pd.read_csv(a.out + '/modules/loot_neighbours.tsv', sep='\t')
    for r in kn.itertuples():
        orf = '%s|%s' % (r.module, r.down1.split(' ')[0])
        fam[orf] = ('known ' + r.module, modp[orf])
    write_fa(wd + '/down.faa', {k: v[1] for k, v in fam.items()})
    sh('%s/diamond makedb --in %s/down.faa -d %s/down --quiet && %s/diamond blastp -q %s/down.faa -d %s/down --very-sensitive -e 1e-4 --threads %d -o %s/down.tsv --outfmt 6 qseqid sseqid pident length qlen slen --quiet' % (SB, wd, wd, SB, wd, wd, thr, wd))
    par = {k: k for k in fam}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    if os.path.getsize(wd + '/down.tsv'):
        t = pd.read_csv(wd + '/down.tsv', sep='\t', header=None, names='q s pid alen qlen slen'.split())
        t = t[(t.pid >= 35) & (t.alen / t[['qlen', 'slen']].max(axis=1) >= 0.5)]
        for q, s_ in zip(t.q, t.s):
            par[find(q)] = find(s_)
    clusters = collections.defaultdict(list)
    for k in fam:
        clusters[find(k)].append(k)
    with open(o + '/loot_downstream_families.tsv', 'w') as f:
        f.write('family\tn_members\tmembers\taa_lengths\n')
        for i, (k, v) in enumerate(sorted(clusters.items(), key=lambda kv: -len(kv[1])), 1):
            f.write('DF%02d\t%d\t%s\t%s\n' % (i, len(v), ';'.join(fam[x][0] for x in v), ','.join(str(len(fam[x][1])) for x in v)))
    sizes = sorted((len(v) for v in clusters.values()), reverse=True)
    print('LOOT-downstream ORFs (one per element group + 6 known): %d, families %d, sizes %s' % (len(fam), len(clusters), sizes[:10]))
    # ---- statement 1 over unique LOOT elements
    uniq = dd[dd.window.isin(set(nm.key))]
    s1_obs = int(((uniq.down_orf != '') & (uniq.same_strand == 1) & (pd.to_numeric(uniq.gap, errors='coerce') <= 150)).sum())
    print('statement 1, unique novel LOOT elements: %d / %d (random-position null %d / %d = %.3f); known 6 / 6' % (s1_obs, len(uniq), stat[2], stat[3], stat[2] / max(1, stat[3])))
    gp = pd.to_numeric(uniq.gap, errors='coerce').dropna()
    print('  gap quantiles bp: min %d median %d max %d; ORF aa median %d' % (gp.min(), gp.median(), gp.max(), pd.to_numeric(uniq.aa, errors='coerce').median()))
    return ws


# ------------------------------------------------------------------------------------------------ sites: S1-S4, dynamics, layouts, host (phase 2b)
LSR_MIN_AA = 400


def parse_sample(s):
    m = re.match(r'RES_(RHZ_)?(\d\d)_(\d\d)_(\d\d)_([A-Z]\d)', s)
    if not m:
        return '', '', ''
    return '20%s-%s-%s' % m.group(2, 3, 4), ('rhizosphere' if m.group(1) else ('bulk' if s.endswith('_B') else '?')), m.group(5)


def all_loot_windows(a):
    w = pd.read_csv(a.out + '/contigs/windows.tsv', sep='\t', keep_default_na=False)
    w['key'] = ['%s|%s:%d-%d' % (r.assembly, r.contig, r.win_start, r.win_end) for r in w.itertuples()]
    w['novel'] = (w.n_loot > 0) & (w.module_blocks == '') & (w.host_genome == '')
    return w[w.n_loot > 0].copy()


def parse_loots(txt):
    out = []
    for tok in txt.split('; '):
        m = re.match(r'(\d+)-(\d+)([+-])\(([\d.]+)\)', tok)
        out.append((int(m.group(1)), int(m.group(2)), m.group(3), float(m.group(4))))
    return out


def cmd_sites(a):
    o = a.out + '/sites'
    os.makedirs(o + '/work', exist_ok=True)
    thr = a.threads
    lw = all_loot_windows(a)
    wfa = fasta(a.out + '/contigs/work/windows.fna')
    nov = lw[lw.novel]
    oth = lw[~lw.novel]
    g1, t1, _ = annotate_novel(a, nov, wfa, thr)
    g2, t2, _ = annotate_novel(a, oth, wfa, thr, tag='_other') if False else (None, None, None)
    # annotate_novel writes into alleles/; the non-novel LOOT windows go to alleles/*_other.tsv
    g2, t2, _ = annotate_novel(a, oth, wfa, thr, tag='_other')
    gdf = pd.concat([g1, g2], ignore_index=True)
    trna = pd.concat([t1, t2], ignore_index=True)
    gdf['is_lsr'] = gdf.is_lsr.astype(str) == 'True'
    gdf['lsr400'] = gdf.is_lsr & (gdf.aa >= LSR_MIN_AA)
    prot = fasta(a.out + '/alleles/window_orfs.faa')
    prot.update(fasta(a.out + '/alleles/window_orfs_other.faa'))
    # ---- loci: every LOOT hit, +-1 kb in LOOT orientation, clustered at >= 95 % nt over >= 80 % of the shorter
    loci = []
    for r in lw.itertuples():
        seq = wfa[r.key]
        for h in parse_loots(r.loot_in_window_bp):
            s0, e0 = max(0, h[0] - 1 - 1000), min(len(seq), h[1] + 1000)
            x = seq[s0:e0]
            if h[2] == '-':
                x = rc(x)
            loci.append(dict(key=r.key, sample=r.sample, contig=r.contig, start=h[0], end=h[1], strand=h[2], bits=h[3], novel=bool(r.novel), site_group=r.site_group,
                             element_group=r.element_group, module_blocks=r.module_blocks, seq=x, win_len=len(seq)))
    for i, l in enumerate(loci):
        l['id'] = 'L%03d' % (i + 1)
    al = mappy.Aligner(seq=None, preset='asm10') if False else None
    par = {l['id']: l['id'] for l in loci}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    write_fa(o + '/work/loci.fna', {l['id']: l['seq'] for l in loci})
    ref = mappy.Aligner(o + '/work/loci.fna', preset='asm10', best_n=200)
    for l in loci:
        for h in ref.map(l['seq']):
            if h.ctg == l['id']:
                continue
            m_ = min(len(l['seq']), h.ctg_len)
            if h.blen >= 0.8 * m_ and h.mlen / h.blen >= 0.95:
                par[find(l['id'])] = find(h.ctg)
    for l in loci:
        l['cluster'] = find(l['id'])
    cl = collections.defaultdict(list)
    for l in loci:
        cl[l['cluster']].append(l)
    rep = {c: max(v, key=lambda x: (len(x['seq']), x['bits'])) for c, v in cl.items()}
    # ---- per locus: downstream ORF, nearest LSR
    rows = []
    for l in loci:
        gw = gdf[gdf.window == l['key']]
        tr = trna[trna.window == l['key']]
        lt = (l['start'], l['end'], l['strand'])
        bd = downstream_orf(gw, lt)
        d = dict(locus=l['id'], cluster=l['cluster'], is_cluster_rep=int(rep[l['cluster']]['id'] == l['id']), cluster_size=len(cl[l['cluster']]), sample=l['sample'], contig=l['contig'],
                 loot_start=l['start'], loot_end=l['end'], strand=l['strand'], bits=l['bits'], novel=int(l['novel']), site_group=l['site_group'], element_group=l['element_group'],
                 down_orf=bd[1].orf if bd else '', down_gap=bd[0] if bd else '', down_same_strand=int(bd[1].strand == l['strand']) if bd else '', down_aa=bd[1].aa if bd else '',
                 down_pfam=bd[1].pfam if bd else '')
        ls = gw[gw.lsr400]
        best = None
        for g in ls.itertuples():
            # distance between the LOOT and the nearest end of the LSR ORF; side in the LOOT frame (downstream = 3' of LOOT on its strand)
            if g.end < l['start']:
                dist, side = l['start'] - g.end, 'upstream' if l['strand'] == '+' else 'downstream'
            elif g.start > l['end']:
                dist, side = g.start - l['end'], 'downstream' if l['strand'] == '+' else 'upstream'
            else:
                dist, side = 0, 'overlap'
            if best is None or dist < best[0]:
                best = (dist, side, g)
        if best:
            d.update(lsr_dist=best[0], lsr_side=best[1], lsr_strand_rel_loot='same' if best[2].strand == l['strand'] else 'opposite', lsr_aa=best[2].aa,
                     lsr_start_codon_dist_from_loot_start=(abs(((best[2].start if best[2].strand == '+' else best[2].end)) - (l['start'] if l['strand'] == '+' else l['end']))))
        else:
            d.update(lsr_dist='', lsr_side='', lsr_strand_rel_loot='', lsr_aa='', lsr_start_codon_dist_from_loot_start='')
        trn = tr.copy()
        if len(trn):
            trn['dd'] = [min(abs(x.start - l['end']), abs(x.end - l['start'])) for x in trn.itertuples()]
            x = trn.sort_values('dd').iloc[0]
            d.update(nearest_tRNA='%s(%s)' % (x.type, x.anticodon), nearest_tRNA_dist=int(x.dd))
        else:
            d.update(nearest_tRNA='', nearest_tRNA_dist='')
        rows.append(d)
    lt_ = pd.DataFrame(rows)
    lt_.to_csv(o + '/loot_loci.tsv', sep='\t', index=False)
    reps = lt_[lt_.is_cluster_rep == 1]
    print('LOOT hits %d in %d windows; distinct loci at 95 %% nt (+-1 kb) %d (novel-only reps %d)' % (len(lt_), lw.shape[0], len(reps), int(reps.novel.sum())))
    # ---- S1 with a positional null of random intergenic positions
    def s1_rate(df, gap_max):
        ok = df[(df.down_orf != '') & (df.down_same_strand == 1)]
        return int((pd.to_numeric(ok.down_gap) <= gap_max).sum())
    for nm, df in (('all distinct loci', reps), ('novel distinct loci', reps[reps.novel == 1])):
        print('S1 %s: n=%d, ORF on the LOOT strand starting <= 100 nt after the LOOT end (overlap <= 60 allowed): %d' % (nm, len(df), s1_rate(df, 100)))
    gp = pd.to_numeric(reps[(reps.down_orf != '') & (reps.down_same_strand == 1)].down_gap)
    print('   gap quantiles (same-strand nearest ORF, bp): min %d q25 %d median %d q75 %d max %d; n with any nearest ORF %d, same strand %d' % (
        gp.min(), gp.quantile(.25), gp.median(), gp.quantile(.75), gp.max(), (reps.down_orf != '').sum(), len(gp)))
    rng = __import__('random').Random(20261116)
    keys = list(lt_.contig.index)
    nullhit, nulln = 0, 0
    wkeys = [k for k in set(l['key'] for l in loci)]
    orf_by_w = {k: gdf[gdf.window == k] for k in wkeys}
    while nulln < 10000:
        k = rng.choice(wkeys)
        gw = orf_by_w[k]
        if gw.empty:
            continue
        pos = rng.randint(int(gw.start.min()) + 500, int(gw.end.max()) - 500)
        # intergenic: the 120 nt must overlap ORFs by < 30 nt
        ov = sum(max(0, min(pos + 120, x.end) - max(pos, x.start)) for x in gw.itertuples())
        if ov >= 30:
            continue
        st = rng.choice('+-')
        nulln += 1
        bd = downstream_orf(gw, (pos, pos + 120, st))
        if bd is not None and bd[1].strand == st and bd[0] <= 100:
            nullhit += 1
    print('   null (random intergenic 120-nt positions of the same windows, random strand, same rule): %d / %d = %.3f' % (nullhit, nulln, nullhit / nulln))
    S1 = dict(n=len(reps), obs=s1_rate(reps, 100), null=nullhit / nulln, null_n=nulln)
    # ---- S4 LSR adjacency
    wl = reps[reps.lsr_dist != '']
    dd_ = pd.to_numeric(wl.lsr_dist)
    print('S4 nearest LSR (>= %d aa) within the +-12 kb gene region: %d of %d distinct loci; distance from LOOT edge to LSR ORF edge: median %d, q25 %d, q75 %d; <= 1 kb %d, <= 3.5 kb %d, <= 10 kb %d' % (
        LSR_MIN_AA, len(wl), len(reps), dd_.median(), dd_.quantile(.25), dd_.quantile(.75), (dd_ <= 1000).sum(), (dd_ <= 3500).sum(), (dd_ <= 10000).sum()))
    print('   side in the LOOT frame:', wl.lsr_side.value_counts().to_dict(), ' strand of the LSR relative to LOOT:', wl.lsr_strand_rel_loot.value_counts().to_dict())
    nn = wl[wl.novel == 1]
    print('   novel only: n=%d, median %d, side %s, strand %s' % (len(nn), pd.to_numeric(nn.lsr_dist).median(), nn.lsr_side.value_counts().to_dict(), nn.lsr_strand_rel_loot.value_counts().to_dict()))
    # a null for the LSR distance: random intergenic positions, same windows
    nd = []
    for _ in range(2000):
        k = rng.choice(wkeys)
        gw = orf_by_w[k]
        ls = gw[gw.lsr400]
        if ls.empty:
            continue
        pos = rng.randint(int(gw.start.min()) + 500, int(gw.end.max()) - 500)
        nd.append(min(0 if x.start <= pos <= x.end else min(abs(x.start - pos), abs(x.end - pos)) for x in ls.itertuples()))
    nd = pd.Series(nd)
    print('   null distance to the nearest LSR (random positions of windows that hold an LSR): median %d, <= 1 kb %.3f, <= 3.5 kb %.3f (n=%d)' % (nd.median(), (nd <= 1000).mean(), (nd <= 3500).mean(), len(nd)))
    # ---- S3 families of the downstream ORFs of the distinct loci (+ six known modules)
    fam = {}
    for r in reps.itertuples():
        if r.down_orf:
            fam[r.down_orf] = ('%s %s %s' % ('novel' if r.novel else 'module-window', r.site_group, r.contig.split('_PACBIO_')[1]), prot[r.down_orf], r.down_pfam, r.element_group)
    modp = fasta(a.out + '/modules/orfs.faa')
    kn = pd.read_csv(a.out + '/modules/loot_neighbours.tsv', sep='\t')
    for r in kn.itertuples():
        orf = '%s|%s' % (r.module, r.down1.split(' ')[0])
        if orf in modp:
            fam[orf] = ('known ' + r.module, modp[orf], '', 'known')
    write_fa(o + '/work/down.faa', {k: v[1] for k, v in fam.items()})
    sh('%s/diamond makedb --in %s/work/down.faa -d %s/work/down --quiet && %s/diamond blastp -q %s/work/down.faa -d %s/work/down --very-sensitive -e 1e-3 --threads %d -o %s/work/down.tsv --outfmt 6 qseqid sseqid pident length qlen slen --quiet' % (SB, o, o, SB, o, o, thr, o))
    par2 = {k: k for k in fam}

    def find2(x):
        while par2[x] != x:
            par2[x] = par2[par2[x]]
            x = par2[x]
        return x
    if os.path.getsize(o + '/work/down.tsv'):
        t = pd.read_csv(o + '/work/down.tsv', sep='\t', header=None, names='q s pid alen qlen slen'.split())
        t = t[(t.pid >= 30) & (t.alen / t.qlen >= 0.5) & (t.alen / t.slen >= 0.5) & (t.q != t.s)]
        for q, s_ in zip(t.q, t.s):
            par2[find2(q)] = find2(s_)
    cls = collections.defaultdict(list)
    for k in fam:
        cls[find2(k)].append(k)
    fr = []
    for i, (k, v) in enumerate(sorted(cls.items(), key=lambda kv: -len(kv[1])), 1):
        fr.append(dict(family='F%02d' % i, n=len(v), members=';'.join(fam[x][0] for x in v), element_groups=';'.join(sorted(set(fam[x][3] for x in v))), aa=','.join(str(len(fam[x][1])) for x in v),
                       pfam=';'.join(sorted(set(p_ for x in v for p_ in fam[x][2].split(',') if p_)))))
    pd.DataFrame(fr).to_csv(o + '/loot_downstream_families_30id.tsv', sep='\t', index=False)
    sz = sorted((len(v) for v in cls.values()), reverse=True)
    print('S3 downstream ORFs of %d distinct loci with an ORF (+ known): %d; families (30 %% id, mutual 50 %% cover, single linkage) %d; sizes %s; singletons %d; with a Pfam hit %d ORFs' % (
        len(fam), len(fam), len(cls), sz[:10], sum(1 for x in sz if x == 1), sum(1 for v in fam.values() if v[2])))
    # ---- S2 over the contrasts
    pb = pd.read_csv(a.out + '/alleles/pairs_b.tsv', sep='\t', keep_default_na=False)
    print('S2 table: see pairs_b.tsv hth_*_in_segment; categories', pb.category.value_counts().to_dict())
    # base rate of an HTH-type ORF in a random 12 kb stretch of the novel windows (no LOOT inside)
    hth_re = HTH_RE
    base = []
    for _ in range(2000):
        k = rng.choice(wkeys)
        gw = orf_by_w[k]
        if gw.empty:
            continue
        lo = rng.randint(int(gw.start.min()), max(int(gw.start.min()), int(gw.end.max()) - 12000))
        sel = gw[(gw.start >= lo) & (gw.end <= lo + 12000)]
        base.append(int(any(hth_re.match(n) for p_ in sel.pfam for n in p_.split(',') if n)))
    print('   base rate: a random 12 kb stretch of the LOOT windows holds >= 1 HTH-type ORF in %.3f of %d draws' % (sum(base) / len(base), len(base)))
    sites_extra(a, lt_, lw, wfa, gdf, trna)
    return dict(S1=S1)

def junction_coords(a, wseq, wa, wb, asm, contig, strand, F=1500):
    """exact junction of a verified class b pair: the last base of the window's left flank and the first base of the right flank on the target
    contig (target contig coordinates, 1-based; the left / right flank follow the window, so for a - strand target 'left' has the larger coordinate),
    maximal extension of each flank into the absent segment (matching bases) and the resulting junction microhomology (att core, bp)"""
    ff = asm_fasta(a, asm)
    t = ff.fetch(contig).upper()
    tl = len(t)
    to = t if strand == '+' else rc(t)
    al = mappy.Aligner(seq=to, preset='asm10', best_n=3)
    lq, rq = wseq[wa - 1 - F:wa - 1], wseq[wb:wb + F]
    hl = max([h for h in al.map(lq) if h.strand == 1], key=lambda h: h.mlen, default=None)
    hr = max([h for h in al.map(rq) if h.strand == 1], key=lambda h: h.mlen, default=None)
    if hl is None or hr is None:
        return None
    tL = hl.r_en + (len(lq) - hl.q_en)
    tR = hr.r_st + 1 - hr.q_st
    eL = 0
    while wa - 1 + eL < len(wseq) and tL + eL < len(to) and wseq[wa - 1 + eL] == to[tL + eL] and eL < 200:
        eL += 1
    eR = 0
    while wb - 1 - eR >= 0 and tR - 2 - eR >= 0 and wseq[wb - 1 - eR] == to[tR - 2 - eR] and eR < 200:
        eR += 1
    conv = (lambda x: x) if strand == '+' else (lambda x: tl - x + 1)
    return dict(target_left_flank_last_base=conv(tL), target_right_flank_first_base=conv(tR), gap_bp=tR - tL - 1, ext_left=eL, ext_right=eR,
                junction_homology_bp=max(0, tL + eL - (tR - eR) + 1))


def _mafft_id(a, b, wd):
    write_fa(wd + '/mi.fa', {'a': a, 'b': b})
    out = subprocess.run('/shared/software/bin/mafft --quiet --auto %s/mi.fa' % wd, shell=True, capture_output=True, text=True).stdout
    sq = [''.join(x.split('\n')[1:]) for x in out.strip().split('>')[1:]]
    m = sum(1 for x, y in zip(*sq) if x == y and x != '-')
    n = sum(1 for x, y in zip(*sq) if x != '-' and y != '-')
    return m / max(1, n)


def sites_extra(a, lt_, lw, wfa, gdf, trna):
    """b-table, dynamics, host, layouts (called by cmd_sites)"""
    import itertools
    o = a.out + '/sites'
    wd = o + '/work'
    thr = a.threads
    al = pd.read_csv(a.out + '/alleles/target_contigs_per_window.tsv', sep='\t', keep_default_na=False)
    wins = lw.set_index('key')
    # ---- 0. exact junctions of every verified class b pair
    jr = []
    for r in al[al.cls == 'b'].itertuples():
        ww = wins.loc[r.window]
        wa_, wb_ = [int(v) for v in r.absent_window_segment.split('-')]
        j = junction_coords(a, wfa[r.window], wa_, wb_, r.target_assembly, r.target_contig, r.strand)
        if j:
            jr.append(dict(site_group=r.window_site_group, loot_window_sample=ww['sample'], loot_window_contig=ww.contig, absent_segment_contig_coords='%d-%d' % (wa_ + ww.win_start - 1, wb_ + ww.win_start - 1),
                           segment_bp=wb_ - wa_ + 1, target_sample=asm_sample(r.target_assembly), target_contig=r.target_contig, target_len=r.target_len, target_strand=r.strand, **j,
                           flankL_ident_0_1kb=r.flankL_ident_0_1kb, flankR_ident_0_1kb=r.flankR_ident_0_1kb))
    pd.DataFrame(jr).to_csv(o + '/verified_class_b_junctions.tsv', sep='\t', index=False)
    print('JUNCTIONS written for %d verified class b rows' % len(jr))
    # ---- 1. dynamics: site x sample states seen as contigs (novel site groups)
    rows = []
    for r in lw[lw.novel].itertuples():
        d_, c_, p_ = parse_sample(r.sample)
        rows.append(dict(site_group=r.site_group, sample=r.sample, date=d_, compartment=c_, plot=p_, state='LOOT element %s' % r.element_group, contig=r.contig, evidence='census LOOT hit in the contig'))
    for r in al[al.cls.isin(['a', 'a_contig_ends', 'b'])].itertuples():
        asm_id = r.target_assembly
        smp = asm_sample(asm_id)
        d_, c_, p_ = parse_sample(smp)
        if r.cls == 'b':
            gap = float(r.replacing_target_bp)
            st = 'empty site (flanks joined, gap %d bp)' % gap if gap <= 50 else ('replaced, no LOOT (%d bp)' % gap if not r.loot_in_replacing_segment else 'replaced, other LOOT element (%d bp)' % gap)
            ev = 'both flanks >= 1 kb at >= 95 %, verified'
        else:
            st = 'same LOOT element (collinear through the LOOT)'
            ev = 'class ' + r.cls
        rows.append(dict(site_group=r.window_site_group, sample=smp, date=d_, compartment=c_, plot=p_, state=st, contig=r.target_contig, evidence=ev))
    dy = pd.DataFrame(rows).drop_duplicates(['site_group', 'sample', 'state', 'contig'])
    dy.to_csv(o + '/dynamics_site_x_sample.tsv', sep='\t', index=False)
    # sites with more than one state
    st_short = dy.assign(k=dy.state.str.replace(r' \(.*', '', regex=True).str.replace(r'LOOT element EG\d+', 'LOOT element', regex=True))
    ps = st_short.groupby('site_group').k.agg(lambda x: sorted(set(x)))
    multi = ps[ps.apply(len) > 1]
    print('DYNAMICS: novel-site rows %d, sites %d, samples %d; sites with >= 2 states seen as contigs: %d' % (len(dy), dy.site_group.nunique(), dy['sample'].nunique(), len(multi)))
    for sg, v in multi.items():
        sub = st_short[st_short.site_group == sg]
        print('  %s: %s' % (sg, '; '.join('%s: %s' % (k, ','.join(sorted(set('%s %s' % (x.date[5:], 'RHZ' if x.compartment == 'rhizosphere' else 'B') for x in g.itertuples())))) for k, g in sub.groupby('k'))))
    # ---- 2. host (novel windows)
    ws = pd.read_csv(a.out + '/alleles/window_summary.tsv', sep='\t', keep_default_na=False)
    ws['LSR_best_identity'] = pd.to_numeric(ws.LSR_best_identity, errors='coerce')
    print('HOST: novel windows %d; LSR (>=250 aa) in region %d; best tip identity >= 40 %%: %d, >= 60 %%: %d, >= 80 %%: %d' % (
        len(ws), (ws.LSR_orf != '').sum(), (ws.LSR_best_identity >= 40).sum(), (ws.LSR_best_identity >= 60).sum(), (ws.LSR_best_identity >= 80).sum()))
    h = ws[ws.LSR_best_identity >= 40]
    print('  best tip phylum:', h.LSR_best_tip_phylum.value_counts().to_dict())
    print('  best tip host_group:', h.LSR_best_tip_host.value_counts().head(12).to_dict())
    print('  GC of the windows median %.3f (IQR %.3f-%.3f)' % (ws.GC.median(), ws.GC.quantile(.25), ws.GC.quantile(.75)))
    print('  nearest tRNA to the LOOT (any distance) among windows with a tRNA: %s' % ws[ws.nearest_tRNA != ''].nearest_tRNA.str.replace(r' .*', '', regex=True).value_counts().head(10).to_dict())
    # ---- 3. layouts and identities for the two focus groups
    focus = {}
    for nm, ctg in (('SG18 (first worker, 9 contigs)', '_49467_L'), ('SG66 (first worker, 2 contigs)', '_11560_L')):
        m_ = lw[lw.contig.str.endswith(ctg)]
        if len(m_):
            focus[nm] = m_.iloc[0].site_group
    lay = []
    for nm, sg in focus.items():
        sub = lw[lw.site_group == sg]
        keys = list(sub.key)
        fg = o + '/work/full_genes_%s.tsv' % sg
        if not os.path.exists(fg):
            regs = {k: wfa[k] for k in keys}
            tr = trna_scan(regs, wd, thr)
            allg = []
            for k, s_ in regs.items():
                for g_ in pyro_genes(s_, 0, k):
                    g_['window'] = k
                    allg.append(g_)
            pf = pfam_of(allg, wd, 'full_orfs_' + sg, thr)
            for g_ in allg:
                g_['pfam'] = pf.get(g_['orf'], '')
                g_['is_lsr'] = bool(re.search('Resolvase|Recombinase|Zn_ribbon_recom', g_['pfam'])) and g_['aa'] >= 250
            pd.DataFrame([{k: v for k, v in g_.items() if k != 'prot'} for g_ in allg]).to_csv(fg, sep='\t', index=False)
            pd.DataFrame(tr, columns=['window', 'start', 'end', 'strand', 'type', 'anticodon', 'score']).to_csv(o + '/work/full_trna_%s.tsv' % sg, sep='\t', index=False)
            write_fa(o + '/work/full_orfs_%s.faa' % sg, {g_['orf']: g_['prot'] for g_ in allg})
        g_all = pd.read_csv(fg, sep='\t', keep_default_na=False)
        t_all = pd.read_csv(o + '/work/full_trna_%s.tsv' % sg, sep='\t', keep_default_na=False)
        pr_ = fasta(o + '/work/full_orfs_%s.faa' % sg)
        lsr_seq, loot_seq = {}, {}
        for r in sub.itertuples():
            s0 = r.win_start - 1
            ls_ = parse_loots(r.loot_in_window_bp)
            gg = g_all[(g_all.window == r.key) & (g_all.is_lsr.astype(str) == 'True')]
            tt = t_all[t_all.window == r.key]
            nm_ = r.contig.split('_PACBIO_')[1]
            if len(gg):
                x = min(gg.itertuples(), key=lambda x: abs((x.start + x.end) / 2 - ls_[0][0]))
                lsr_seq[nm_ + '|' + r.element_group] = pr_[x.orf]
            sq = wfa[r.key][ls_[0][0] - 1:ls_[0][1]]
            loot_seq[nm_ + '|' + r.element_group] = sq if ls_[0][2] == '+' else rc(sq)
            d_, c_, p_ = parse_sample(r.sample)
            lay.append(dict(group=nm, site_group=sg, sample=r.sample, date=d_, compartment=c_, contig=nm_, contig_len=r.contig_len, window_in_contig='%d-%d' % (r.win_start, r.win_end),
                            element_group=r.element_group, loot='; '.join('%d-%d%s(%.1f)' % (h[0] + s0, h[1] + s0, h[2], h[3]) for h in ls_),
                            lsr_ge250aa='; '.join('%d-%d%s %daa' % (x.start + s0, x.end + s0, x.strand, x.aa) for x in gg.itertuples()),
                            tRNA='; '.join('%d-%d%s %s(%s)' % (x.start + s0, x.end + s0, x.strand, x.type, x.anticodon) for x in tt.itertuples()),
                            contig_start_in_window=int(r.win_start == 1), contig_end_in_window=int(r.win_end == r.contig_len)))
        print('IDENTITY %s (%s): LSR aa / LOOT nt, mafft, by element-group pair (min-max, n pairs)' % (nm, sg))
        for what, dct in (('LSR', lsr_seq), ('LOOT', loot_seq)):
            res = collections.defaultdict(list)
            for (ka, sa), (kb, sb) in itertools.combinations(dct.items(), 2):
                res[tuple(sorted((ka.split('|')[1], kb.split('|')[1])))].append(_mafft_id(sa, sb, wd))
            for k, v in sorted(res.items()):
                print('   %s %s: %.3f-%.3f (n=%d)' % (what, '-'.join(k), min(v), max(v), len(v)))
    pd.DataFrame(lay).to_csv(o + '/layout_focus_groups.tsv', sep='\t', index=False)


# ------------------------------------------------------------------------------------------------ main below

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cmd', choices=['modules', 'pairs', 'states', 'contigs', 'inventory', 'synthesis', 'alleles', 'sites', 'all'])
    ap.add_argument('--out', default=OUTD)
    ap.add_argument('--threads', type=int, default=3)
    ap.add_argument('--tbl-dir', default=CENSUS + '/tbl')
    a = ap.parse_args()
    a.threads = min(a.threads, 3)
    os.makedirs(a.out, exist_ok=True)
    order = ['modules', 'pairs', 'states', 'contigs', 'inventory', 'synthesis'] if a.cmd == 'all' else [a.cmd]
    for c in order:
        print('==== %s' % c, flush=True)
        globals()['cmd_' + c](a)


if __name__ == '__main__':
    main()
