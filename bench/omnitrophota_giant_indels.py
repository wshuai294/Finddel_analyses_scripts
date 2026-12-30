#!/usr/bin/env python
"""Omnitrophota: are the Finddel InDels inside giant genes / proteins?

Usage (env finddel; needs numpy, pyrodigal, hmmsearch + blastn on PATH or via --hmmsearch / --blastn):
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omnitrophota_giant_indels.py \
        --workdir /groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20 \
        --threads 8 [--force] [--nperm 10000] [--release DIR] [--mob FILE]

--release DIR: folder with complete_indels_ge500bp.tsv / .fna (default: the 2026-11-16 release, 7 circular genomes).
  genomes.tsv in DIR is used when present (columns genome_id, contig, genome_fasta, genome_length, tax_phylum, vcf);
  otherwise the genome rows are the distinct (genome_id, contig, genome_fasta, genome_length) of the record table
  (the secondary VCF-record set needs genomes.tsv's `vcf` column and is then skipped, written as an empty table).
--mob FILE: sides records.tsv with record_uid, tax_phylum, class_in_element (default: the 2026-11-16 sides table).
Records and mobility rows are restricted to tax_phylum == Omnitrophota.

Steps (all tables are regenerated into --workdir; coordinates 1-based closed, INS start = end = base before):
 1. pyrodigal (single mode, trained on each genome) -> genes_<genome>.tsv, proteins.faa, size-class table,
    hmmsearch --cut_ga (Pfam 36) on proteins >= 2,000 aa -> pfam_giant_domains.tsv.
 2. per record: reference genes at the breakpoints, relative position inside the gene.
 3. per record: the alternative allele (DEL / REP: reference with [start,end] cut out, REP: inserted sequence in
    its place; INS: reference with the insertion), >= 60 kb each side, same trained model; gene spanning the junction.
 4. sites (breakpoints within 30 bp, one genome), enrichment tests (binomial / Poisson-binomial and permutation).
 5. InDels inside a giant gene: mobile element / own repeat units (blastn event vs +-10 kb flank) / other.
Outputs: records.tsv, sites.tsv, tests.tsv, giant_site_classes.tsv, secondary_vcf_records.tsv, report_tables.md.
"""
import argparse, csv, collections, math, os, subprocess, sys, tempfile
import numpy as np
import pyrodigal

R = '/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-16'
MOB = '/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-16_sides/records.tsv'
PFAM = '/shared/db/pfam/36/Pfam-A.hmm'
THR = [2000, 5000, 10000]
FLANK = 60000
SITE_BP = 30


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


def tsv(path):
    return list(csv.DictReader(open(path), delimiter='\t'))


def write_tsv(path, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(path, 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for r in rows:
            f.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')


def call_genes(gf, seq):
    out = []
    for i, g in enumerate(gf.find_genes(seq.encode())):
        prot = g.translate().rstrip('*')
        out.append(dict(gid='g%05d' % (i + 1), start=g.begin, end=g.end, strand=g.strand, aa=len(prot),
                        partial=int(bool(g.partial_begin or g.partial_end)), prot=prot))
    return out


def overlapping(genes, a, b):
    return [g for g in genes if g['start'] <= b and g['end'] >= a]


def spanning(genes, a, b):
    """genes covering every base from a to b"""
    return [g for g in genes if g['start'] <= a and g['end'] >= b]


def rel_pos(g, p):
    f = (p - g['start']) / (g['end'] - g['start'] + 1)
    return f if g['strand'] == 1 else 1 - f


def fmt_genes(gs, p=None):
    return ';'.join('%s:%daa:%s%s' % (g['gid'], g['aa'], '+' if g['strand'] == 1 else '-',
                                      (':rel%.2f' % rel_pos(g, p)) if p is not None else '') for g in gs) or '-'


def maxaa(gs):
    return max([g['aa'] for g in gs], default=0)


def union_bp(intervals):
    iv = sorted(intervals)
    tot, cur_s, cur_e = 0, None, None
    for s, e in iv:
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s + 1
    return tot


def blast_repeat(query, subject, tmp):
    """event vs flank: returns (query coverage, weighted identity) over HSPs >= 80 % identity"""
    if len(subject) < 50 or len(query) < 30:
        return 0.0, 0.0
    qf, sf = os.path.join(tmp, 'q.fa'), os.path.join(tmp, 's.fa')
    open(qf, 'w').write('>q\n' + query + '\n')
    open(sf, 'w').write('>s\n' + subject + '\n')
    r = subprocess.run([ARGS.blastn, '-task', 'blastn', '-query', qf, '-subject', sf, '-perc_identity', '80',
                        '-evalue', '1e-5', '-dust', 'no', '-outfmt', '6 qstart qend pident length'],
                       capture_output=True, text=True)
    ivs, num, den = [], 0.0, 0
    for l in r.stdout.splitlines():
        qs, qe, pid, ln = l.split('\t')
        qs, qe = sorted((int(qs), int(qe)))
        ivs.append((qs, qe))
        num += float(pid) * int(ln)
        den += int(ln)
    if not ivs:
        return 0.0, 0.0
    return union_bp(ivs) / len(query), num / den / 100


def pbin_pvalue(ps, k, lower=False):
    """exact P(X >= k) (or P(X <= k) with lower) for a sum of independent Bernoulli(p_i)"""
    dist = np.array([1.0])
    for p in ps:
        dist = np.convolve(dist, [1 - p, p])
    return float(dist[:k + 1].sum()) if lower else float(dist[k:].sum())


def main():
    global ARGS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--workdir', default='/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-20')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--nperm', type=int, default=10000)
    ap.add_argument('--force', action='store_true', help='rerun hmmsearch even if its table exists')
    ap.add_argument('--hmmsearch', default='/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmsearch')
    ap.add_argument('--blastn', default='/home/shuaiw/miniconda3/envs/bakta_env/bin/blastn')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--release', default=R)
    ap.add_argument('--mob', default=MOB)
    ap.add_argument('--del-start-offset', type=int, default=0,
                    help='added to the start of DEL / REP rows (INS untouched). 0 for the 2026-11-16 release (start = first '
                         'removed base); 1 for the linear-round releases, whose DEL / REP start is the base BEFORE the '
                         'removed segment (= VCF POS). The run stops when the event sequence of a DEL / REP does not '
                         'equal the reference slice [start+offset, end].')
    ARGS = ap.parse_args()
    W = ARGS.workdir
    os.makedirs(W, exist_ok=True)
    tmp = os.path.join(W, 'tmp')
    os.makedirs(tmp, exist_ok=True)

    rel, mobfile = ARGS.release, ARGS.mob
    table = [r for r in tsv(rel + '/complete_indels_ge500bp.tsv') if r['tax_phylum'] == 'Omnitrophota']
    if os.path.exists(rel + '/genomes.tsv'):
        genomes = [r for r in tsv(rel + '/genomes.tsv') if r['tax_phylum'] == 'Omnitrophota']
        have_vcf = True
    else:
        genomes, seen = [], set()
        for r in table:
            key = (r['genome_id'], r['contig'], r['genome_fasta'], r['genome_length'])
            if key not in seen:
                seen.add(key)
                genomes.append({k: r[k] for k in ('genome_id', 'contig', 'genome_fasta', 'genome_length')})
        assert len({g['genome_id'] for g in genomes}) == len(genomes), 'one contig per genome_id expected'
        have_vcf = False
    gids = [r['genome_id'] for r in genomes]
    G = {}
    # ---------------- step 1: genes ----------------
    allprot = open(os.path.join(W, 'proteins.faa'), 'w')
    giantprot = open(os.path.join(W, 'proteins_ge2000aa.faa'), 'w')
    cover = {}
    for r in genomes:
        gid = r['genome_id']
        fa = read_fasta(r['genome_fasta'])
        seq = fa.get(r['contig']) or (list(fa.values())[0] if len(fa) == 1 else None)
        assert seq is not None, gid
        assert len(seq) == int(r['genome_length']), (gid, len(seq), r['genome_length'])
        gf = pyrodigal.GeneFinder(meta=False)
        gf.train(seq.encode())
        genes = call_genes(gf, seq)
        for g in genes:
            allprot.write('>%s|%s\n%s\n' % (gid, g['gid'], g['prot']))
            if g['aa'] >= 2000:
                giantprot.write('>%s|%s\n%s\n' % (gid, g['gid'], g['prot']))
        write_tsv(os.path.join(W, 'genes_%s.tsv' % gid), genes, ['gid', 'start', 'end', 'strand', 'aa', 'partial'])
        G[gid] = dict(row=r, seq=seq, gf=gf, genes=genes)
        arr = np.zeros(len(seq) + 3, dtype=np.int32)  # max aa of a gene covering each position (1-based)
        for g in genes:
            arr[g['start']:g['end'] + 1] = np.maximum(arr[g['start']:g['end'] + 1], g['aa'])
        cover[gid] = arr
        print('genes', gid, len(genes), 'max aa', maxaa(genes), file=sys.stderr)
    allprot.close()
    giantprot.close()

    dom = os.path.join(W, 'pfam_ge2000aa.domtblout')
    if ARGS.force or not os.path.exists(dom):
        subprocess.run([ARGS.hmmsearch, '--cut_ga', '--noali', '--cpu', str(ARGS.threads), '-o', '/dev/null',
                        '--domtblout', dom, PFAM, os.path.join(W, 'proteins_ge2000aa.faa')], check=True)
    pf = collections.defaultdict(list)
    prows = []
    for l in open(dom):
        if l.startswith('#'):
            continue
        f = l.split()
        # target name, query (Pfam) name, i-Evalue, score, env from / to (cols 19, 20)
        prows.append(dict(protein=f[0], pfam=f[3], pfam_acc=f[4], i_evalue=f[12], score=f[13],
                          env_from=f[19], env_to=f[20]))
        pf[f[0]].append((int(f[19]), f[3]))
    write_tsv(os.path.join(W, 'pfam_giant_domains.tsv'), prows or [dict(protein='', pfam='')])

    def pfam_str(gid, g):
        key = '%s|%s' % (gid, g['gid'])
        if g['aa'] < 2000:
            return 'not searched'
        c = collections.OrderedDict()
        for _, n in sorted(pf.get(key, [])):
            c[n] = c.get(n, 0) + 1
        return ', '.join('%s x%d' % (n, k) if k > 1 else n for n, k in c.items()) or 'no Pfam GA hit'

    # size-class table + top 15
    size_rows, top_rows = [], []
    for gid in gids:
        gs, L = G[gid]['genes'], len(G[gid]['seq'])
        aas = np.array([g['aa'] for g in gs])
        row = dict(genome=gid, genome_bp=L, n_genes=len(gs), median_aa=int(np.median(aas)), max_aa=int(aas.max()))
        for t in THR:
            sel = [g for g in gs if g['aa'] >= t]
            row['n_ge%d' % t] = len(sel)
            row['bp_frac_ge%d' % t] = round(union_bp([(g['start'], g['end']) for g in sel]) / L, 4)
        size_rows.append(row)
        for rank, g in enumerate(sorted(gs, key=lambda g: -g['aa'])[:15], 1):
            top_rows.append(dict(genome=gid, rank=rank, gene=g['gid'], start=g['start'], end=g['end'],
                                 strand='+' if g['strand'] == 1 else '-', aa=g['aa'], partial=g['partial'],
                                 pfam=pfam_str(gid, g)))
    write_tsv(os.path.join(W, 'gene_size_classes.tsv'), size_rows)
    write_tsv(os.path.join(W, 'top15_longest_proteins.tsv'), top_rows)

    # ---------------- records ----------------
    fna_all = {}
    name, buf = None, []
    for line in open(rel + '/complete_indels_ge500bp.fna'):
        if line.startswith('>'):
            if name:
                fna_all[name] = ''.join(buf).upper()
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        fna_all[name] = ''.join(buf).upper()
    mob = collections.defaultdict(set)
    for r in tsv(mobfile):
        if r['tax_phylum'] == 'Omnitrophota':
            mob[r['record_uid']].add(r['class_in_element'])

    def mob_class(uid):
        s = mob.get(uid, set())
        if any(('recombinase' in c) or c == 'LSR' for c in s):
            return 'recombinase'
        if any('transposase' in c for c in s):
            return 'transposase_only'
        return 'none'

    recs = []
    n_seq_mismatch = 0
    tdir = tempfile.mkdtemp(dir=tmp)
    for r in table:
        gid = r['genome_id']
        g = G[gid]
        seq, genes, gf = g['seq'], g['genes'], g['gf']
        typ, s, e = r['type'], int(r['start']), int(r['end'])
        if typ != 'INS':
            s += ARGS.del_start_offset
        uid = r['record_uid']
        rec = dict(record_uid=uid, genome_id=gid, type=typ, start=s, end=e, event_bp=r['event_bp'],
                   removed_bp=r['removed_bp'], inserted_bp=r['inserted_bp'], filter=r['filter'],
                   support=r['support'], af=r['af'], sv_class=r['sv_class'], mob_class=mob_class(uid))
        # reference genes at the breakpoints
        if typ == 'INS':
            gs = spanning(genes, s, s + 1)
            rec['ref_bp_genes'] = fmt_genes(gs, s)
            rec['ref_bp_max_aa'] = maxaa(gs)
            rec['ref_overlap_max_aa'] = rec['ref_bp_max_aa']
            ins = fna_all[uid]
            m = len(ins)
            ref_removed = ''
        else:
            gs_s, gs_e = overlapping(genes, s, s), overlapping(genes, e, e)
            rec['ref_bp_genes'] = 'L=' + fmt_genes(gs_s, s) + '|R=' + fmt_genes(gs_e, e)
            rec['ref_bp_max_aa'] = maxaa(gs_s + gs_e)
            rec['ref_overlap_max_aa'] = maxaa(overlapping(genes, s, e))
            ref_removed = seq[s - 1:e]
            if typ == 'DEL':
                ins, m = '', 0
                if fna_all.get(uid) is not None and fna_all[uid] != ref_removed:
                    n_seq_mismatch += 1
            else:
                ins = fna_all[uid + '|inserted']
                m = len(ins)
                if fna_all.get(uid + '|removed') not in (None, ref_removed):
                    n_seq_mismatch += 1
        # alternative allele; the flank doubles (up to 480 kb) while a gene at a junction runs into the window end
        flank = FLANK
        while True:
            if typ == 'INS':
                left, right = seq[max(0, s - flank):s], seq[s:s + flank]
            else:
                left, right = seq[max(0, s - 1 - flank):s - 1], seq[e:e + flank]
            alt = left + ins + right
            F = len(left)
            ag = call_genes(gf, alt)
            junc = [(F, F + 1)] if typ == 'DEL' else [(F, F + 1), (F + m, F + m + 1)]
            spans = []
            for a, b in junc:
                spans += spanning(ag, a, b)
            chk = spans + (spanning(ag, F, F + m + 1) if typ == 'INS' else [])
            at_edge = any(x['partial'] for x in chk) and (len(left) == flank or len(right) == flank)
            if not at_edge or flank >= 480000:
                break
            flank *= 2
        rec['alt_flank_bp'] = flank
        uniq = {x['gid']: x for x in spans}
        spans = list(uniq.values())
        rec['alt_junction_genes'] = fmt_genes(spans)
        rec['alt_span_max_aa'] = maxaa(spans)
        if typ == 'INS':
            thr = spanning(ag, F, F + m + 1)  # one gene spanning flank, insert, flank
            rec['alt_through_aa'] = maxaa(thr)
            rec['alt_gene_continues'] = 'yes' if thr else 'no'
            rec['alt_span_max_aa'] = maxaa(thr)  # only a gene that continues counts as "inside" in the alt allele
            ref_gs = spanning(genes, s, s + 1)
            if thr and ref_gs:
                rg = max(ref_gs, key=lambda x: x['aa'])
                t = max(thr, key=lambda x: x['aa'])
                rec['alt_frame'] = ('in_frame_same_strand' if (m % 3 == 0 and t['strand'] == rg['strand'] and
                                    abs(t['aa'] - (rg['aa'] + m // 3)) <= 1) else 'other')
            else:
                rec['alt_frame'] = '-' if not thr else 'ref_gene_none'
            rec['broken_ref_gene_aa'] = maxaa(ref_gs) if not thr else 0
        else:
            rec['alt_through_aa'] = rec['alt_span_max_aa']
            rec['alt_gene_continues'] = 'yes' if spans else 'no'
            rec['alt_frame'] = ''
            rec['broken_ref_gene_aa'] = 0
        rec['event_mod3'] = int(r['event_bp']) % 3
        rec['_geom'] = (typ, s, e, int(r['event_bp']))
        # repeat test (only needed when something is giant; cheap, so for all records)
        flank_s = (seq[max(0, s - 10000):s + 10000] if typ == 'INS'
                   else seq[max(0, s - 1 - 10000):s - 1] + 'N' * 50 + seq[e:e + 10000])
        qs = [ins] if typ == 'INS' else ([ref_removed] if typ == 'DEL' else [ref_removed, ins])
        best = (0.0, 0.0)
        for q in qs:
            c, i = blast_repeat(q, flank_s, tdir)
            if c > best[0]:
                best = (c, i)
        rec['flank10kb_cov'], rec['flank10kb_id'] = round(best[0], 3), round(best[1], 3)
        rec['own_repeat'] = 'yes' if best[0] >= 0.8 and best[1] >= 0.8 else 'no'
        for t in THR:
            rec['ref_ge%d' % t] = int(rec['ref_bp_max_aa'] >= t)
            rec['alt_ge%d' % t] = int(rec['alt_span_max_aa'] >= t)
            rec['either_ge%d' % t] = int(rec['ref_bp_max_aa'] >= t or rec['alt_span_max_aa'] >= t)
        recs.append(rec)
        print('rec', uid, typ, rec['ref_bp_max_aa'], rec['alt_span_max_aa'], file=sys.stderr)
    if n_seq_mismatch:
        sys.exit('ERROR: %d DEL / REP event sequences differ from the reference slice [start+%d, end]: wrong '
                 '--del-start-offset (coordinate convention of the record table)' % (n_seq_mismatch, ARGS.del_start_offset))
    cols = [c for c in recs[0] if not c.startswith('_')]
    write_tsv(os.path.join(W, 'records.tsv'), recs, cols)

    # ---------------- sites ----------------
    sites = []
    for gid in gids:
        rs = [r for r in recs if r['genome_id'] == gid]
        parent = list(range(len(rs)))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        bps = [[r['start']] if r['type'] == 'INS' else [r['start'], r['end']] for r in rs]
        for i in range(len(rs)):
            for j in range(i + 1, len(rs)):
                if any(abs(a - b) <= SITE_BP for a in bps[i] for b in bps[j]):
                    parent[find(i)] = find(j)
        grp = collections.defaultdict(list)
        for i in range(len(rs)):
            grp[find(i)].append(rs[i])
        for k, members in enumerate(sorted(grp.values(), key=lambda m: min(x['start'] for x in m)), 1):
            lead = max(members, key=lambda x: int(x['event_bp']))
            prio = {'recombinase': 2, 'transposase_only': 1, 'none': 0}
            cls = max((m['mob_class'] for m in members), key=lambda c: prio[c])
            site = dict(site_id='%s_S%03d' % (gid, k), genome_id=gid, n_records=len(members),
                        records=','.join(m['record_uid'].split('|')[1] for m in members),
                        type=lead['type'], types_in_site=','.join(sorted({m['type'] for m in members})),
                        mob_class=cls, start=lead['start'], end=lead['end'], event_bp=lead['event_bp'],
                        _geom=lead['_geom'])
            for t in THR:
                site['ref_ge%d' % t] = int(any(m['ref_ge%d' % t] for m in members))
                site['either_ge%d' % t] = int(any(m['either_ge%d' % t] for m in members))
            site['ref_bp_max_aa'] = max(m['ref_bp_max_aa'] for m in members)
            site['alt_span_max_aa'] = max(m['alt_span_max_aa'] for m in members)
            sites.append(site)
    write_tsv(os.path.join(W, 'sites.tsv'), sites, [c for c in sites[0] if not c.startswith('_')])

    # ---------------- tests ----------------
    rng = np.random.default_rng(ARGS.seed)
    N = ARGS.nperm
    hits = {t: np.zeros((N, len(sites)), dtype=bool) for t in THR}
    qfrac = {}
    for gid in gids:
        L = len(G[gid]['seq'])
        for t in THR:
            qfrac[gid, t] = union_bp([(g['start'], g['end']) for g in G[gid]['genes'] if g['aa'] >= t]) / L
    for j, st in enumerate(sites):
        arr = cover[st['genome_id']]
        L = len(G[st['genome_id']]['seq'])
        typ, s, e, ev = st['_geom']
        if typ == 'INS':
            p = rng.integers(1, L - 1, size=N)
            a, b = arr[p], arr[p + 1]
            for t in THR:
                hits[t][:, j] = (a >= t) & (b >= t)
        else:
            ln = e - s
            p = rng.integers(1, L - ln, size=N)
            a, b = arr[p], arr[p + ln]
            for t in THR:
                hits[t][:, j] = (a >= t) | (b >= t)
    groups = collections.OrderedDict()
    groups['pooled (all %d genomes)' % len({s['genome_id'] for s in sites})] = list(range(len(sites)))
    if any(s['genome_id'] == 'susan2_1189_C' for s in sites):
        groups['pooled without susan2_1189_C (same strain as susan_543_C)'] = [
            j for j, s in enumerate(sites) if s['genome_id'] != 'susan2_1189_C']
    for gid in gids:
        idx = [j for j, s in enumerate(sites) if s['genome_id'] == gid]
        if idx:
            groups['genome ' + gid] = idx
    for c in ['transposase_only', 'recombinase', 'none']:
        groups['class ' + c] = [j for j, s in enumerate(sites) if s['mob_class'] == c]
    for ty in ['INS', 'DEL', 'REP']:
        groups['type ' + ty] = [j for j, s in enumerate(sites) if s['type'] == ty]
    trows = []
    for gname, idx in groups.items():
        if not idx:
            continue
        for t in THR:
            ps = [qfrac[sites[j]['genome_id'], t] for j in idx]
            for call in ('ref', 'either'):
                obs = sum(sites[j]['%s_ge%d' % (call, t)] for j in idx)
                nul = hits[t][:, idx].sum(axis=1)
                trows.append(dict(group=gname, threshold_aa=t, call=call, n_sites=len(idx), observed=obs,
                                  expected_share=round(float(np.mean(ps)), 4),
                                  expected_n=round(float(np.sum(ps)), 2),
                                  binom_p_ge='%.3g' % pbin_pvalue(ps, obs), binom_p_le='%.3g' % pbin_pvalue(ps, obs, True),
                                  perm_mean=round(float(nul.mean()), 2),
                                  perm_p_ge='%.3g' % ((1 + int((nul >= obs).sum())) / (1 + N)),
                                  perm_p_le='%.3g' % ((1 + int((nul <= obs).sum())) / (1 + N))))
    write_tsv(os.path.join(W, 'tests.tsv'), trows)

    # ---------------- step 5 ----------------
    crow = []
    recd = {r['record_uid'].split('|')[1] + '@' + r['genome_id']: r for r in recs}
    for st in sites:
        if not st['either_ge2000']:
            continue
        mem = [recd[m + '@' + st['genome_id']] for m in st['records'].split(',')]
        gm = [m for m in mem if m['either_ge2000']]
        mc = st['mob_class']
        rep = any(m['own_repeat'] == 'yes' for m in gm)
        if mc != 'none':
            cat = '(a) mobile element (%s)' % mc
        elif rep:
            cat = '(b) own repeat units'
        else:
            cat = '(c) other'
        for m in gm:
            crow.append(dict(site_id=st['site_id'], genome_id=st['genome_id'], record=m['record_uid'],
                             type=m['type'], start=m['start'], end=m['end'], event_bp=m['event_bp'],
                             mod3=m['event_mod3'], mob_class=m['mob_class'], ref_bp_genes=m['ref_bp_genes'],
                             ref_bp_max_aa=m['ref_bp_max_aa'], alt_junction_genes=m['alt_junction_genes'],
                             alt_span_max_aa=m['alt_span_max_aa'], alt_gene_continues=m['alt_gene_continues'],
                             alt_frame=m['alt_frame'], flank10kb_cov=m['flank10kb_cov'],
                             flank10kb_id=m['flank10kb_id'], own_repeat=m['own_repeat'],
                             in_ge5000=m['either_ge5000'], in_ge10000=m['either_ge10000'], category=cat))
    write_tsv(os.path.join(W, 'giant_site_classes.tsv'), crow or [dict(site_id='none')])

    # ---------------- secondary: all other VCF records, reference genes only ----------------
    intable = {(r['genome_id'], r['record_id']) for r in table}
    sec = []
    for r in (genomes if have_vcf else []):
        gid = r['genome_id']
        vcf = os.path.join(rel, r['vcf'])
        for l in open(vcf):
            if l.startswith('#'):
                continue
            f = l.rstrip('\n').split('\t')
            if (gid, f[2]) in intable:
                continue
            info = dict(x.split('=', 1) if '=' in x else (x, '1') for x in f[7].split(';'))
            sv = info.get('SVTYPE', '?')
            pos = int(f[1])
            genes = G[gid]['genes']
            if sv == 'INS' or sv == 'BND' or 'END' not in info:
                gs = spanning(genes, pos, pos + 1) if sv == 'INS' else overlapping(genes, pos, pos)
                mx = maxaa(gs)
                bp = str(pos)
            else:
                end = int(info['END'])
                gs = overlapping(genes, pos + 1, pos + 1) + overlapping(genes, end, end)
                mx = maxaa(gs)
                bp = '%d-%d' % (pos + 1, end)
            sec.append(dict(genome_id=gid, record_id=f[2], svtype=sv, filter=f[6], breakpoints=bp,
                            svlen=info.get('SVLEN', ''), ref_bp_max_aa=mx, ref_bp_genes=fmt_genes(gs)))
    write_tsv(os.path.join(W, 'secondary_vcf_records.tsv'),
              sec or [dict(genome_id='', record_id='', svtype='', filter='', breakpoints='', svlen='',
                           ref_bp_max_aa='', ref_bp_genes='')])

    # ---------------- report tables (markdown) ----------------
    def md(rows, cols):
        o = ['| ' + ' | '.join(cols) + ' |', '|' + '---|' * len(cols)]
        for r in rows:
            o.append('| ' + ' | '.join(str(r.get(c, '')) for c in cols) + ' |')
        return '\n'.join(o)
    out = ['## Table 1a: gene size classes per genome', md(size_rows, list(size_rows[0].keys())), '',
           '## Table 1b: the 15 longest proteins per genome (Pfam GA hits from hmmsearch on proteins >= 2,000 aa)']
    for gid in gids:
        out += ['', '### ' + gid, md([r for r in top_rows if r['genome'] == gid],
                                     ['rank', 'gene', 'start', 'end', 'strand', 'aa', 'partial', 'pfam'])]
    out += ['', '## Table 4: enrichment tests', md(trows, list(trows[0].keys())), '']
    cnt = collections.Counter()
    out += ['## Table 5: InDels inside a giant gene (>= 2,000 aa, either allele)',
            md(crow, ['site_id', 'record', 'type', 'start', 'end', 'event_bp', 'mod3', 'mob_class', 'ref_bp_max_aa',
                      'alt_span_max_aa', 'alt_gene_continues', 'alt_frame', 'flank10kb_cov', 'flank10kb_id',
                      'in_ge5000', 'in_ge10000', 'category']) if crow else '(none)']
    open(os.path.join(W, 'report_tables.md'), 'w').write('\n'.join(out) + '\n')
    open(os.path.join(W, 'run_notes.txt'), 'w').write(
        'records %d, sites %d, event sequence mismatches vs reference slice: %d\n' % (len(recs), len(sites), n_seq_mismatch))
    print('done: records %d sites %d seq_mismatch %d' % (len(recs), len(sites), n_seq_mismatch), file=sys.stderr)


if __name__ == '__main__':
    main()
