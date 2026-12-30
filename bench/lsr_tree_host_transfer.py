#!/usr/bin/env python
"""Host specificity of the LSR protein tree and the non-CPR tips nested among CPR tips.

A. Tree statistics: Fitch parsimony vs a label-shuffling null, host-pure clades, nested tips.
B. For every nested non-CPR tip (and the non-CPR members of the mixed clusters): protein identity to CPR LSRs
   (blastp, all member proteins), element-level blastn against CPR LSR elements, GC and tetranucleotide
   composition, tRNA site, structure flags, same-sample CPR context.
C. Symmetric short check for CPR tips nested in non-CPR clades (protein table only).

All coordinates are 1-based closed. Outputs: TSV tables in --out, a markdown snippet tables.md.
Tools used: blastp / blastn / makeblastdb / tRNAscan-SE (found on PATH or via the conda envs).
"""
import argparse
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Align import PairwiseAligner

SD = '/home/shuaiw/Finddel/bench/figures/paper_final/fig3_cpr_indels/source_data/'
REL = '/groups/banfield/projects/multienv/findel/release/'
EXCLUDED_PREFIX = ('asthma_', 'pozobravo_1')
EXCLUDED_SAMPLES = ('RES_22_07_11_W2_D1_B_MG_PACBIO',)
CPR, NON, MIX = 'CPR', 'bacteria (other)', 'mixed'


def is_excluded(sample):
    return str(sample).startswith(EXCLUDED_PREFIX) or str(sample) in EXCLUDED_SAMPLES


def run(cmd, **kw):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        raise RuntimeError(cmd + '\n' + r.stderr[-2000:])
    return r.stdout


# ------------------------------------------------------------------ tree
class Tree:
    """Rooted tree as arrays: postorder node list, children, parent, branch length, support, tip names."""

    def __init__(self, nwk, tips_in_table):
        t = Phylo.read(nwk, 'newick')
        self.t = t
        self.nodes = list(t.find_clades(order='postorder'))
        self.idx = {id(n): i for i, n in enumerate(self.nodes)}
        self.children = [[self.idx[id(c)] for c in n.clades] for n in self.nodes]
        self.parent = [-1] * len(self.nodes)
        for i, ch in enumerate(self.children):
            for c in ch:
                self.parent[c] = i
        self.blen = [(n.branch_length or 0.0) for n in self.nodes]
        self.support = [n.confidence for n in self.nodes]
        self.is_tip = [len(ch) == 0 for ch in self.children]
        self.name = [n.name for n in self.nodes]
        self.tipidx = [i for i, x in enumerate(self.is_tip) if x]
        self.root = len(self.nodes) - 1
        missing = [self.name[i] for i in self.tipidx if self.name[i] not in tips_in_table]
        if missing:
            raise SystemExit('tree tips missing from the tip table: %s' % missing[:5])
        # tip sets per node
        self.tips_of = [None] * len(self.nodes)
        for i in range(len(self.nodes)):
            self.tips_of[i] = [i] if self.is_tip[i] else [x for c in self.children[i] for x in self.tips_of[c]]
        self.depth = [0.0] * len(self.nodes)
        for i in range(len(self.nodes) - 1, -1, -1):
            if self.parent[i] >= 0:
                self.depth[i] = self.depth[self.parent[i]] + self.blen[i]

    def ancestors(self, i):
        while self.parent[i] >= 0:
            i = self.parent[i]
            yield i

    def dist(self, a, b):
        # lca via the ancestor set of a
        sa = set([a] + list(self.ancestors(a)))
        y = b
        while y not in sa:
            y = self.parent[y]
        return self.depth[a] + self.depth[b] - 2 * self.depth[y]

    def fitch(self, state):
        """state: dict tip node index -> 1 (CPR) or 2 (non-CPR). Returns the minimum number of changes."""
        s = [0] * len(self.nodes)
        changes = 0
        for i in range(len(self.nodes)):
            if self.is_tip[i]:
                s[i] = state[i]
                continue
            inter = 3
            union = 0
            for c in self.children[i]:
                inter &= s[c]
                union |= s[c]
            if inter:
                s[i] = inter
            else:
                s[i] = union
                changes += 1
        return changes


def fitch_perm(tree, state, nperm, seed):
    """Observed Fitch count and a label-shuffling null (all permutations processed as one numpy batch)."""
    obs = tree.fitch(state)
    rng = np.random.default_rng(seed)
    tips = tree.tipidx
    vals = np.array([state[i] for i in tips], dtype=np.uint8)
    perm = np.stack([rng.permutation(vals) for _ in range(nperm)])  # nperm x ntips
    pos = {t: j for j, t in enumerate(tips)}
    s = [None] * len(tree.nodes)
    changes = np.zeros(nperm, dtype=np.int64)
    for i in range(len(tree.nodes)):
        if tree.is_tip[i]:
            s[i] = perm[:, pos[i]]
            continue
        inter = np.full(nperm, 3, dtype=np.uint8)
        union = np.zeros(nperm, dtype=np.uint8)
        for c in tree.children[i]:
            inter &= s[c]
            union |= s[c]
        empty = inter == 0
        changes += empty
        s[i] = np.where(empty, union, inter)
    null = changes
    pval = (np.sum(null <= obs) + 1) / (nperm + 1)
    return obs, null, pval


def host_clades(tree, state, target, min_tips=10, min_frac=0.85):
    """Maximal clades with >= min_tips tips and >= min_frac tips of state `target`."""
    ok = {}
    for i in range(len(tree.nodes)):
        if tree.is_tip[i]:
            continue
        tl = tree.tips_of[i]
        n = len(tl)
        k = sum(1 for x in tl if state[x] == target)
        ok[i] = (n >= min_tips and k / n >= min_frac, n, k)
    out = []
    for i, (q, n, k) in ok.items():
        if not q:
            continue
        if any(ok.get(a, (False,))[0] for a in tree.ancestors(i)):
            continue
        out.append((i, n, k))
    return out


def nested_tips(tree, state, label_of):
    """Tips of the minority state inside a maximal majority clade; one row per tip."""
    rows = []
    for target, other in ((CPR, NON), (NON, CPR)):
        tv, ov = (1, 2) if target == CPR else (2, 1)
        for node, n, k in host_clades(tree, state, tv):
            for x in tree.tips_of[node]:
                if state[x] != ov:
                    continue
                par = tree.parent[x]
                sib = [y for y in tree.tips_of[par] if y != x]
                sib_cpr = sum(1 for y in sib if state[y] == 1)
                # smallest clade with the tip and >= 1 tip of the other state
                a = par
                while not any(state[y] == tv for y in tree.tips_of[a]):
                    a = tree.parent[a]
                sup = tree.support[a]
                near = min((tree.dist(x, y), y) for y in tree.tipidx if state[y] == tv)
                rows.append(dict(
                    tip=tree.name[x], tip_state=label_of[tree.name[x]], majority_clade_state=target,
                    clade_node=node, clade_tips=n, clade_majority_tips=k,
                    clade_stem_support=tree.support[node],
                    sister_tips=len(sib), sister_cpr=sib_cpr, sister_non=len(sib) - sib_cpr,
                    sister_members=';'.join(tree.name[y] for y in sib[:6]) + ('...' if len(sib) > 6 else ''),
                    mixed_clade_tips=len(tree.tips_of[a]), mixed_clade_support=sup,
                    nearest_other_tip=tree.name[near[1]], nearest_other_dist=near[0]))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ sequences
def read_fasta_dict(path):
    return {r.id: str(r.seq) for r in SeqIO.parse(path, 'fasta')}


def kmer_index():
    """136 canonical tetranucleotide classes (k and its reverse complement pooled)."""
    comp = str.maketrans('ACGT', 'TGCA')
    idx = {}
    classes = {}
    for n in range(256):
        k = ''.join('ACGT'[(n >> s) & 3] for s in (6, 4, 2, 0))
        rc = k.translate(comp)[::-1]
        c = min(k, rc)
        classes.setdefault(c, len(classes))
        idx[n] = classes[c]
    return np.array([idx[n] for n in range(256)]), len(classes)


KMAP, NKM = kmer_index()
LUT = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate('ACGT'):
    LUT[ord(ch)] = i
    LUT[ord(ch.lower())] = i


def tetra_counts(seq):
    a = LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    if len(a) < 4:
        return np.zeros(NKM)
    w = a[:-3].astype(np.int64) * 64 + a[1:-2] * 16 + a[2:-1] * 4 + a[3:]
    ok = (a[:-3] < 4) & (a[1:-2] < 4) & (a[2:-1] < 4) & (a[3:] < 4)
    return np.bincount(KMAP[w[ok]], minlength=NKM).astype(float)


def gc(seq):
    s = seq.upper()
    n = sum(s.count(c) for c in 'ACGT')
    return (s.count('G') + s.count('C')) / n if n else float('nan')


def pearson(a, b):
    a = a / a.sum()
    b = b / b.sum()
    return float(np.corrcoef(a, b)[0, 1])


class Genomes:
    """Lazy genome cache: sequence (single contig expected), tetra counts, GC."""

    def __init__(self, gtab):
        self.g = gtab.set_index('genome_id')
        self.seq = {}
        self.tc = {}

    def sequence(self, gid):
        if gid not in self.seq:
            recs = read_fasta_dict(self.g.loc[gid, 'genome_fasta'])
            contig = self.g.loc[gid, 'contig']
            self.seq[gid] = recs[contig] if contig in recs else ''.join(recs.values())
        return self.seq[gid]

    def counts(self, gid):
        if gid not in self.tc:
            self.tc[gid] = tetra_counts(self.sequence(gid))
        return self.tc[gid]


# ------------------------------------------------------------------ protein / element searches
def blastp_table(query_ids, db_ids, prot, workdir, tag, threads):
    qf = os.path.join(workdir, tag + '_query.faa')
    df = os.path.join(workdir, tag + '_db.faa')
    with open(qf, 'w') as f:
        for i in query_ids:
            f.write('>%s\n%s\n' % (i, prot[i]))
    with open(df, 'w') as f:
        for i in db_ids:
            f.write('>%s\n%s\n' % (i, prot[i]))
    run('makeblastdb -in %s -dbtype prot -out %s >/dev/null' % (df, df))
    out = os.path.join(workdir, tag + '.blastp.tsv')
    run('blastp -query %s -db %s -evalue 1e-3 -max_target_seqs 2000 -max_hsps 1 -num_threads %d '
        '-outfmt "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore" > %s'
        % (qf, df, threads, out))
    h = pd.read_csv(out, sep='\t', header=None,
                    names='q s pident alen qlen slen qs qe ss se evalue bits'.split())
    h['qcov'] = (h.qe - h.qs + 1) / h.qlen
    h['scov'] = (h.se - h.ss + 1) / h.slen
    return h


def element_blast(query_fa, db_fa, workdir, tag, threads):
    run('makeblastdb -in %s -dbtype nucl -out %s >/dev/null' % (db_fa, db_fa))
    out = os.path.join(workdir, tag + '.blastn.tsv')
    run('blastn -task blastn -query %s -db %s -evalue 1e-5 -dust no -num_threads %d -max_target_seqs 2000 '
        '-outfmt "6 qseqid sseqid pident length qstart qend sstart send bitscore" > %s'
        % (query_fa, db_fa, threads, out))
    h = pd.read_csv(out, sep='\t', header=None,
                    names='q s pident alen qs qe ss se bits'.split())
    return h


def union_bp(intervals):
    iv = sorted((min(a, b), max(a, b)) for a, b in intervals)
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


def best_element_hit(h, qlens):
    """Per query: subject with the largest union of covered query bp; identity = alignment-length weighted."""
    res = {}
    for q, g in h.groupby('q'):
        best = None
        for s, gg in g.groupby('s'):
            cov = union_bp(zip(gg.qs, gg.qe))
            ident = float(np.average(gg.pident, weights=gg.alen))
            if best is None or cov > best[1]:
                best = (s, cov, ident, int(gg.alen.sum()))
        res[q] = dict(best_element=best[0], aligned_query_bp=best[1], element_cov=best[1] / qlens[q],
                      element_nt_identity=best[2] / 100.0)
    return res


# ------------------------------------------------------------------ tRNA
def trnascan_windows(wins, workdir, tag):
    """wins: list of (name, seq). Returns DataFrame of tRNAs with window-relative 1-based coordinates + gene seq."""
    fa = os.path.join(workdir, tag + '_windows.fa')
    with open(fa, 'w') as f:
        for n, s in wins:
            f.write('>%s\n%s\n' % (n, s))
    out = os.path.join(workdir, tag + '_trnascan.txt')
    run('tRNAscan-SE -B -q -o %s %s' % (out, fa))
    seqs = dict(wins)
    rows = []
    with open(out) as f:
        for ln in f:
            p = ln.split()
            if len(p) < 6 or not p[2].isdigit():
                continue
            name, b, e, typ, cod = p[0], int(p[2]), int(p[3]), p[4], p[5]
            lo, hi = min(b, e), max(b, e)
            g = seqs[name][lo - 1:hi]
            if b > e:
                g = revcomp(g)
            rows.append(dict(window=name, begin=b, end=e, lo=lo, hi=hi, strand='+' if b < e else '-',
                             isotype=typ, anticodon=cod, label='tRNA-%s(%s)' % (typ, cod), gene=g))
    return pd.DataFrame(rows)


def revcomp(s):
    return s.translate(str.maketrans('ACGTacgtN', 'TGCAtgcaN'))[::-1]


def site_trna(gen, gid, contig_start, contig_end, label, workdir, tag):
    """tRNA gene (with the matching label if possible) nearest to either end of the record, +-2 kb windows."""
    seq = gen.sequence(gid)
    wins = []
    for nm, pos in (('s', contig_start), ('e', contig_end)):
        lo = max(1, pos - 2000)
        hi = min(len(seq), pos + 2000)
        wins.append(('%s_%s_%d' % (tag, nm, lo), seq[lo - 1:hi]))
    t = trnascan_windows(wins, workdir, tag)
    if t.empty:
        return None
    best = None
    for _, r in t.iterrows():
        off = int(r.window.rsplit('_', 1)[1])
        pos_s = contig_start if '_s_' in r.window else contig_end
        mid = off - 1 + (r.lo + r.hi) / 2
        d = abs(mid - pos_s)
        match = 0 if (label and r.label.lower() == str(label).split(' ')[0].lower()) else 1
        key = (match, d)
        if best is None or key < best[0]:
            best = (key, r)
    r = best[1]
    return dict(site_label=r.label, site_dist=best[0][1], gene=r.gene, strand=r.strand)


def aln_identity(a, b):
    if not a or not b:
        return float('nan')
    al = PairwiseAligner()
    al.mode = 'global'
    al.match_score, al.mismatch_score = 1, -1
    al.open_gap_score, al.extend_gap_score = -2, -2
    best = al.align(a, b)[0]
    m = sum(1 for x, y in zip(*[best[0], best[1]]) if x == y and x != '-')
    return m / max(len(a), len(b))


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--tree', default=SD + 'fig3_lsr_tree.rooted.nwk')
    ap.add_argument('--tips', default=SD + 'fig3_lsr_tree_tips.csv')
    ap.add_argument('--events', default=SD + 'fig3_lsr_events.tsv')
    ap.add_argument('--ir', default=SD + 'fig3_panel_e_inverted_repeat_elements.csv')
    ap.add_argument('--loot', default=SD + 'fig3_panel_c_ir_tip_annotations.csv')
    ap.add_argument('--proteins', default=REL + 'fig3_lsr_tree_2026-11-20/derep_all_seqs.fasta')
    ap.add_argument('--release', default=REL + 'complete_indels_2026-11-20/')
    ap.add_argument('--out', default='/groups/banfield/projects/multienv/findel/lsr_tree_host_transfer/2026-11-21/')
    ap.add_argument('--nperm', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--threads', type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    work = os.path.join(a.out, 'work')
    os.makedirs(work, exist_ok=True)
    log = []

    tips = pd.read_csv(a.tips)
    ev = pd.read_csv(a.events, sep='\t')
    ev = ev[~ev['sample'].map(is_excluded)]
    gt = pd.read_csv(a.release + 'genomes.tsv', sep='\t')
    gt = gt[~gt['sample'].map(is_excluded)]
    rec = pd.read_csv(a.release + 'complete_indels_ge500bp.tsv', sep='\t', low_memory=False).set_index('record_uid')
    prot = read_fasta_dict(a.proteins)
    fna = read_fasta_dict(a.release + 'complete_indels_ge500bp.fna')
    gen = Genomes(gt)
    tips = tips[tips.in_tree == 1]
    label_of = dict(zip(tips.tip, tips.host_group))

    # ---------------- A
    tree = Tree(a.tree, set(tips.tip))
    nm2i = {tree.name[i]: i for i in tree.tipidx}
    res_rows, clade_rows, nested_all = [], [], {}
    for variant, mixval in (('mixed=CPR', 1), ('mixed=non-CPR', 2)):
        state = {nm2i[t]: (1 if h == CPR else 2 if h == NON else mixval) for t, h in label_of.items()}
        obs, null, p = fitch_perm(tree, state, a.nperm, a.seed)
        res_rows.append(dict(variant=variant, tips=len(state), cpr_tips=sum(v == 1 for v in state.values()),
                             fitch_changes_observed=obs, null_mean=null.mean(), null_min=null.min(),
                             null_max=null.max(), permutations=a.nperm, p_le=p))
        for target, tv in (('CPR', 1), ('non-CPR', 2)):
            for node, n, k in host_clades(tree, state, tv):
                clade_rows.append(dict(variant=variant, clade_state=target, node=node, tips=n, majority_tips=k,
                                       frac=k / n, stem_support=tree.support[node],
                                       example_tips=';'.join(tree.name[x] for x in tree.tips_of[node][:4])))
        nested_all[variant] = nested_tips(tree, state, label_of)
        nested_all[variant].insert(0, 'variant', variant)
    pd.DataFrame(res_rows).to_csv(a.out + 'A1_parsimony.tsv', sep='\t', index=False)
    pd.DataFrame(clade_rows).to_csv(a.out + 'A2_host_clades.tsv', sep='\t', index=False)
    nest = pd.concat(nested_all.values())
    nest.to_csv(a.out + 'A3_nested_tips.tsv', sep='\t', index=False)
    primary = nested_all['mixed=non-CPR']
    nn = primary[primary.majority_clade_state == CPR].drop_duplicates('tip')
    nc = primary[primary.majority_clade_state == NON].drop_duplicates('tip')
    nested_non_tips = list(nn.tip)
    nested_cpr_tips = list(nc.tip)
    print('nested non-CPR tips', len(nested_non_tips), nested_non_tips)
    print('nested CPR tips', len(nested_cpr_tips), nested_cpr_tips)

    # ---------------- protein metadata
    ev['cls'] = ev.genome_id.map(gt.set_index('genome_id').tax_class)
    ev['taxonomy'] = ev.genome_id.map(gt.set_index('genome_id').taxonomy)
    evp = ev.set_index('protein')
    cpr_prot = list(ev[ev.host_group == CPR].protein)
    non_prot = list(ev[ev.host_group != CPR].protein)
    mixed_tips = list(tips[tips.host_group == MIX].tip)
    query_tips = sorted(set(nested_non_tips) | set(mixed_tips))
    # non-CPR member proteins of the tip clusters
    qprot = [p for p in non_prot if evp.loc[p, 'tip'] in query_tips]
    # proteins that are CPR members of nested non-CPR tips are not queries (they are CPR proteins)
    h = blastp_table(qprot, cpr_prot, prot, work, 'B1', a.threads)
    h = h[h.q != h.s]

    gt_i = gt.set_index('genome_id')
    n_cpr_by_sample = gt[gt.host_group == CPR].groupby('sample').size()

    # ---------------- element sequences
    def rec_seq(uid, side):
        if uid in fna:
            return fna[uid]
        return fna.get('%s|%s' % (uid, side))

    cpr_el = ev[ev.host_group == CPR].drop_duplicates(['record_uid', 'side'])
    dbfa = os.path.join(work, 'cpr_lsr_elements.fna')
    seen = 0
    with open(dbfa, 'w') as f:
        for _, r in cpr_el.iterrows():
            s = rec_seq(r.record_uid, r.side)
            if s:
                f.write('>%s|%s\n%s\n' % (r.record_uid, r.side, s))
                seen += 1
    log.append('CPR element sequences in the blastn database: %d of %d records' % (seen, len(cpr_el)))
    qel = ev[ev.protein.isin(qprot)].drop_duplicates(['record_uid', 'side'])
    qfa = os.path.join(work, 'B2_query.fna')
    qlens = {}
    with open(qfa, 'w') as f:
        for _, r in qel.iterrows():
            s = rec_seq(r.record_uid, r.side)
            if s:
                key = '%s|%s' % (r.record_uid, r.side)
                f.write('>%s\n%s\n' % (key, s))
                qlens[key] = len(s)
    eh = element_blast(qfa, dbfa, work, 'B2', a.threads)
    ebest = best_element_hit(eh, qlens) if len(eh) else {}

    ir = pd.read_csv(a.ir).drop_duplicates('record_uid').set_index('record_uid')
    loot = pd.read_csv(a.loot).drop_duplicates('protein').set_index('protein')

    # CPR mean tetra of a sample
    def sample_cpr_mean(sample):
        gids = list(gt[(gt['sample'] == sample) & (gt.host_group == CPR)].genome_id)
        if not gids:
            return None, 0
        v = np.zeros(NKM)
        for g in gids:
            c = gen.counts(g)
            v += c / c.sum()
        return v / len(gids), len(gids)

    def element_tetra_ctx(uid, side):
        s = rec_seq(uid, side)
        return s, tetra_counts(s) if s else None

    def genome_minus_element(gid, uid, side):
        c = gen.counts(gid).copy()
        r = rec.loc[uid]
        if r['type'] == 'DEL' or (r['type'] == 'REP' and side == 'removed'):
            s = gen.sequence(gid)[int(r.start) - 1:int(r.end)]
            c = c - tetra_counts(s)
        return c

    # clade membership: maximal CPR-majority clade of each nested tip (mixed = non-CPR)
    clade_of = {}
    for t, r in nn.set_index('tip').iterrows():
        clade_of[t] = int(r.clade_node)

    rows = []
    for p in qprot:
        e = evp.loc[p]
        tip = e.tip
        hh = h[h.q == p].sort_values('bits', ascending=False)
        row = dict(tip=tip, tip_state=label_of.get(tip), protein=p, record_uid=e.record_uid, side=e.side,
                   genome_id=e.genome_id, sample=e['sample'], habitat=e.habitat, taxonomy=e.taxonomy,
                   phylum=e.phylum, rec_type=e.type, element_bp=e.event_bp, tRNA=e.tRNA)
        if len(hh):
            b = hh.iloc[0]
            be = evp.loc[b.s]
            row.update(best_cpr_protein=b.s, aa_identity=b.pident / 100, qcov=b.qcov, scov=b.scov,
                       hit_genome=be.genome_id, hit_class=be.cls, hit_sample=be['sample'], hit_habitat=be.habitat,
                       hit_record=be.record_uid, hit_side=be.side, hit_tRNA=be.tRNA)
            for lvl, col in (('same_sample', 'sample'), ('same_habitat', 'habitat')):
                sub = hh[hh.s.map(lambda x: evp.loc[x, col]) == e[col]]
                if len(sub):
                    s0 = sub.iloc[0]
                    row.update({lvl + '_hit': s0.s, lvl + '_aa_identity': s0.pident / 100, lvl + '_qcov': s0.qcov,
                                lvl + '_class': evp.loc[s0.s, 'cls']})
        row['cpr_genomes_in_sample'] = int(n_cpr_by_sample.get(e['sample'], 0))
        # element level
        key = '%s|%s' % (e.record_uid, e.side)
        row.update(ebest.get(key, {}))
        # composition
        s, ec = element_tetra_ctx(e.record_uid, e.side)
        if s:
            row['gc_element'] = gc(s)
            row['gc_host_genome'] = gc(gen.sequence(e.genome_id))
            row['tetra_r_host'] = pearson(ec, genome_minus_element(e.genome_id, e.record_uid, e.side))
            if 'best_element' in row:
                be_uid, be_side = row['best_element'].rsplit('|', 1)
            else:
                be_uid, be_side = (row.get('hit_record'), row.get('hit_side'))
            if be_uid:
                hg = ev[(ev.record_uid == be_uid)].genome_id.iloc[0]
                row['gc_best_cpr_genome'] = gc(gen.sequence(hg))
                row['tetra_r_best_cpr_genome'] = pearson(ec, genome_minus_element(hg, be_uid, be_side))
                row['best_cpr_genome_for_composition'] = hg
            mean_v, ng = sample_cpr_mean(e['sample'])
            if mean_v is not None:
                row['tetra_r_sample_cpr_mean'] = pearson(ec, mean_v)
        # structure flags
        if e.record_uid in ir.index:
            row['two_inverted_repeats'] = int(ir.loc[e.record_uid, 'two_inverted_repeats'])
        if p in loot.index:
            row['loot_in_element'] = int(loot.loc[p, 'loot_in_element'])
        row['af'] = rec.loc[e.record_uid, 'af']
        # tRNA site
        r0 = rec.loc[e.record_uid]
        try:
            q_site = site_trna(gen, e.genome_id, int(r0.start), int(r0.end), e.tRNA, work, 'q_%s' % p)
            row['site_trna_query'] = q_site['site_label'] if q_site else None
            if row.get('hit_record'):
                h0 = rec.loc[row['hit_record']]
                h_site = site_trna(gen, row['hit_genome'], int(h0.start), int(h0.end), row['hit_tRNA'], work,
                                   'h_%s' % p)
                row['site_trna_hit'] = h_site['site_label'] if h_site else None
                if q_site and h_site:
                    row['same_trna_label'] = int(q_site['site_label'] == h_site['site_label'])
                    row['same_isotype'] = int(q_site['site_label'].split('(')[0] == h_site['site_label'].split('(')[0])
                    row['trna_last40_identity'] = aln_identity(q_site['gene'][-40:], h_site['gene'][-40:])
        except Exception as ex:  # tRNAscan-SE failure is recorded, not hidden
            row['trna_error'] = str(ex)[:120]
        # same clade CPR LSR carriers
        node = clade_of.get(tip)
        if node is not None:
            ctips = {tree.name[x] for x in tree.tips_of[node]}
            carriers = ev[(ev.tip.isin(ctips)) & (ev.host_group == CPR)]
            row['clade_cpr_genomes'] = carriers.genome_id.nunique()
            row['clade_cpr_genomes_same_sample'] = carriers[carriers['sample'] == e['sample']].genome_id.nunique()
        rows.append(row)
        print('done', p, file=sys.stderr)
    B = pd.DataFrame(rows)
    B.to_csv(a.out + 'B_protein_level.tsv', sep='\t', index=False)

    # per tip summary: protein with the highest CPR identity
    Bs = B.sort_values('aa_identity', ascending=False).drop_duplicates('tip')
    Bs.to_csv(a.out + 'B_per_tip.tsv', sep='\t', index=False)

    # ---------------- C
    cq = [p for p in cpr_prot if evp.loc[p, 'tip'] in nested_cpr_tips]
    if cq:
        hc = blastp_table(cq, non_prot, prot, work, 'C', a.threads)
        hc = hc[hc.q != hc.s].sort_values('bits', ascending=False)
        crow = []
        for p in cq:
            e = evp.loc[p]
            x = hc[hc.q == p]
            r = dict(tip=e.tip, protein=p, genome_id=e.genome_id, sample=e['sample'], habitat=e.habitat,
                     taxonomy=e.taxonomy, cpr_genomes_in_sample=int(n_cpr_by_sample.get(e['sample'], 0)))
            if len(x):
                b = x.iloc[0]
                be = evp.loc[b.s]
                r.update(best_non_cpr_protein=b.s, aa_identity=b.pident / 100, qcov=b.qcov,
                         hit_genome=be.genome_id, hit_phylum=be.phylum, hit_class=be.cls, hit_sample=be['sample'],
                         hit_habitat=be.habitat)
                xs = x[x.s.map(lambda s: evp.loc[s, 'sample']) == e['sample']]
                if len(xs):
                    r.update(same_sample_hit=xs.iloc[0].s, same_sample_aa_identity=xs.iloc[0].pident / 100)
            crow.append(r)
        pd.DataFrame(crow).to_csv(a.out + 'C_nested_cpr_tips.tsv', sep='\t', index=False)
    else:
        log.append('C: no nested CPR tips')
    open(a.out + 'run_notes.txt', 'w').write('\n'.join(log) + '\n')
    print('\n'.join(log))


if __name__ == '__main__':
    main()
