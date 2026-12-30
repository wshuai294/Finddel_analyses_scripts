#!/usr/bin/env python
"""Step 2b Q5: near-identical recombinases in different host families, from EXISTING trees only (no new tree).

Usage: python transfer_tree_incongruence.py <CAT dir> <max patristic distance, default 0.10>
Trees: CUR/recombinase_tree/cpr_all/lsr_iqtree.treefile (IQ-TREE, 'b_<genome>_<record>' batch tips + 'cur_*' curated tips; tip
metadata lsr_sites.tsv) and RUN/IE_recombinase_tree/serine_recombinase.nwk + RUN/CPR_edge_tree/serine_recombinase.nwk (FastTree,
tips '<genome>|<record>|<side>'). Host lineage of a batch tip = GTDB classification of its genome (manifest); curated tips carry
their group (Saccharibacteria PB / B). Patristic distance (substitutions per site on the tree) between two tips of DIFFERENT
genomes; the pair is listed when the distance <= the cutoff and the hosts differ at family level (or, for curated tips, in
host_class). Output: CAT/transfer/tree_incongruence.tsv (all pairs <= cutoff, both same- and different-family, so the
fraction is computable) and tree_incongruence_summary.txt.
"""
import csv
import re
import sys
from collections import defaultdict
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import normalize_id

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
CUT = float(sys.argv[2]) if len(sys.argv) > 2 else 0.10
F = '/groups/banfield/projects/multienv/findel/'
RUN = F + 'batch/runs/2026-11-05_a2a5675/'
CUR = F + 'curated_cpr/summary/2026-11-06_50c1fe7/'


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def parse_newick(s):
    """returns (children, parent, blen, name) arrays; support values in internal labels are ignored."""
    s = s.strip().rstrip(';')
    children, parent, blen, name = [], [], [], []
    def new(p):
        children.append([]); parent.append(p); blen.append(0.0); name.append('')
        if p is not None:
            children[p].append(len(children) - 1)
        return len(children) - 1
    root = new(None)
    cur = root
    i = 0
    tok = re.compile(r"[^(),:;]+")
    while i < len(s):
        c = s[i]
        if c == '(':
            cur = new(cur)
            i += 1
        elif c == ',':
            cur = parent[cur]
            cur = new(cur)
            i += 1
        elif c == ')':
            cur = parent[cur]
            i += 1
            m = tok.match(s, i)
            if m and s[i] != ':':
                i = m.end()      # internal label (support): ignored
        elif c == ':':
            m = tok.match(s, i + 1)
            blen[cur] = float(m.group())
            i = m.end()
        else:
            m = tok.match(s, i)
            name[cur] = m.group().strip("'")
            i = m.end()
    return children, parent, blen, name


def dist_matrix(children, parent, blen, name):
    tips = [i for i in range(len(children)) if not children[i]]
    depth = {}
    def d(i):
        t = 0.0
        while parent[i] is not None:
            t += blen[i]
            i = parent[i]
        return t
    anc = {}
    for t in tips:
        path, x, dd = [], t, 0.0
        while x is not None:
            path.append((x, dd))
            dd += blen[x]
            x = parent[x]
        anc[t] = dict(path)
    out = {}
    for a in range(len(tips)):
        for b in range(a + 1, len(tips)):
            ta, tb = tips[a], tips[b]
            # LCA = first node of tb's path that is in anc[ta]
            x, db = tb, 0.0
            while x not in anc[ta]:
                db += blen[x]
                x = parent[x]
            out[(name[ta], name[tb])] = anc[ta][x] + db
    return [name[t] for t in tips], out


def main():
    man = {x['genome_id']: x for x in read_tsv(F + 'batch/CPR/manifest.tsv')}
    cat = read_tsv(CAT + 'catalogue.tsv')
    rec_el = {(r['genome_id'], normalize_id(r['id'])): r['element_id'] for r in cat}

    def host(tip, meta):
        m = re.match(r'^b_(.+?_[CL])_(findd?el_.+)$', tip)
        if m:
            g, rid = m.group(1), normalize_id(m.group(2))
            rid = re.sub(r'_a\d+$', '', rid)
            cl = man.get(g, {}).get('classification', '')
            t = dict(x.split('__', 1) for x in cl.split(';') if '__' in x)
            return g, t.get('c', ''), t.get('o', ''), t.get('f', ''), t.get('g', ''), rec_el.get((g, rid), '')
        m = re.match(r'^(.+?_[CL])\|(findd?el_[A-Z]+_\d+)(_a\d+)?(\|(start|end))?$', tip)
        if m:
            g, rid = m.group(1), normalize_id(m.group(2))
            cl = man.get(g, {}).get('classification', '')
            t = dict(x.split('__', 1) for x in cl.split(';') if '__' in x)
            return g, t.get('c', ''), t.get('o', ''), t.get('f', ''), t.get('g', ''), rec_el.get((g, rid), '')
        meta_row = meta.get(tip, {})
        return tip, 'Saccharimonadia', 'Saccharimonadales', meta_row.get('lineage', 'curated'), '', ''

    meta = {r['id']: r for r in read_tsv(CUR + 'recombinase_tree/cpr_all/lsr_sites.tsv')}
    trees = [('CUR_lsr_iqtree', CUR + 'recombinase_tree/cpr_all/lsr_iqtree.treefile'),
             ('RUN_IE_serine_fasttree', RUN + 'IE_recombinase_tree/serine_recombinase.nwk'),
             ('RUN_edge_serine_fasttree', RUN + 'CPR_edge_tree/serine_recombinase.nwk')]
    cols = ['tree', 'tip_A', 'tip_B', 'patristic_dist', 'genome_A', 'genome_B', 'class_A', 'class_B', 'order_A', 'order_B',
            'family_A', 'family_B', 'genus_A', 'genus_B', 'element_A', 'element_B', 'lowest_shared_rank']
    rows = []
    summ = []
    for tname, tp in trees:
        ch, pa, bl, nm = parse_newick(open(tp).read())
        tips, dm = dist_matrix(ch, pa, bl, nm)
        n_pairs = n_close = n_close_diff_fam = 0
        for (a, b), d in dm.items():
            n_pairs += 1
            if d > CUT:
                continue
            ha, hb = host(a, meta), host(b, meta)
            if ha[0] == hb[0]:
                continue
            n_close += 1
            if ha[3] != hb[3] or not ha[3]:
                lvl = 'class' if ha[1] != hb[1] else 'order' if ha[2] != hb[2] else 'family'
                if ha[3] == hb[3]:
                    lvl = 'unresolved'
            else:
                lvl = 'same_family' if ha[4] != hb[4] or not ha[4] else 'same_genus'
            if lvl in ('class', 'order', 'family'):
                n_close_diff_fam += 1
            rows.append([tname, a, b, '%.4f' % d, ha[0], hb[0], ha[1], hb[1], ha[2], hb[2], ha[3], hb[3], ha[4], hb[4], ha[5], hb[5], lvl])
        summ.append('%s: %d tips, %d tip pairs; pairs of different genomes with patristic distance <= %.2f: %d, of which different host family: %d'
                    % (tname, len(tips), n_pairs, CUT, n_close, n_close_diff_fam))
    rows.sort(key=lambda r: (r[0], float(r[3])))
    with open(T + 'tree_incongruence.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for r in rows:
            w.write('\t'.join(str(x) for x in r) + '\n')
    open(T + 'tree_incongruence_summary.txt', 'w').write('\n'.join(summ) + '\n')
    print('\n'.join(summ))


main()
