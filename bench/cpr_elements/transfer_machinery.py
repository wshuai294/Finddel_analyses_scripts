#!/usr/bin/env python
"""Step 2b Q1: transfer machinery per catalogue element -> CAT/transfer/machinery.tsv (+ machinery_genes.tsv).

Usage: python transfer_machinery.py <CAT dir>
Evidence (all existing or reproducible tables):
  (a) Pfam 36 (GA cut-offs) on pyrodigal -p meta proteins of the representative sequence of EVERY element
      (CAT/transfer/machinery_work/pfam.domtbl, elements.faa; made by the commands in transfer/README.md);
  (b) for elements >= 5 kb: the satellite screen of the same day (F/satellites/2026-11-09: calls.tsv counters,
      proteins.tsv products from bakta, hmm/pfam36.domtbl), joined to the catalogue records by (genome_id, sv_id, pos);
  (c) the catalogue's own record-level columns (n_t4ss, n_relaxase, has_orit, n_integrase, n_transposase).
Class rule (one class per element; "encodes", not "transfers by"):
  conjugation_module_complete : T4CP (VirD4/TraG/TraD) AND (VirB4/TraC OR >= 3 T4SS genes) AND (relaxase OR oriT)
  conjugation_T4SS_plus_relaxase_like : as complete but the only relaxase is Pfam Replic_Relax (PF13814)
  conjugation_partial         : >= 1 T4SS / T4CP / relaxase gene but not complete
  phage_like_packaging        : large terminase AND (capsid OR portal OR tail)
  terminase_no_virion_gene    : large terminase (or small terminase) without capsid / portal / tail
  integration_excision_only   : serine / tyrosine integrase (+- excisionase) and no module above
  transposase_only            : transposase (DDE / IS) and no integrase, no module above
  self_transfer_absent        : none of the above genes
A second column (mobility_core) names the integration / transposition machinery regardless of the class.
"""
import csv
import re
import sys
from collections import defaultdict

CAT = sys.argv[1].rstrip('/') + '/'
T = CAT + 'transfer/'
SAT = '/groups/banfield/projects/multienv/findel/satellites/2026-11-09/'

SER = {'PF00239', 'PF07508', 'PF13408'}
TYR = {'PF00589', 'PF02899', 'PF13495'}
XIS = {'PF06806', 'PF07825', 'PF18897', 'PF09035'}
T4SS = {'PF18895', 'PF04956', 'PF11130', 'PF02534', 'PF12696', 'PF10412', 'PF19044'}
T4CP = {'PF02534', 'PF12696', 'PF10412', 'PF19044'}
VIRB4 = {'PF11130'}
RELAX = {'PF03432', 'PF01076', 'PF03389', 'PF08751', 'PF05713'}
RELAXLIKE = {'PF13814'}   # Replic_Relax (replication-relaxation): relaxase-like, kept apart from true MOB relaxases
TERL = {'PF03237', 'PF17289', 'PF03354', 'PF04466', 'PF05876', 'PF20454', 'PF06056', 'PF05119', 'PF11053'}
TERS = {'PF03592'}
TNP = {'PF00665', 'PF13683', 'PF13333', 'PF01609', 'PF12762', 'PF13610', 'PF13546', 'PF04693', 'PF01548', 'PF00872',
       'PF02371', 'PF12760', 'PF13358', 'PF13808', 'PF13612', 'PF13359', 'PF03050', 'PF13817', 'PF01610', 'PF10551',
       'PF01527', 'PF01797', 'PF13022', 'PF01710', 'PF13542', 'PF13007'}
COMP = {'PF03772', 'PF02481', 'PF01478'}

PROD = {
    'xis': re.compile(r'excisionase|\bXis\b|recombination directionality', re.I),
    't4cp': re.compile(r'(?-i:\bVirD4|\bTraD\b|\bTraG\b)|type IV (secretion )?(system )?coupling|T4CP', re.I),
    'virb4': re.compile(r'(?-i:\bVirB4|\bTraC\b)|VirB4 component', re.I),
    't4ss': re.compile(r'type IV secretion|T4SS|(?-i:\bVirB\d|\bTrb[A-Z]\b|\bTra[A-Z]\b)|conjugal transfer|conjugative transfer', re.I),
    'relax': re.compile(r'relaxase|(?-i:\bMob[ABCLP]\b|\bTraI\b|\bMOB[A-Z]\b)', re.I),
    'terl': re.compile(r'terminase.*large|large.*terminase|terminase.*(ATPase|nuclease)|TerL', re.I),
    'ters': re.compile(r'terminase.*small|small.*terminase|TerS', re.I),
    'portal': re.compile(r'portal', re.I),
    'capsid': re.compile(r'capsid|major head|prohead|scaffolding', re.I),
    'tail': re.compile(r'phage tail|tail (tube|sheath|fib|protein|tape)|tape measure|baseplate|virion', re.I),
    'tnp': re.compile(r'transposase|insertion sequence|\bIS\d+', re.I),
    'ser': re.compile(r'serine recombinase|resolvase|recombinase family|large serine|serine integrase', re.I),
    'tyr': re.compile(r'tyrosine recombinase|site-specific recombinase|XerC|XerD|phage integrase|integrase', re.I),
}


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def load_domtbl(p, protein_col_transform=lambda x: x):
    """protein -> list of (acc, evalue-free) ; also returns lengths."""
    d = defaultdict(set)
    for l in open(p):
        if l[0] == '#':
            continue
        f = l.split(None, 22)
        d[protein_col_transform(f[0])].add(f[4].split('.')[0])
    return d


def main():
    els = read_tsv(CAT + 'elements.tsv')
    cat = read_tsv(CAT + 'catalogue.tsv')
    names = {l.split('\t')[0]: l.split('\t')[1] for l in open(T + 'machinery_work/pfam_names.tsv')}
    # (a) representative proteins
    prot_pf = load_domtbl(T + 'machinery_work/pfam.domtbl')
    plen, ppos = {}, {}
    cur = None
    for l in open(T + 'machinery_work/elements.faa'):
        if l[0] == '>':
            f = l[1:].split(' # ')
            cur = f[0]
            ppos[cur] = (int(f[1]), int(f[2]), f[3].strip())
            plen[cur] = 0
        else:
            plen[cur] += len(l.strip().rstrip('*'))
    rep_prots = defaultdict(list)
    for p in plen:
        rep_prots[p.rsplit('_', 1)[0]].append(p)
    for k in rep_prots:
        rep_prots[k].sort(key=lambda p: int(p.rsplit('_', 1)[1]))
    # (b) satellite screen
    calls = read_tsv(SAT + 'calls.tsv')
    key2e = {}
    for c in calls:
        key2e[(c['genome_id'], c['sv_id'], c['pos'])] = c
    sat_pf = load_domtbl(SAT + 'hmm/pfam36.domtbl')
    sat_prod = defaultdict(list)
    for r in read_tsv(SAT + 'elements/proteins.tsv'):
        sat_prod[r['element']].append(r)
    # element -> satellite element ids
    elem_sat = defaultdict(list)
    elem_recs = defaultdict(list)
    for r in cat:
        elem_recs[r['element_id']].append(r)
        k1 = (r['genome_id'], r['id'], r['pos'])
        k2 = (r['genome_id'], '%s_%s' % (r['genome_id'], r['sample']) if False else r['id'], r['pos'])
        c = key2e.get(k1)
        if c is None:
            # curated sv ids are <genome>_<sample>_<id>
            c = key2e.get((r['genome_id'], '%s_%s_%s' % (r['genome_id'], r['sample'], r['id']), r['pos']))
        if c is not None:
            elem_sat[r['element_id']].append(c)
    out, genes = [], []
    for e in els:
        eid = e['element_id']
        length = int(e['length'])
        recs = elem_recs[eid]
        feats = defaultdict(list)       # category -> list of evidence strings
        def add(cat_, ev):
            if ev not in feats[cat_]:
                feats[cat_].append(ev)
        # --- (a) rep Pfam
        plist = rep_prots.get(eid, [])
        lsr_idx = []
        for i, p in enumerate(plist):
            accs = prot_pf.get(p, set())
            s, en, strand = ppos[p]
            for acc in accs:
                nm = names.get(acc, acc)
                for cat_, S in (('ser', SER), ('tyr', TYR), ('xis', XIS), ('t4ss', T4SS), ('t4cp', T4CP), ('virb4', VIRB4),
                                ('relax', RELAX), ('relaxlike', RELAXLIKE), ('terl', TERL), ('ters', TERS), ('tnp', TNP), ('comp', COMP)):
                    if acc in S:
                        add(cat_, 'pfam:%s(%s)@%d-%d' % (nm, acc, s, en))
                        genes.append((eid, 'rep_pyrodigal', p, s, en, strand, acc, nm, cat_))
            if accs & SER:
                lsr_idx.append(i)
        # small ORF next to an LSR (<= 130 aa, within 2 genes) as a structural proxy of an excisionase / RDF
        small_adj = 0
        for i in lsr_idx:
            for j in range(max(0, i - 2), min(len(plist), i + 3)):
                if j != i and plen[plist[j]] <= 130:
                    small_adj += 1
        # LSR position: within 1.5 kb of an element end?
        lsr_edge = ''
        for i in lsr_idx:
            s, en, _ = ppos[plist[i]]
            if s <= 1500:
                lsr_edge = 'start'
            elif en >= length - 1500:
                lsr_edge = 'end' if not lsr_edge else lsr_edge + '+end'
        # --- (b) satellite elements >= 5 kb
        sat_notes = []
        n_virus_hall = 0
        for c in elem_sat.get(eid, []):
            se = c['element']
            for r in sat_prod.get(se, []):
                prod = r['product']
                for cat_, rx in PROD.items():
                    if rx.search(prod):
                        add(cat_, 'product:%s' % prod[:50])
                        genes.append((eid, 'satellite_bakta', r['protein'], r['start'], r['end'], r['strand'], '', prod[:80], cat_))
            for p in sat_prod.get(se, []):
                for acc in sat_pf.get(p['protein'], set()):
                    for cat_, S in (('ser', SER), ('tyr', TYR), ('xis', XIS), ('t4ss', T4SS), ('t4cp', T4CP), ('virb4', VIRB4),
                                    ('relax', RELAX), ('relaxlike', RELAXLIKE), ('terl', TERL), ('ters', TERS), ('tnp', TNP), ('comp', COMP)):
                        if acc in S:
                            add(cat_, 'pfam:%s(%s)@sat' % (names.get(acc, acc), acc))
            if c['element_terL'] not in ('', '0'):
                add('terl', 'satellite_profile:terL x%s' % c['element_terL'])
            if c['element_capsid'] not in ('', '0'):
                add('capsid', 'satellite_profile:capsid x%s' % c['element_capsid'])
            if c['element_virion_forbidden'] not in ('', '0'):
                add('tail', 'satellite_profile:virion_forbidden x%s' % c['element_virion_forbidden'])
            if c['element_t4ss'] not in ('', '0'):
                add('t4ss', 'satellite_profile:t4ss x%s' % c['element_t4ss'])
            if c['element_relaxase'] not in ('', '0'):
                add('relax', 'satellite_profile:relaxase x%s' % c['element_relaxase'])
            for mg in c['marker_genes'].split(';'):
                if ':' in mg:
                    tag = mg.split(':')[1]
                    if tag == 'terL':
                        add('terl', 'satellite_marker:terL')
                    elif tag == 'terS':
                        add('ters', 'satellite_marker:terS')
                    elif tag in ('capsid', 'portal'):
                        add(tag if tag in PROD else 'capsid', 'satellite_marker:%s' % tag)
                    elif tag == 'int_ser':
                        add('ser', 'satellite_marker:int_ser')
                    elif tag in ('int_tyr', 'int_y'):
                        add('tyr', 'satellite_marker:%s' % tag)
        # --- (c) catalogue record columns
        def maxcol(c):
            v = [int(r[c]) for r in recs if r.get(c, '') not in ('', 'NA')]
            return max(v) if v else None
        cn = {c: maxcol(c) for c in ('n_t4ss', 'n_relaxase', 'n_integrase', 'n_transposase')}
        orit = max([int(r['has_orit'] or 0) for r in recs] or [0])
        if cn['n_t4ss']:
            add('t4ss', 'catalogue:n_t4ss=%d' % cn['n_t4ss'])
        if cn['n_relaxase']:
            add('relax', 'catalogue:n_relaxase=%d' % cn['n_relaxase'])
        if orit:
            add('orit', 'catalogue:has_orit')
        if cn['n_transposase']:
            add('tnp', 'catalogue:n_transposase=%d' % cn['n_transposase'])
        # existing batch annotation: gn_n_virus_hallmarks, conjscan
        annotated = any(r['annotated_by'] not in ('', 'none') for r in recs)
        n = {k: len(v) for k, v in feats.items()}
        has = lambda k: n.get(k, 0) > 0
        n_t4ss_genes = len([x for x in feats.get('t4ss', []) if not x.startswith('catalogue')]) or (cn['n_t4ss'] or 0)
        mpf = has('t4cp') and (has('virb4') or n_t4ss_genes >= 3)
        conj_complete = mpf and (has('relax') or has('orit'))
        conj_like = mpf and has('relaxlike')
        conj_partial = (has('t4ss') or has('t4cp') or has('relax') or has('relaxlike') or has('orit'))
        phage_full = has('terl') and (has('capsid') or has('portal') or has('tail'))
        if conj_complete:
            cls = 'conjugation_module_complete'
        elif conj_like:
            cls = 'conjugation_T4SS_plus_relaxase_like'
        elif phage_full:
            cls = 'phage_like_packaging'
        elif conj_partial:
            cls = 'conjugation_partial'
        elif has('terl') or has('ters'):
            cls = 'terminase_no_virion_gene'
        elif has('ser') or has('tyr') or (cn['n_integrase'] or 0) > 0:
            cls = 'integration_excision_only'
        elif has('tnp'):
            cls = 'transposase_only'
        else:
            cls = 'self_transfer_absent'
        core = []
        if has('ser'):
            core.append('LSR')
        if has('tyr'):
            core.append('tyrosine_integrase')
        if has('xis'):
            core.append('excisionase_domain')
        if small_adj:
            core.append('small_ORF_adjacent_to_LSR')
        if has('tnp'):
            core.append('transposase')
        if not core and (cn['n_integrase'] or 0) > 0:
            core.append('integrase_by_bakta_only')
        justify = []
        for k in ('t4cp', 'virb4', 't4ss', 'relax', 'relaxlike', 'orit', 'terl', 'ters', 'capsid', 'portal', 'tail', 'ser', 'tyr', 'xis', 'tnp', 'comp'):
            if feats.get(k):
                justify.append('%s:%s' % (k, '|'.join(feats[k][:3])))
        out.append(dict(
            element_id=eid, length=length, size_class='>=5kb' if length >= 5000 else '1-5kb', n_records=e['n_records'],
            n_genomes=e['n_genomes'], sv_class=e['sv_class'], annotated_catalogue=int(annotated),
            satellite_rows=len(elem_sat.get(eid, [])), lsr=int(has('ser')), lsr_edge=lsr_edge, tyr_integrase=int(has('tyr')),
            excisionase_domain=int(has('xis')), small_orf_adjacent_to_lsr=int(small_adj > 0), t4ss_evidence=n.get('t4ss', 0),
            t4cp=int(has('t4cp')), virb4=int(has('virb4')), relaxase=int(has('relax')), relaxase_like=int(has('relaxlike')), orit=orit, terminase_large=int(has('terl')),
            terminase_small=int(has('ters')), capsid_or_portal=int(has('capsid') or has('portal')), tail_or_virion=int(has('tail')),
            transposase=int(has('tnp')), competence_like_domain=int(has('comp')), mobility_core=';'.join(core) or 'none',
            transfer_class=cls, genes=' ## '.join(justify)))
    cols = list(out[0].keys())
    with open(T + 'machinery.tsv', 'w') as w:
        w.write('\t'.join(cols) + '\n')
        for o in out:
            w.write('\t'.join(str(o[c]) for c in cols) + '\n')
    with open(T + 'machinery_genes.tsv', 'w') as w:
        w.write('element_id\tsource\tprotein\tstart\tend\tstrand\tpfam\tproduct_or_name\tcategory\n')
        for g in genes:
            w.write('\t'.join(str(x) for x in g) + '\n')
    from collections import Counter
    for sc in ('>=5kb', '1-5kb'):
        c = Counter(o['transfer_class'] for o in out if o['size_class'] == sc)
        print(sc, sum(c.values()), dict(c))
        c = Counter(o['mobility_core'] for o in out if o['size_class'] == sc)
        print('  core', dict(c.most_common(8)))


main()
