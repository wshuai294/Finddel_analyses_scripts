#!/usr/bin/env python
"""Repeat annotation of the 24 kb reference window around susan2_1189_C INS_1_a2 / INS_2_a3 (g00001 tandem array).

(1) self-alignment of the window (minimap2 -x asm20 -X, hits >= 200 bp and >= 90 % identity) -> repeat boxes, families =
    connected components of overlapping hit intervals;
(2) 1 kb windows, step 250 bp, mapped (minimap2 -x asm5) to the genome FASTA and to the whole susan2 scaffold assembly; a
    copy = a hit covering >= 80 % of the window at >= 95 % identity that does not overlap the window's own position;
    a bin is 'unique' when it has no other copy and lies in no self-alignment box.
Outputs <out>/omnitrophota_giant1189_repeats_source_data_{boxes,bins}.csv. Window coordinates are 0-based from the window start.
    /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omnitrophota_giant1189_repeats_data.py --out-dir <dir> --work <dir>
"""
import argparse, csv, os, subprocess
GEN = '/groups/banfield/projects/multienv/findel/batch/mine/genomes/susan2_1189_C/susan2_1189_C.fa'
ASM = '/groups/banfield/projects/environmental/coronamine/2024/assembly.d/CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_HighMem/CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_scaffold.fa'
CONTIG = 'CoronaMine_BoilerAditFilter_2500nm_15_12_2024_PB_1189_C'
WS, WE = 13487, 37653
MM2 = '/home/shuaiw/miniconda3/envs/finddel/bin/minimap2'
SAM = '/home/shuaiw/miniconda3/envs/finddel/bin/samtools'


def paf(args):
    out = subprocess.run(args, capture_output=True, text=True, check=True).stdout
    return [l.split('\t') for l in out.splitlines()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--work', required=True)
    ap.add_argument('--threads', type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    win = os.path.join(a.work, 'win.fa')
    seq = subprocess.run([SAM, 'faidx', GEN, '%s:%d-%d' % (CONTIG, WS, WE)], capture_output=True, text=True, check=True).stdout
    open(win, 'w').write('>win\n' + ''.join(seq.split('\n')[1:]) + '\n')
    s = ''.join(seq.split('\n')[1:])
    # (1) self hits
    hits = []
    for f in paf([MM2, '-c', '-x', 'asm20', '-X', '-N', '500', '-p', '0.05', '-t', str(a.threads), win, win]):
        ql = int(f[3]) - int(f[2])
        idt = int(f[9]) / int(f[10])
        if int(f[10]) >= 200 and idt >= 0.90:
            hits.append((int(f[2]), int(f[3]), int(f[7]), int(f[8]), idt, int(f[10])))
    ivs = []
    for q0, q1, t0, t1, idt, bl in hits:
        ivs += [(q0, q1, idt), (t0, t1, idt)]
    ivs.sort()
    comps = []  # merge overlapping intervals into boxes
    for s0, e0, idt in ivs:
        if comps and s0 <= comps[-1][1]:
            comps[-1][1] = max(comps[-1][1], e0)
            comps[-1][2].append(idt)
        else:
            comps.append([s0, e0, [idt]])
    # families: connected components of boxes joined by a hit
    par = list(range(len(comps)))

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i
    def box_of(x):
        for i, c in enumerate(comps):
            if c[0] <= x < c[1]:
                return i
    for q0, q1, t0, t1, idt, bl in hits:
        par[find(box_of(q0))] = find(box_of(t0))
    fam = {}
    rows = []
    for i, c in enumerate(comps):
        r = find(i)
        fam.setdefault(r, 'R%d' % (len(fam) + 1))
        rows.append(dict(box=i + 1, family=fam[r], start=c[0], end=c[1], length=c[1] - c[0], identity_mean=round(sum(c[2]) / len(c[2]), 4),
                         identity_min=round(min(c[2]), 4), genome_start=WS + c[0], genome_end=WS + c[1] - 1, kind='self_alignment'))
    # (2) 1 kb bins
    bins = []
    for st in range(0, len(s) - 999, 250):
        bins.append((st, st + 1000))
    qf = os.path.join(a.work, 'bins.fa')
    with open(qf, 'w') as f:
        for st, en in bins:
            f.write('>b%d\n%s\n' % (st, s[st:en]))
    res = {}
    for name, ref in (('genome', GEN), ('assembly', ASM)):
        for h in paf([MM2, '-c', '-x', 'asm5', '-N', '50', '-p', '0.5', '-t', str(a.threads), ref, qf]):
            st = int(h[0][1:])
            ql = int(h[1])
            cov = (int(h[3]) - int(h[2])) / ql
            idt = int(h[9]) / max(1, int(h[10]))
            if cov < 0.8 or idt < 0.95:
                continue
            own = h[5] == CONTIG and int(h[7]) < WS - 1 + st + 1000 + 100 and int(h[8]) > WS - 1 + st - 100
            if own:
                continue
            res.setdefault((name, st), []).append((h[5], int(h[7]), int(h[8]), round(idt, 4)))
    brow = []
    for st, en in bins:
        in_self = any(c[0] < en and c[1] > st for c in comps)
        g = res.get(('genome', st), [])
        asm = [x for x in res.get(('assembly', st), []) if x[0] != CONTIG]
        brow.append(dict(start=st, end=en, in_self_alignment_box=int(in_self), n_other_copies_genome=len(g), n_copies_other_contigs=len(asm),
                         copies_genome=';'.join('%s:%d-%d@%s' % (x[0].split('_PB_')[-1], x[1], x[2], x[3]) for x in g[:10]),
                         copies_other_contigs=';'.join('%s:%d-%d@%s' % (x[0].split('_PB_')[-1], x[1], x[2], x[3]) for x in asm[:10]),
                         unique=int(not in_self and not g and not asm)))
    pre = os.path.join(a.out_dir, 'omnitrophota_giant1189_repeats_source_data_')
    for nm, rr in (('boxes', rows), ('bins', brow)):
        with open(pre + nm + '.csv', 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rr[0].keys()))
            w.writeheader()
            w.writerows(rr)
    print('boxes', rows)
    print('bins', len(brow), 'unique', sum(b['unique'] for b in brow), 'with other genome copy', sum(1 for b in brow if b['n_other_copies_genome']),
          'other contigs', sum(1 for b in brow if b['n_copies_other_contigs']))


main()
