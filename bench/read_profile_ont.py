#!/usr/bin/env python
"""Measure an Oxford Nanopore R10.4.1 read profile (for `--read-model ontq:<profile.json>`) and the statistics used to
validate it.

  build:  python bench/read_profile_ont.py build --bam reads.bam --ref genome.fa -o profile.json
  stats:  python bench/read_profile_ont.py stats --bam reads.bam --ref genome.fa -o stats.json
  simulate / calibrate: see the report ladder/reports/ont_read_model_2026-12-13.md
  python bench/read_profile_ont.py simulate --profile p.json --ref genome.fa -o sim.fq [--n 20000] [--no-ends]
  python bench/read_profile_ont.py calibrate --profile p.json --bam real.bam --sim-bam sim.bam --ref genome.fa -o p2.json
  map:    minimap2 -ax lr:hq --cs --secondary=no -Y -t 8 genome.fa reads.fq.gz | samtools sort -o reads.bam -

Only primary alignments of MAPQ 60 on the isolate's OWN genome count; indels >= 50 bp are structural and are skipped
(their bases leave the denominators). Everything is measured in REFERENCE orientation (the BAM's), because the aligner
left-aligns gaps in that orientation; clipped ends are reported in READ orientation (head = start of the read).
Per aligned read base j (quality q_j, template pointer t = the reference position it sits at):
  deletion  an indel of m < 50 reference bases directly before the base: rate per base by (q bin, context of the
            pointer before the deletion), length distribution by context;
  insertion the base is inserted (repeats ref[t] or not): rate per base by (q bin, context of t);
  substitution  rate per non-inserted base by q bin, and the substitution matrix.
Context c: 0 inside a homopolymer run of the reference, k = 1..5 at the first base of a run of length k, 6 for k >= 6.
Sparse cells are shrunk to the q-bin marginal times the context factor (pseudo-count 10 bases: a larger one biases the high-quality run contexts, whose true ratio to the marginal is far above the factorised prior's).
Profile JSON: see bench/read_model_ont.py (qbins, del_rate, ins_rep_rate, ins_other_rate, sub_rate, del_len,
sub_matrix, lengths, tracks, ends, end_pools).
"""
import argparse
import json
import random
import sys
from pathlib import Path

import numpy as np
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
from read_model_ont import MAXQ, NC, NL, LOC_EDGES, LOC_W, _B2I, local_bin, pack, run_ctx  # noqa: E402

SKIP = 50          # indels this long are structural
LONG = 50          # soft clips this long are junk ends of the read (adapter, chimera remnant)


def load_ref(path):
    fa = pysam.FastaFile(path)
    ref = {}
    for n in fa.references:
        a = np.frombuffer(fa.fetch(n).upper().encode(), dtype=np.uint8)
        starts = np.flatnonzero(np.concatenate(([True], a[1:] != a[:-1])))
        lens = np.diff(np.concatenate((starts, [len(a)])))
        runlen = np.repeat(lens, lens)               # run length containing every position
        ref[n] = (a, run_ctx(a), runlen)
    return ref


class Scan:
    """Counts over the primary MAPQ 60 alignments of a BAM."""

    def __init__(self):
        S = 2
        shp = (S, 4, MAXQ, NC)
        self.den_del = np.zeros(shp)         # read bases by (strand, ref base at the pointer before the base, q, ctx)
        self.n_del = np.zeros(shp)
        self.den_ins = np.zeros(shp)         # same, pointer at the base
        self.n_ins_rep = np.zeros(shp)
        self.n_ins_oth = np.zeros(shp)
        self.den_sub = np.zeros((S, MAXQ))   # non-inserted read bases
        self.n_sub = np.zeros((S, MAXQ))
        self.submat = np.zeros((4, 4))
        self.dlen = np.zeros((NC, SKIP))
        self.ilen = np.zeros((2, SKIP))      # insertion events by (0 first base repeats ref[t], 1 other) and length
        self.icont = np.zeros((2, 2))        # later bases of a multi-base insertion: [kind, (same as the first base, all)]
        # events and opportunities by (Phred, local mean Phred): the rate at a given Phred varies 3 to 10 fold with the
        # quality of the neighbourhood (a base of Phred 25 errs 0.035 inside a stretch of mean Phred < 10 and 0.0025 in
        # one of mean Phred > 45); the simulator has the same local means in its tracks
        self.l_den_del = np.zeros((MAXQ, NL, NC)); self.l_n_del = np.zeros((MAXQ, NL))
        self.l_den_ins = np.zeros((MAXQ, NL, NC)); self.l_n_ins = np.zeros((MAXQ, NL))
        self.l_den_sub = np.zeros((MAXQ, NL)); self.l_n_sub = np.zeros((MAXQ, NL))
        self.read_den = []                   # per read: (deletion, insertion-start, substitution) opportunity counts by (q, local bin)
        self.read_obs = []                   # per read: observed deletion events, insertion events, substitutions
        self.reads = []                      # per read dict of scalars
        self.tracks = []                     # Phred of the aligned part (reference orientation)
        self.heads = []; self.tails = []     # clipped-end qualities in read orientation
        self.n_long_clip = 0
        self.indel_k = np.zeros(8)           # indel events by the run length they sit in (index min(k, 7))


def scan_bam(bam, ref, max_reads=None, min_len=0):
    sc = Scan()
    n = 0
    for aln in pysam.AlignmentFile(bam, "rb").fetch(until_eof=True):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.mapping_quality < 60:
            continue
        if aln.query_qualities is None or aln.query_length < min_len:
            continue
        refa, ctxa, runlen = ref[aln.reference_name]
        q = np.asarray(aln.query_qualities, dtype=np.int64)
        s = _B2I[np.frombuffer(aln.query_sequence.encode(), dtype=np.uint8)]
        rev = aln.is_reverse
        qi, ri = 0, aln.reference_start
        cig = aln.cigartuples
        left = cig[0][1] if cig[0][0] == 4 else 0
        right = cig[-1][1] if cig[-1][0] == 4 else 0
        qi = left
        qidx, tp, tpb, kind, rep, dl, cont = [], [], [], [], [], [], []
        pend = None            # (pointer before the deletion, length)
        ev_ins = ev_del = 0
        indel_hp = 0
        nm = ni = nd = 0
        for op, m in cig:
            if op in (0, 7, 8):
                idx = np.arange(qi, qi + m); p = np.arange(ri, ri + m)
                rb = refa[p]
                mism = (s[idx] != _B2I[rb]) & (s[idx] < 4) & (_B2I[rb] < 4)
                pb = p.copy(); d = np.zeros(m, dtype=np.int64)
                if pend is not None:
                    pb[0], d[0] = pend; pend = None
                qidx.append(idx); tp.append(p); tpb.append(pb); kind.append(mism.astype(np.int8))
                rep.append(np.zeros(m, dtype=bool)); dl.append(d); cont.append(np.zeros(m, dtype=bool))
                nm += m; qi += m; ri += m
            elif op == 1:
                if m >= SKIP:
                    qi += m; continue
                idx = np.arange(qi, qi + m); p = np.full(m, ri)
                rp = (s[idx] == _B2I[refa[min(ri, len(refa) - 1)]]) if ri < len(refa) else np.zeros(m, dtype=bool)
                pb = p.copy(); d = np.zeros(m, dtype=np.int64)
                if pend is not None:
                    pb[0], d[0] = pend; pend = None
                qidx.append(idx); tp.append(p); tpb.append(pb); kind.append(np.full(m, 2, dtype=np.int8))
                rep.append(rp); dl.append(d)
                cn = np.zeros(m, dtype=bool); cn[1:] = True; cont.append(cn)       # later bases of one insertion event
                kd = 0 if bool(rp[0]) else 1
                sc.ilen[kd, m - 1] += 1
                if m > 1:
                    sc.icont[kd] += (int((s[idx[1:]] == s[idx[0]]).sum()), m - 1)
                ni += m; ev_ins += 1; qi += m
                b0 = s[qi - m]
                k = 1
                if ri < len(refa) and _B2I[refa[ri]] == b0:
                    k = runlen[ri]
                elif ri > 0 and _B2I[refa[ri - 1]] == b0:
                    k = runlen[ri - 1]
                sc.indel_k[min(int(k), 7)] += 1
            elif op == 2:
                if m < SKIP:
                    pend = (ri, m); nd += m; ev_del += 1
                    sc.indel_k[min(int(runlen[ri]), 7)] += 1
                else:
                    pend = None
                ri += m
            elif op == 3:
                ri += m; pend = None
        if not qidx:
            continue
        qidx = np.concatenate(qidx); tp = np.concatenate(tp); tpb = np.concatenate(tpb)
        kind = np.concatenate(kind); rep = np.concatenate(rep); dl = np.concatenate(dl); cont = np.concatenate(cont)
        qv = np.minimum(q[qidx], MAXQ - 1)
        st = int(rev)
        tp = np.minimum(tp, len(refa) - 1)
        c_at = ctxa[tp].astype(np.int64); c_b = ctxa[tpb].astype(np.int64)
        bs_at = np.minimum(_B2I[refa[tp]], 3).astype(np.int64); bs_b = np.minimum(_B2I[refa[tpb]], 3).astype(np.int64)
        size = MAXQ * NC
        # deletion before the base: every read base is an opportunity (the context is the pointer before it)
        key = (bs_b * MAXQ + qv) * NC + c_b
        sc.den_del[st] += np.bincount(key, minlength=4 * size).reshape(4, MAXQ, NC)
        dm = dl > 0
        sc.n_del[st] += np.bincount(key[dm], minlength=4 * size).reshape(4, MAXQ, NC)
        np.add.at(sc.dlen, (c_b[dm], dl[dm] - 1), 1)
        key2 = (bs_at * MAXQ + qv) * NC + c_at
        sk = ~cont                             # insertion START opportunities: every read base but the later bases of an insertion
        sc.den_ins[st] += np.bincount(key2[sk], minlength=4 * size).reshape(4, MAXQ, NC)
        im = kind == 2
        sc.n_ins_rep[st] += np.bincount(key2[im & rep & sk], minlength=4 * size).reshape(4, MAXQ, NC)
        sc.n_ins_oth[st] += np.bincount(key2[im & ~rep & sk], minlength=4 * size).reshape(4, MAXQ, NC)
        ni_ = ~im
        sc.den_sub[st] += np.bincount(qv[ni_], minlength=MAXQ)
        sm = kind == 1
        sc.n_sub[st] += np.bincount(qv[sm], minlength=MAXQ)
        np.add.at(sc.submat, (_B2I[refa[tp[sm]]].clip(0, 3), s[qidx[sm]].clip(0, 3)), 1)
        nsub = int(sm.sum())
        lb = local_bin(qv)
        sz2 = MAXQ * NL
        kq = qv * NL + lb
        kd = kq * NC + c_b; ki = kq * NC + c_at
        sc.l_den_del += np.bincount(kd, minlength=sz2 * NC).reshape(MAXQ, NL, NC)
        sc.l_n_del += np.bincount(kq[dm], minlength=sz2).reshape(MAXQ, NL)
        sc.l_den_ins += np.bincount(ki[sk], minlength=sz2 * NC).reshape(MAXQ, NL, NC)
        sc.l_n_ins += np.bincount(kq[im & sk], minlength=sz2).reshape(MAXQ, NL)
        sc.l_den_sub += np.bincount(kq[ni_], minlength=sz2).reshape(MAXQ, NL)
        sc.l_n_sub += np.bincount(kq[sm], minlength=sz2).reshape(MAXQ, NL)
        sc.read_den.append((np.bincount(kq, minlength=sz2).astype(np.int32),
                            np.bincount(kq[sk], minlength=sz2).astype(np.int32),
                            np.bincount(kq[ni_], minlength=sz2).astype(np.int32)))
        sc.read_obs.append((int(dm.sum()), int((im & sk).sum()), nsub))
        # clips in read orientation
        hc, tc = (right, left) if rev else (left, right)
        qall = np.asarray(aln.query_qualities, dtype=np.int64)
        lq = qall[:left]; rq = qall[len(qall) - right:] if right else qall[:0]
        if rev:
            head_q, tail_q = rq[::-1], lq[::-1]
        else:
            head_q, tail_q = lq, rq
        if hc <= 3000 and tc <= 3000:
            sc.heads.append(head_q.astype(np.uint8)); sc.tails.append(tail_q.astype(np.uint8))
        else:
            sc.n_long_clip += 1
        aq = q[qidx[0]: qidx[-1] + 1]
        sc.tracks.append(aq.astype(np.uint8))
        small = (hc if hc <= 3000 else 0) + (tc if tc <= 3000 else 0)
        nb = nm + ni
        sc.reads.append(dict(qlen=aln.query_length, tmpl=aln.query_length - small, head=hc, tail=tc, rev=int(rev),
                             match=nm - nsub, sub=nsub, ins=ni, dele=nd, ev_ins=ev_ins, ev_del=ev_del,
                             identity=(nm - nsub) / max(1, nm + ni + nd), mean_q=float(qv.mean())))
        n += 1
        if max_reads and n >= max_reads:
            break
    return sc


def q_bins(den_q, min_den, edge=20):
    """Greedy bins of Phred values with at least `min_den` bases (the last bin of each side takes the remainder); no
    bin straddles `edge` (Finddel's ONT profile calls a base of Phred < 20 unconfident, so rates are exact there)."""
    bins = []
    hi_q = int(max(np.flatnonzero(den_q > 0))) if den_q.sum() else 0
    for lo0, hi0 in ((0, edge - 1), (edge, hi_q)):
        lo, acc, mine = lo0, 0.0, []
        for qv in range(lo0, hi0 + 1):
            acc += den_q[qv]
            if acc >= min_den:
                mine.append([lo, qv]); lo, acc = qv + 1, 0.0
        if lo <= hi0:
            if mine:
                mine[-1][1] = hi0
            else:
                mine.append([lo0, hi0])
        bins += mine
    return bins


def shrink(num, den, prior, strength=10.0):
    return (num + strength * prior) / (den + strength)


def build(sc, args):
    rng = random.Random(args.seed)
    dq = sc.den_sub.sum(0)
    bins = q_bins(dq, args.min_bin_bases)
    nb = len(bins)

    def rate2(num, den):
        n = np.stack([num.sum((0, 1))[lo:hi + 1].sum(0) for lo, hi in bins])      # (nb, NC)
        d = np.stack([den.sum((0, 1))[lo:hi + 1].sum(0) for lo, hi in bins])
        pq = n.sum(1) / np.maximum(d.sum(1), 1)                                   # marginal per q bin
        pc = n.sum(0) / np.maximum(d.sum(0), 1)                                   # marginal per context
        tot = n.sum() / max(d.sum(), 1)
        prior = pq[:, None] * (pc[None, :] / max(tot, 1e-12))
        return shrink(n, d, prior)

    del_rate = rate2(sc.n_del, sc.den_del)
    ins_rep = rate2(sc.n_ins_rep, sc.den_ins)
    ins_oth = rate2(sc.n_ins_oth, sc.den_ins)
    sub = np.array([sc.n_sub.sum(0)[lo:hi + 1].sum() / max(sc.den_sub.sum(0)[lo:hi + 1].sum(), 1) for lo, hi in bins])
    dlen = sc.dlen.copy()
    allm = dlen.sum(0)
    dl = {}
    for c in range(NC):
        row = dlen[c] if dlen[c].sum() >= 200 else allm
        dl[str(c)] = (row[:SKIP - 1] / max(row[:SKIP - 1].sum(), 1)).tolist()
    # base gain: rate of a homopolymer indel start (context >= 1) by the base IN READ ORIENTATION over the all-base rate
    def gain(num, den):
        out = []
        for cl in (slice(1, 3), slice(3, NC)):         # contexts 1-2 and 3-6
            n = np.zeros(4); d = np.zeros(4)
            for s_ in (0, 1):
                for b_ in range(4):
                    rb = b_ if s_ == 0 else 3 - b_
                    n[rb] += num[s_, b_, :, cl].sum(); d[rb] += den[s_, b_, :, cl].sum()
            out.append(((n / np.maximum(d, 1)) / (n.sum() / d.sum())).tolist())
        return out
    base_gain = dict(**{"del": gain(sc.n_del, sc.den_del), "rep": gain(sc.n_ins_rep, sc.den_ins)})
    il = sc.ilen
    ins_len = {k: (il[i][:SKIP - 1] / max(il[i][:SKIP - 1].sum(), 1)).tolist() for i, k in enumerate(("rep", "other"))}
    ins_cont = {k: float(sc.icont[i][0] / max(sc.icont[i][1], 1)) for i, k in enumerate(("rep", "other"))}
    sm = sc.submat + 1.0
    np.fill_diagonal(sm, 0)
    # lengths: the template span of the reads (read length less the junk ends)
    lens = [r["tmpl"] for r in sc.reads]
    lens = rng.sample(lens, min(len(lens), args.n_lengths))
    # Local-quality factors H[event][q bin][local bin] = observed / expected events, the expectation from the rates above
    # (marginal over the neighbourhood): the weighted mean of H over a q bin's bases is 1.
    qb_of = np.zeros(MAXQ, dtype=int)
    for i_, (lo, hi) in enumerate(bins):
        qb_of[lo:hi + 1] = i_
    qb_of[bins[-1][1] + 1:] = nb - 1

    def hfac(n_ql, e_ql, k=20.0):
        n = np.stack([n_ql[lo:hi + 1].sum(0) for lo, hi in bins]); e = np.stack([e_ql[lo:hi + 1].sum(0) for lo, hi in bins])
        return (n + k) / (e + k)
    ctxw = lambda den, rate: (den * rate[qb_of][:, None, :]).sum(2)          # expected events per (q, local bin)
    e_del = ctxw(sc.l_den_del, del_rate); e_ins = ctxw(sc.l_den_ins, ins_rep + ins_oth)
    e_sub = sc.l_den_sub * sub[qb_of][:, None]
    h_del, h_ins, h_sub = hfac(sc.l_n_del, e_del), hfac(sc.l_n_ins, e_ins), hfac(sc.l_n_sub, e_sub)
    local_h = dict(edges=LOC_EDGES, window=LOC_W, **{"del": h_del.tolist(), "ins": h_ins.tolist(), "sub": h_sub.tolist()})
    # what is left is over-dispersion beyond Poisson (a bad read stays bad at its own local quality): per-read expected
    # events under R x H, and the empirical distribution of observed / expected over reads with >= 50 expected events,
    # shrunk to the variance that remains after the Poisson part
    mr = lambda n_ql, d_ql: np.array([n_ql[lo:hi + 1].sum() / max(d_ql[lo:hi + 1].sum(), 1) for lo, hi in bins])
    rate_q = dict(d=mr(sc.l_n_del, sc.l_den_del.sum(2)), i=mr(sc.l_n_ins, sc.l_den_ins.sum(2)), s=mr(sc.l_n_sub, sc.l_den_sub))
    hd = h_del[qb_of].reshape(-1); hi_ = h_ins[qb_of].reshape(-1); hs = h_sub[qb_of].reshape(-1)
    rep_d = np.repeat(rate_q["d"][qb_of], NL); rep_i = np.repeat(rate_q["i"][qb_of], NL); rep_s = np.repeat(rate_q["s"][qb_of], NL)
    exp_ = np.array([dd @ (rep_d * hd) + idn @ (rep_i * hi_) + sd @ (rep_s * hs) for dd, idn, sd in sc.read_den])
    obs_ = np.array([sum(o) for o in sc.read_obs], dtype=float)
    sel = exp_ >= 50
    r_ = obs_[sel] / exp_[sel]; rbar = float(r_.mean())
    resid = r_ / rbar
    var_pois = float(np.mean(1.0 / (exp_[sel] * rbar)))
    var_tot = float(resid.var())
    c_ = np.sqrt(max(var_tot - var_pois, 0.0) / max(var_tot, 1e-12))
    g_ = np.clip(1 + (resid - resid.mean()) * c_, 0.05, 8.0)
    g_ = g_ / g_.mean()
    rng2 = random.Random(args.seed + 1)
    disp_sample = [round(float(x), 4) for x in rng2.sample(list(g_), min(len(g_), 3000))]
    print(f"read-level residual after local quality: sd {var_tot ** 0.5:.3f}, Poisson sd {var_pois ** 0.5:.3f}, kept sd {np.std(g_):.3f} "
          f"({len(g_)} reads); H del range {h_del.min():.2f}-{h_del.max():.2f}")
    idx = [i for i, t in enumerate(sc.tracks) if len(t) >= 500]
    pick = rng.sample(idx, min(len(idx), args.n_tracks))
    tracks = [pack(sc.tracks[i][:args.max_track]) for i in pick]
    # Junk ends in two pools: clips >= LONG bp (adapter / chimera remnants, which an aligner never makes by itself) at
    # their measured frequency, and short clips (1 to LONG-1 bp), a part of which the aligner makes by itself at the edge
    # of any read (an error in the last bases): their probability is calibrated against a simulation (calibrate()).
    ends = {}
    for side, pool in (("head", sc.heads), ("tail", sc.tails)):
        lg = [x for x in pool if len(x) >= LONG]
        sh = [x for x in pool if 0 < len(x) < LONG]
        n_nl = len(pool) - len(lg)
        ends[side] = dict(p_long=len(lg) / max(1, len(pool)), p_short=len(sh) / max(1, n_nl), n_total=len(pool),
                          long=[pack(x) for x in rng.sample(lg, min(len(lg), args.n_ends))],
                          short=[pack(x) for x in rng.sample(sh, min(len(sh), args.n_ends))])
    prof = dict(model="ontq", version=1, ends=True,
                source=dict(bam=str(args.bam), ref=str(args.ref), n_reads=len(sc.reads), n_long_clip_excluded=sc.n_long_clip,
                            aligned_bases=float(sc.den_sub.sum())),
                qbins=bins, del_rate=del_rate.tolist(), ins_rep_rate=ins_rep.tolist(), ins_other_rate=ins_oth.tolist(),
                sub_rate=sub.tolist(), del_len=dl, ins_len=ins_len, ins_cont=ins_cont, local_h=local_h, read_residual=disp_sample, base_gain=base_gain, sub_matrix=sm.tolist(), lengths=lens, tracks=tracks, end_pools=ends)
    json.dump(prof, open(args.out, "w"))
    print(f"{len(sc.reads)} reads, {len(bins)} q bins {bins[:3]}..{bins[-1]}, {len(tracks)} tracks, "
          f"head p_long={ends['head']['p_long']:.3f} p_short={ends['head']['p_short']:.3f} tail p_long={ends['tail']['p_long']:.3f} p_short={ends['tail']['p_short']:.3f}, {Path(args.out).stat().st_size / 1e6:.1f} MB")


def n50(v):
    v = sorted(v, reverse=True); tot = sum(v); acc = 0
    for x in v:
        acc += x
        if acc * 2 >= tot:
            return x
    return 0


def stats(sc):
    R = sc.reads
    qs = lambda a, ps: {f"q{int(p * 100)}": float(np.quantile(a, p)) for p in ps}
    ident = np.array([r["identity"] for r in R])
    dens = sc.den_sub.sum((0,))                       # non-inserted bases by q
    out = dict(n_reads=len(R))
    out["identity"] = dict(median=float(np.median(ident)), **qs(ident, (0.05, 0.25, 0.75)))
    totq = sc.den_ins.sum((0, 1, 3))                  # all read bases by q
    out["frac_q_ge20"] = float(totq[20:].sum() / totq.sum())
    for name, sl in (("q_ge20", slice(20, MAXQ)), ("q_lt20", slice(0, 20))):
        ns, ds = sc.n_sub.sum(0)[sl].sum(), dens[sl].sum()
        ni, di = (sc.n_ins_rep + sc.n_ins_oth).sum((0, 1, 3))[sl].sum(), totq[sl].sum()
        nd, dd = sc.n_del.sum((0, 1, 3))[sl].sum(), sc.den_del.sum((0, 1, 3))[sl].sum()
        out[name] = dict(sub_per_base=float(ns / ds), ins_per_base=float(ni / di), del_events_per_base=float(nd / dd),
                         error_per_base=float((ns + ni) / di))
    nbase = sum(r["match"] + r["sub"] + r["ins"] for r in R)
    out["del_events_per_kb"] = float(sum(r["ev_del"] for r in R) / nbase * 1000)
    out["ins_events_per_kb"] = float(sum(r["ev_ins"] for r in R) / nbase * 1000)
    out["del_bases_per_kb"] = float(sum(r["dele"] for r in R) / nbase * 1000)
    k = sc.indel_k
    out["indel_share_k_ge3"] = float(k[3:].sum() / max(k.sum(), 1))
    out["indel_share_k_ge5"] = float(k[5:].sum() / max(k.sum(), 1))
    for side in ("head", "tail"):
        v = np.array([r[side] for r in R])
        out[f"clip_{side}"] = dict(frac_gt0=float((v > 0).mean()), frac_ge50=float((v >= 50).mean()),
                                   **qs(v[v > 0] if (v > 0).any() else np.zeros(1), (0.25, 0.5, 0.75, 0.9)))
    out["read_len_n50"] = n50([r["qlen"] for r in R])
    out["read_len_median"] = float(np.median([r["qlen"] for r in R]))
    out["read_mean_q_median"] = float(np.median([r["mean_q"] for r in R]))
    # strand and run base: deletion rate per run (context >= 3) by strand and run base (reference orientation)
    st = {}
    for s_, nm_ in ((0, "plus"), (1, "minus")):
        for b_, bn in enumerate("ACGT"):
            n_ = sc.n_del[s_, b_, :, 3:].sum(); d_ = sc.den_del[s_, b_, :, 3:].sum()
            ni_ = (sc.n_ins_rep[s_, b_, :, 3:]).sum(); di_ = sc.den_ins[s_, b_, :, 3:].sum()
            st[f"{nm_}_{bn}"] = dict(del_per_run=float(n_ / max(d_, 1)), ins_rep_per_run=float(ni_ / max(di_, 1)))
    out["strand_runbase_k_ge3"] = st
    # identity and error by strand
    for s_, nm_ in ((0, "plus"), (1, "minus")):
        rr = [r for r in R if r["rev"] == s_]
        out[f"identity_{nm_}_median"] = float(np.median([r["identity"] for r in rr])) if rr else None
    return out


def simulate_windows(prof_path, ref_fa, out_fq, n, seed, ends=True):
    """Reads of the profile's model from random windows of the genome's first contig (no events): the validation input."""
    from read_model_ont import OntQModel
    m = OntQModel(prof_path)
    m.ends = m.ends and ends
    fa = pysam.FastaFile(ref_fa)
    g = fa.fetch(fa.references[0]).upper()
    rng = random.Random(seed)
    k = 0
    with open(out_fq, "w") as fq:
        for i in range(n):
            L = rng.choice(m.lengths)
            if L >= len(g):
                continue
            s = rng.randrange(0, len(g) - L)
            r, q = m.read(g[s:s + L], rng, rng.random() < 0.5)
            r, q = m.add_ends(r, q, rng)
            fq.write(f"@s{i}\n{r}\n+\n{q}\n"); k += 1
    print(f"{k} reads -> {out_fq}")


def _cells(sc, bins):
    """{event: (events, opportunities)} binned to (q bin, context); sub has context 0 only."""
    def binq(a):                                   # (MAXQ, NC) -> (nb, NC)
        return np.stack([a[lo:hi + 1].sum(0) for lo, hi in bins])
    out = {"del": (binq(sc.n_del.sum((0, 1))), binq(sc.den_del.sum((0, 1)))),
           "rep": (binq(sc.n_ins_rep.sum((0, 1))), binq(sc.den_ins.sum((0, 1)))),
           "oth": (binq(sc.n_ins_oth.sum((0, 1))), binq(sc.den_ins.sum((0, 1))))}
    ns = np.zeros((len(bins), NC)); ds = np.zeros((len(bins), NC))
    ns[:, 0] = [sc.n_sub.sum(0)[lo:hi + 1].sum() for lo, hi in bins]
    ds[:, 0] = [sc.den_sub.sum(0)[lo:hi + 1].sum() for lo, hi in bins]
    out["sub"] = (ns, ds)
    return out


def calibrate(real, sim, prof, out, damping=1.0):
    """The aligner re-represents some simulated errors (an insertion beside a deletion becomes a mismatch, ...): the
    rates measured on real alignments are POST-alignment, and drawing them as truth loses events. One step of the
    fixed point: scale every rate by (real rate / re-measured simulated rate), first per Phred bin, then per context
    given that (iterated proportional fitting). Also the short junk-end probability: an aligner clips some simulated
    ends by itself, so p_short = 1 - (1 - p_real) / (1 - p_intrinsic), p_intrinsic from the simulation's own clip
    fraction p_sim = 1 - (1 - p_intrinsic)(1 - p_current), all among the reads without a clip >= LONG."""
    P = json.load(open(prof))
    bins = P["qbins"]
    R, S = _cells(real, bins), _cells(sim, bins)
    key = dict(**{"del": "del_rate", "rep": "ins_rep_rate", "oth": "ins_other_rate"})
    report = {}
    for ev in ("del", "rep", "oth", "sub"):
        N, D = R[ev]; n, d = S[ev]
        cur = np.array(P[key[ev]], dtype=float) if ev != "sub" else np.array(P["sub_rate"], dtype=float)[:, None]
        if ev == "sub":
            N, D, n, d = N[:, :1], D[:, :1], n[:, :1], d[:, :1]
        rq = ((N.sum(1) + 5) / np.maximum(D.sum(1), 1)) / ((n.sum(1) + 5) / np.maximum(d.sum(1), 1))
        rq = np.clip(rq, 0.5, 2.0) ** damping
        new = cur * rq[:, None]
        if ev != "sub":
            nc = (n * rq[:, None]).sum(0)            # simulated events per context after the per-bin scaling
            rc = ((N.sum(0) + 5) / np.maximum(D.sum(0), 1)) / ((nc + 5) / np.maximum(d.sum(0), 1))
            rc = np.clip(rc, 0.5, 2.0) ** damping
            new = new * rc[None, :]
        P[key[ev] if ev != "sub" else "sub_rate"] = (new if ev != "sub" else new[:, 0]).tolist()
        report[ev] = dict(real_rate=float(N.sum() / D.sum()), sim_rate=float(n.sum() / d.sum()),
                          scale_mean=float((new.sum() / np.maximum(cur.sum(), 1e-12))))
    for side in ("head", "tail"):
        def short_frac(sc_):
            v = np.array([r[side] for r in sc_.reads])
            return float(((v > 0) & (v < LONG)).sum() / max((v < LONG).sum(), 1)), float((v >= LONG).mean())
        v_r, l_r = short_frac(real); v_s, l_s = short_frac(sim)
        p_cur = P["end_pools"][side]["p_short"]
        p_int = min(max(1 - (1 - v_s) / max(1 - p_cur, 1e-9), 0.0), 0.99)
        p_new = min(max(1 - (1 - v_r) / (1 - p_int), 0.0), 1.0)
        report[side] = dict(real_short_frac=v_r, sim_short_frac=v_s, real_long_frac=l_r, sim_long_frac=l_s,
                            p_intrinsic=float(p_int), p_short_old=p_cur, p_short_new=float(p_new))
        P["end_pools"][side]["p_short"] = float(p_new)
    P["calibration_steps"] = P.get("calibration_steps", 0) + 1
    json.dump(P, open(out, "w"))
    print(json.dumps(report, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["build", "stats", "simulate", "calibrate"])
    ap.add_argument("--bam"); ap.add_argument("--ref", required=True)
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--profile", help="simulate / calibrate: the profile")
    ap.add_argument("--sim-bam", help="calibrate: the simulated reads mapped to the same genome")
    ap.add_argument("--n", type=int, default=20000, help="simulate: reads")
    ap.add_argument("--no-ends", action="store_true", help="simulate: without junk ends")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--min-bin-bases", type=float, default=2e6, help="bases per Phred bin at least")
    ap.add_argument("--n-tracks", type=int, default=3000)
    ap.add_argument("--max-track", type=int, default=30000)
    ap.add_argument("--n-lengths", type=int, default=10000)
    ap.add_argument("--n-ends", type=int, default=3000)
    a = ap.parse_args()
    if a.mode == "simulate":
        return simulate_windows(a.profile, a.ref, a.out, a.n, a.seed, not a.no_ends)
    ref = load_ref(a.ref)
    sc = scan_bam(a.bam, ref)
    if a.mode == "build":
        build(sc, a)
    elif a.mode == "calibrate":
        calibrate(sc, scan_bam(a.sim_bam, ref), a.profile, a.out)
    else:
        st = stats(sc)
        json.dump(st, open(a.out, "w"), indent=1)
        print(json.dumps(st, indent=1))


if __name__ == "__main__":
    main()
