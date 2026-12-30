#!/usr/bin/env python
"""Read-against-read identity statistics on ONT R10.4.1 isolate-pair reads (what `finddel extend` compares when it recruits
reads): which statistic separates two reads of the SAME strain (host-host hh, rel-rel rr) from two reads of DIFFERENT strains
(host-rel hr)?  Input: the sim.bam of the arm `ont_open` (every read, MD, qualities).  Per case it samples read pairs that
overlap >= 3 kb, cuts the shared interval to <= 5 kb, aligns the two read segments with edlib (NW, path) and computes
  obs, obs_ev, half_read / whole_read (pool-table prediction of the whole read), half_local / whole_local (segment prediction),
  conf{20,25,30} (identity over columns where BOTH bases have Phred >= T; an indel event counts when its own bases and the
  flanking bases of both reads are all >= T), conf20_one (columns with neither base < 10 and at least one >= 20).
Usage: read_pair_identity.py --out <dir> [--per-class 300] [--procs 8] [--seed 1]
"""
from __future__ import annotations

import argparse
import glob
import gzip
import os
import time
from multiprocessing import Pool

import edlib
import numpy as np
import pandas as pd
import pysam

CASES = "/groups/banfield/projects/multienv/findel/sim/iso_pair_ont_v1/cases_dev_ont_open"
SUB = "af0.3_d30_bg0_s1"
GAP_MIN = 50
MIN_OVL = 3000
SEG_MAX = 5000
MIN_LEN = 5000
PERR = 10.0 ** (-np.arange(256) / 10.0)
STATS = ["obs", "obs_ev", "half_read", "whole_read", "half_local", "whole_local",
         "conf20", "conf25", "conf30", "conf20_one"]


def segment(aln, s, e):
    """Query bases / qualities aligned to reference [s, e) (0-based, reference orientation); None when a gap >= 50 touches it."""
    qp = 0
    rp = aln.reference_start
    qlo = qhi = None
    for op, n in aln.cigartuples:
        if op in (0, 7, 8):
            a, b = max(rp, s), min(rp + n, e)
            if a < b:
                if qlo is None:
                    qlo = qp + (a - rp)
                qhi = qp + (b - rp) - 1
            qp += n
            rp += n
        elif op == 1:
            if n >= GAP_MIN and s < rp < e:
                return None
            qp += n
        elif op == 2:
            if n >= GAP_MIN and rp < e and rp + n > s:
                return None
            rp += n
        elif op == 3:
            return None
        elif op == 4:
            qp += n
    if qlo is None:
        return None
    return aln.query_sequence[qlo:qhi + 1].upper(), np.asarray(aln.query_qualities[qlo:qhi + 1], dtype=np.int64)


def pair_stats(A, qa, B, qb, pa_whole, pb_whole):
    r = edlib.align(A, B, mode="NW", task="path")
    cig = edlib.getNiceAlignment(r, A, B)  # noqa: F841  (not used; path from cigar below)
    return r


def expand(cigar):
    out = []
    num = ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            out.append((ch, int(num)))
            num = ""
    return out


def compare(A, qa, B, qb, pa_whole, pb_whole):
    r = edlib.align(A, B, mode="NW", task="path")
    cig = expand(edlib.getNiceAlignment(r, A, B)["matched_aligned"] and r["cigar"]) if False else None
    # extended cigar from edlib alignment strings
    nice = edlib.getNiceAlignment(r, A, B)
    q_al, t_al, m_al = nice["query_aligned"], nice["target_aligned"], nice["matched_aligned"]
    qa_al = np.frombuffer(q_al.encode(), dtype=np.uint8)
    tb_al = np.frombuffer(t_al.encode(), dtype=np.uint8)
    dash = ord("-")
    gA = qa_al == dash          # gap in A: base only in B
    gB = tb_al == dash          # gap in B: base only in A
    ncol = len(qa_al)
    isind = gA | gB
    ia = np.cumsum(~gA) - (~gA)  # index in A of each column's A base (next base if gap)
    ib = np.cumsum(~gB) - (~gB)
    aligned = ~isind
    mism = aligned & (qa_al != tb_al)
    match = aligned & ~mism
    nind = int(isind.sum())
    if nind and False:
        pass
    # events: runs of the same gap kind
    ev = []
    i = 0
    kinds = np.where(gA, 1, np.where(gB, 2, 0))
    while i < ncol:
        if kinds[i]:
            j = i
            while j < ncol and kinds[j] == kinds[i]:
                j += 1
            ev.append((i, j, int(kinds[i])))
            i = j
        else:
            i += 1
    if any(j - i >= GAP_MIN for i, j, _ in ev):
        return "bigindel"
    nev = len(ev)
    small_bases = nind
    nmm = int(mism.sum())
    nmat = int(match.sum())
    cols = nmat + nmm + nind
    obs = 1.0 - (nmm + nind) / cols
    obs_ev = 1.0 - (nmm + nev) / (nmat + nmm + nev)
    indel_term = (small_bases - nev) / cols
    out = dict(columns=cols, mismatches=nmm, indel_events=nev, indel_bases=nind, obs=obs, obs_ev=obs_ev,
               pred_A=pa_whole, pred_B=pb_whole, predloc_A=float(PERR[qa].mean()), predloc_B=float(PERR[qb].mean()))
    out["half_read"] = min(1.0, obs + 0.5 * (pa_whole + pb_whole) + indel_term)
    out["whole_read"] = min(1.0, obs + 1.0 * (pa_whole + pb_whole) + indel_term)
    pl = out["predloc_A"] + out["predloc_B"]
    out["half_local"] = min(1.0, obs + 0.5 * pl + indel_term)
    out["whole_local"] = min(1.0, obs + pl + indel_term)
    # qualities per aligned column
    ac = np.where(aligned)[0]
    QA = qa[ia[ac]]
    QB = qb[ib[ac]]
    mm_c = mism[ac]
    # events: involved qualities
    ev_min, ev_flank_max = [], []
    for i, j, k in ev:
        # bases of the event in the read that holds them
        if k == 2:   # gap in B: bases only in A
            ins = qa[ia[i]:ia[i] + (j - i)]
        else:
            ins = qb[ib[i]:ib[i] + (j - i)]
        fl = []
        a0, a1 = (ia[i] - 1, ia[j - 1] + (1 if k == 2 else 0) if k == 2 else ia[j - 1] + 1) if False else (None, None)
        # flanks: base before and after the run in each read
        pa_i = ia[i] - 1
        pb_i = ib[i] - 1
        na_i = ia[i] + (j - i if k == 2 else 0)
        nb_i = ib[i] + (j - i if k == 1 else 0)
        for arr, ix in ((qa, pa_i), (qa, na_i), (qb, pb_i), (qb, nb_i)):
            if 0 <= ix < len(arr):
                fl.append(arr[ix])
        allq = np.concatenate([ins, np.asarray(fl, dtype=np.int64)])
        ev_min.append(int(allq.min()))
        ev_flank_max.append(int(np.max(fl)) if fl else 0)
    ev_min = np.asarray(ev_min, dtype=np.int64)
    ev_flank_max = np.asarray(ev_flank_max, dtype=np.int64)
    for t in (20, 25, 30):
        both = (QA >= t) & (QB >= t)
        evok = int((ev_min >= t).sum()) if nev else 0
        errs = int((mm_c & both).sum()) + evok
        c = int(both.sum()) + evok
        out[f"conf{t}"] = 1.0 - errs / c if c else np.nan
        out[f"frac{t}"] = float(both.mean()) if len(both) else np.nan
    one = (np.minimum(QA, QB) >= 10) & (np.maximum(QA, QB) >= 20)
    evok = int(((ev_min >= 10) & (ev_flank_max >= 20)).sum()) if nev else 0
    errs = int((mm_c & one).sum()) + evok
    c = int(one.sum()) + evok
    out["conf20_one"] = 1.0 - errs / c if c else np.nan
    out["frac20_one"] = float(one.mean()) if len(one) else np.nan
    return out


def run_case(args):
    case_dir, per_class, seed = args
    case = os.path.basename(case_dir).replace("pair_", "")
    bam = f"{case_dir}/{SUB}/sim.bam"
    rng = np.random.default_rng(seed + zlib_hash(case))
    t0 = time.time()
    drops = dict(load_reads=0, no_candidate=0, gap_or_clip=0, bigindel=0, short_seg=0, edlib_fail=0)
    reads = []
    with pysam.AlignmentFile(bam, "rb") as bf:
        for a in bf.fetch(until_eof=True):
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality != 60:
                continue
            if a.query_length < MIN_LEN or a.query_qualities is None:
                continue
            reads.append(a)
    cls = {"host": [], "rel": []}
    for k, a in enumerate(reads):
        role = a.query_name.split("_", 1)[0]
        if role in cls:
            cls[role].append(k)
    info = {}
    for role, idx in cls.items():
        idx = np.asarray(idx)
        info[role] = (idx, np.array([reads[k].reference_name for k in idx]),
                      np.array([reads[k].reference_start for k in idx]), np.array([reads[k].reference_end for k in idx]))
    wp = {}

    def whole_pred(k):
        if k not in wp:
            wp[k] = float(PERR[np.asarray(reads[k].query_qualities, dtype=np.int64)].mean())
        return wp[k]

    rows = []
    for cname, (ra, rb) in (("hh", ("host", "host")), ("rr", ("rel", "rel")), ("hr", ("host", "rel"))):
        ia_, ca, sa, ea = info[ra]
        ib_, cb, sb, eb = info[rb]
        got = 0
        tries = 0
        seen = set()
        while got < per_class and tries < per_class * 6:
            tries += 1
            x = int(rng.integers(len(ia_)))
            m = (cb == ca[x]) & (np.minimum(eb, ea[x]) - np.maximum(sb, sa[x]) >= MIN_OVL)
            cand = np.where(m)[0]
            if ra == rb:
                cand = cand[ib_[cand] != ia_[x]]
            if len(cand) == 0:
                drops["no_candidate"] += 1
                continue
            y = int(rng.choice(cand))
            key = (min(ia_[x], ib_[y]), max(ia_[x], ib_[y])) if ra == rb else (ia_[x], ib_[y])
            if key in seen:
                continue
            seen.add(key)
            A, B = reads[ia_[x]], reads[ib_[y]]
            s0, e0 = max(sa[x], sb[y]), min(ea[x], eb[y])
            if e0 - s0 > SEG_MAX:
                s0 = int(rng.integers(s0, e0 - SEG_MAX + 1))
                e0 = s0 + SEG_MAX
            sgA, sgB = segment(A, s0, e0), segment(B, s0, e0)
            if sgA is None or sgB is None:
                drops["gap_or_clip"] += 1
                continue
            if len(sgA[0]) < 1000 or len(sgB[0]) < 1000:
                drops["short_seg"] += 1
                continue
            res = compare(sgA[0], sgA[1], sgB[0], sgB[1], whole_pred(ia_[x]), whole_pred(ib_[y]))
            if res == "bigindel":
                drops["bigindel"] += 1
                continue
            res.update(case=case, cls=cname, read_A=A.query_name, read_B=B.query_name, contig=ca[x], start=s0 + 1, end=e0)
            rows.append(res)
            got += 1
    return case, rows, drops, time.time() - t0


def zlib_hash(s):
    import zlib
    return zlib.crc32(s.encode()) % 100000


def auc(same, other):
    s = pd.Series(np.concatenate([same, other]))
    mask = ~s.isna().values
    n1 = len(same)
    lab = np.r_[np.ones(n1, bool), np.zeros(len(other), bool)]
    v, l = s.values[mask], lab[mask]
    if l.sum() == 0 or (~l).sum() == 0:
        return np.nan
    rk = pd.Series(v).rank().values
    return (rk[l].sum() - l.sum() * (l.sum() + 1) / 2) / (l.sum() * (~l).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--per-class", type=int, default=300)
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--seed", type=int, default=1)
    o = ap.parse_args()
    os.makedirs(o.out, exist_ok=True)
    cases = sorted(glob.glob(f"{CASES}/pair_*"))
    t0 = time.time()
    with Pool(min(o.procs, 8)) as p:
        res = p.map(run_case, [(c, o.per_class, o.seed) for c in cases], chunksize=1)
    rows, dropl = [], []
    for case, r, d, dt in res:
        rows += r
        dropl.append(dict(case=case, kept=len(r), seconds=round(dt), **d))
        print(case, len(r), d, round(dt), "s", flush=True)
    df = pd.DataFrame(rows)
    df["species"] = df["case"].str.split("_").str[0]
    df["worse_pred"] = df[["pred_A", "pred_B"]].max(axis=1)
    df["worse_q"] = -10 * np.log10(df["worse_pred"])
    df.to_csv(f"{o.out}/read_pairs.tsv.gz", sep="\t", index=False)
    pd.DataFrame(dropl).to_csv(f"{o.out}/read_pairs_drops.tsv", sep="\t", index=False)
    # summary
    srows = []
    for st in STATS:
        for c in ("hh", "rr", "hr", "same"):
            v = df.loc[df.cls.isin(["hh", "rr"]) if c == "same" else df.cls == c, st].dropna()
            q = v.quantile([.05, .25, .5]).values
            srows.append(dict(stat=st, cls=c, n=len(v), q05=q[0], q25=q[1], q50=q[2],
                              ge098=(v >= .98).mean(), ge099=(v >= .99).mean(), ge0995=(v >= .995).mean()))
    summ = pd.DataFrame(srows)
    aucs = {}
    for st in STATS:
        for sp in ["all"] + sorted(df.species.unique()):
            d = df if sp == "all" else df[df.species == sp]
            same = d.loc[d.cls.isin(["hh", "rr"]), st].values
            hr = d.loc[d.cls == "hr", st].values
            aucs[(st, sp)] = auc(same, hr)
    for sp in ["all"] + sorted(df.species.unique()):
        summ[f"auc_{sp}"] = [aucs[(st, sp)] if c == "same" else np.nan for st, c in zip(summ.stat, summ.cls)]
    summ.to_csv(f"{o.out}/read_pairs_summary.tsv", sep="\t", index=False)
    bins = [0, 13, 16, 19, 22, 100]
    labs = ["<13", "13-16", "16-19", "19-22", ">22"]
    df["qbin"] = pd.cut(df.worse_q, bins, labels=labs, right=False)
    brow = []
    for st in STATS:
        for b in labs:
            for grp, m in (("same", df.cls.isin(["hh", "rr"])), ("hr", df.cls == "hr")):
                v = df.loc[m & (df.qbin == b), st].dropna()
                brow.append(dict(stat=st, qbin=b, grp=grp, n=len(v), ge098=(v >= .98).mean() if len(v) else np.nan,
                                 ge099=(v >= .99).mean() if len(v) else np.nan, ge0995=(v >= .995).mean() if len(v) else np.nan))
    pd.DataFrame(brow).to_csv(f"{o.out}/read_pairs_by_quality.tsv", sep="\t", index=False)
    fr = df[["frac20", "frac25", "frac30", "frac20_one"]].describe()
    fr.to_csv(f"{o.out}/read_pairs_fractions.tsv", sep="\t")
    print(summ[summ.cls == "same"].to_string())
    print(fr)
    print("total", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
