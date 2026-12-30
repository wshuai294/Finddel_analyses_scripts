#!/usr/bin/env python
"""Scan every CPR InDel record for the signature of homologous recombination inside an element.

Signature: along one element, a homologous copy is 100 % identical in one or more long zones and clearly diverged in
another zone of the same element (the pair of copies is a mosaic of an identical and a diverged haplotype).

usage:  python bench/cpr_indel_mosaic_scan.py <O> <S> <paf> <out dir>  [--procs N]
        python bench/cpr_indel_mosaic_scan.py --selftest
  O = cpr_indel_mosaic/<date> (input/cpr_contexts.tsv, input/queries.tsv), S = indel_mobility_gene_<date>_sides,
  paf = minimap2 -cx asm20 --cs -N 5000 -p 0.02 -U 1000,1000000 of queries.fa on cpr_contexts.fa.

Method
  1. Loci. PAF lines (target span >= MIN_LINE_TSPAN) are grouped per (query, record, strand) and into loci (a line joins
     the locus when its query start <= locus query end + LOCUS_QGAP). Inside a locus the colinear chain with the largest
     summed target-aligned length is kept (consecutive pieces may overlap <= CHAIN_OVERLAP bp; the overlapped target
     bases keep the first piece). A locus covering < MIN_ELEMENT_COVER bp of the element interval is dropped.
  2. Self loci (counted, excluded): the genome of the record at its own site when the context is the genome itself (DEL,
     REP removed), and the record's own InDel sequence. The other allele of the same site (INS / REP-inserted context
     against its own genome, or the other REP side) is kept and flagged same_site_allele = 1.
  3. Profile: per context base aligned-match / mismatch / deleted / unaligned from the cs strings; insertions kept
     as (position, length). Differences = mismatches only. Small indels (< SMALL_INDEL bp) do not break a run and are not
     differences (HiFi assembly errors are almost only small indels); mismatches, unaligned bases, deletions and
     insertions >= SMALL_INDEL bp break a mismatch-free run. L_max = longest run (aligned columns).
     neglog10_p = -log10 min(1, (k+1) (1 - L_max / n_aligned)^k): chance that k differences placed uniformly leave a
     gap as long as L_max (k = 0: 0 and identical = 1). Identical zones = runs >= IDENT_RUN_MIN columns; everything
     between two identical zones (or between an element end and the nearest identical zone) is one "other zone"; it is a
     diverged zone when it has >= DIV_MIN_COLS columns, >= DIV_MIN_MM mismatches and identity <= DIV_MAX_IDENT.
     Internal unaligned blocks (between chain pieces, or a >= 200 bp indel inside a piece): replaced (target and query
     block >= 200 bp), absent_in_query (target >= 200, query < 50), extra_in_query (query >= 200, target < 50), other.
  4. Calls. class A mosaic_homologous: >= 1 identical zone AND >= 1 diverged zone AND P <= A_MAX_P; patterns
     ends_identical_middle_diverged (diverged zone with an identical zone on each side), diverged_island_side (diverged
     zone with an identical zone on one side only), identical_island (identical zone with diverged zones on both sides).
     class B cassette_replaced: a `replaced` block with an identical zone on each side of it.
  5. Genes (class A / B loci): context genes overlapping a zone by >= GENE_ZONE_OVERLAP bp, Pfam 36 (hmmsearch --cut_ga,
     cached as ab_pfam.domtbl), mobility class from mob.domtbl (bench/cpr_elements/pattern_common.classify_protein);
     codon positions of the mismatches of the diverged zones inside complete genes (share at position 3 expected 1/3
     for no selection, well above 0.5 for an old allele under purifying selection).

Outputs (out dir)
  loci.tsv     one row per kept (non-self) locus. Columns: rec, record_uid, genome_id, rec_phylum/class/genus, type,
               side, class_in_element, cluster, element_len; qname, kind, q_genome, q_host_group, q_phylum/class/genus,
               q_sample, strand, q_start/q_end (1-based closed on the query), n_pieces, el_first/el_last (first / last
               aligned ELEMENT coordinate, 1-based), coverage (aligned columns / element_len), n_aligned, n_mismatch,
               identity (1 - k / n_aligned), n_small_indels, L_max, neglog10_p, identical (k = 0), n_identical_zones,
               identical_bp, n_diverged_zones, diverged_bp, diverged_identity (pooled), n_replaced / n_absent_in_query /
               n_extra_in_query / n_other_blocks, left_flank_aln / left_flank_ident / right_flank_aln /
               right_flank_ident, same_site (both flanks >= 500 aligned; 0 for kind indel), same_site_allele,
               same_genome, same_sample, same_genus, cross_group (query not CPR), same_cluster (query is a record of
               the same cluster), call_A, pattern_A, call_B, diverged_pos3_share, diverged_genic_mismatches.
  zones.tsv    class A / B loci: one row per zone and per internal unaligned block (zone_type identical / diverged /
               other / replaced / absent_in_query / extra_in_query); ELEMENT coordinates, aligned columns,
               mismatches, identity, query length (blocks), genes (protein[mobility class]:pfam,pfam joined by ;).
  windows.tsv  class A / B loci: 100 bp windows over the element (aligned columns, mismatches), figure input.
  records.tsv  one row per CPR record; clusters.tsv per element cluster with a class A / B record; summary.tsv counts.
  ab_pfam.domtbl, ab_proteins.faa : Pfam search of the proteins of the records with a class A / B locus.
"""
import argparse
import bisect
import collections
import csv
import math
import multiprocessing as mp
import os
import re
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cpr_elements"))

# ---------------------------------------------------------------- thresholds
MIN_LINE_TSPAN = 300          # PAF lines with a smaller target span are dropped before grouping
LOCUS_QGAP = 20000            # a line joins a locus when its query start <= locus query end + this
CHAIN_OVERLAP = 50            # overlap allowed between consecutive chain pieces
MIN_ELEMENT_COVER = 1500      # a locus with fewer aligned element columns (cheap span test first, then exact) is dropped
SMALL_INDEL = 50              # indels shorter than this are no differences and do not break runs
IDENT_RUN_MIN = 1000          # identical zone = mismatch-free run of at least this many aligned columns
DIV_MIN_COLS = 500            # diverged zone: aligned columns
DIV_MIN_MM = 15               # diverged zone: mismatches
DIV_MAX_IDENT = 0.98          # diverged zone: identity
A_MAX_P = 1e-6                # class A: max-spacing test p-value
BLOCK_BIG = 200               # replaced / absent / extra block size
BLOCK_SMALL = 50
SAME_SITE_FLANK = 500         # aligned bases in each flank for same_site
SELF_WINDOW = 1000            # self test: the locus must overlap [start - left_flank - W, end + right_flank + W]
GENE_ZONE_OVERLAP = 150       # gene overlap with a zone to be reported
WINDOW = 100                  # window of the identity strip
NEGLOG_CAP = 300.0
CHUNKS_PER_PROC = 60

# ---------------------------------------------------------------- cs parsing
CS_RE = re.compile(r":([0-9]+)|\*([a-zA-Z])([a-zA-Z])|\+([A-Za-z]+)|-([A-Za-z]+)|=([A-Za-z]+)")


def parse_cs(cs, t0):
    """Short cs string -> list of ops (kind, target 0-based position, length). Kinds: M match run, X mismatch,
    D deleted target bases, I bases inserted in the query after target base (pos - 1); I carries pos = the target
    position of the next base, so the insertion lies between pos - 1 and pos."""
    ops = []
    t = t0
    for m in CS_RE.finditer(cs):
        g = m.groups()
        if g[0] is not None:
            n = int(g[0])
            ops.append(("M", t, n))
            t += n
        elif g[1] is not None:
            ops.append(("X", t, 1))
            t += 1
        elif g[3] is not None:
            ops.append(("I", t, len(g[3])))
        elif g[4] is not None:
            ops.append(("D", t, len(g[4])))
            t += len(g[4])
        else:
            n = len(g[5])
            ops.append(("M", t, n))
            t += n
    return ops, t


def runs_of(mask):
    """Maximal True runs of a boolean array -> (starts, ends exclusive)."""
    if len(mask) == 0:
        return np.zeros(0, int), np.zeros(0, int)
    d = np.diff(np.concatenate(([0], mask.astype(np.int8), [0])))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)


def tax_part(tax, p):
    m = re.search(r"(?:^|;)" + p + r"__([^;]*)", tax or "")
    return m.group(1).strip() if m else ""


# ---------------------------------------------------------------- chain
def best_chain(pieces, strand):
    """pieces: list of (qs, qe, ts, te, ...) 0-based half-open. Largest summed target length colinear chain."""
    pcs = sorted(pieces, key=lambda p: (p[2], p[3]))
    if len(pcs) > 4000:
        pcs = sorted(sorted(pcs, key=lambda p: -(p[3] - p[2]))[:4000], key=lambda p: (p[2], p[3]))
    n = len(pcs)
    best = [0] * n
    prev = [-1] * n
    for j in range(n):
        qsj, qej, tsj, tej = pcs[j][:4]
        bj, pj = tej - tsj, -1
        for i in range(j):
            qsi, qei, tsi, tei = pcs[i][:4]
            if tej <= tei or tsj < tei - CHAIN_OVERLAP:
                continue
            if strand == "+":
                if qsj < qei - CHAIN_OVERLAP:
                    continue
            else:
                if qej > qsi + CHAIN_OVERLAP:
                    continue
            v = best[i] + tej - max(tsj, tei)
            if v > bj:
                bj, pj = v, i
        best[j], prev[j] = bj, pj
    j = max(range(n), key=lambda x: best[x])
    ch = []
    while j >= 0:
        ch.append(pcs[j])
        j = prev[j]
    return ch[::-1]


def chain_cover(chain, a, b):
    """Target bases of the chain inside [a, b) (overlaps counted once)."""
    cov, cut = 0, -1
    for p in chain:
        s, e = max(p[2], cut, a), min(p[3], b)
        if e > s:
            cov += e - s
        cut = max(cut, p[3])
    return cov


# ---------------------------------------------------------------- profile
def build_profile(chain, strand, tlen):
    """Per-base state array (0 uncovered, 1 match, 2 mismatch, 3 deleted), insertions [(pos0 of the base before, len)],
    gaps between consecutive pieces [(target start, target end, query length)]."""
    st = np.zeros(tlen, np.int8)
    ins, gaps = [], []
    cut = None
    prev = None
    for p in chain:
        qs, qe, ts, te, line = p[:5]
        cs = line[line.rfind("\tcs:Z:") + 6:].split("\t")[0].rstrip("\n")
        ops, tend = parse_cs(cs, ts)
        c0 = ts if cut is None else max(ts, cut)
        for kind, t, n in ops:
            if kind == "M":
                s, e = max(t, c0), min(t + n, tlen)
                if e > s:
                    st[s:e] = 1
            elif kind == "X":
                if t >= c0 and t < tlen:
                    st[t] = 2
            elif kind == "D":
                s, e = max(t, c0), min(t + n, tlen)
                if e > s:
                    st[s:e] = 3
            else:
                if t - 1 >= c0 and t <= tlen:
                    ins.append((t - 1, n))
        if prev is not None:
            pq = (qs - prev[1]) if strand == "+" else (prev[0] - qe)
            gaps.append((prev[3], max(ts, prev[3]), max(0, pq)))
        cut = te if cut is None else max(cut, te)
        prev = p
    return st, ins, gaps


def analyse(st, ins, gaps, a, b, left_flank):
    """Zone analysis of the element [a, b) (0-based half-open context positions). Pure function of the profile."""
    e = st[a:b]
    n = len(e)
    aligned = (e == 1) | (e == 2)
    mism = e == 2
    n_al, k = int(aligned.sum()), int(mism.sum())
    # deletions and insertions
    ds, de = runs_of(e == 3)
    brk = (e == 2) | (e == 0)
    n_small = 0
    for s, t in zip(ds, de):
        if t - s >= SMALL_INDEL:
            brk[s:t] = True
        else:
            n_small += 1
    neutral = (e == 3) & ~brk
    ibr = np.zeros(n + 1, np.int64)
    blocks = []                                             # (kind, start, end, query_len) element 0-based half-open
    for s, t in zip(ds, de):
        if t - s >= BLOCK_BIG:
            blocks.append(("absent_in_query", int(s), int(t), 0))
    for p, ln in ins:
        if a <= p < b - 1:
            if ln >= SMALL_INDEL:
                ibr[p - a] += 1
            else:
                n_small += 1
            if ln >= BLOCK_BIG:
                blocks.append(("extra_in_query", p - a, p - a + 1, ln))
    cc = np.concatenate(([0], np.cumsum(ibr[:n])))
    for (gs, ge, ql) in gaps:
        tl = max(0, min(ge, b) - max(gs, a))
        inside = tl > 0 or (a < gs < b)
        if not inside:
            continue
        if tl >= BLOCK_BIG and ql >= BLOCK_BIG:
            kd = "replaced"
        elif tl >= BLOCK_BIG and ql < BLOCK_SMALL:
            kd = "absent_in_query"
        elif ql >= BLOCK_BIG and tl < BLOCK_SMALL:
            kd = "extra_in_query"
        else:
            kd = "other"
        blocks.append((kd, max(gs, a) - a, max(min(ge, b) - a, max(gs, a) - a), ql))
    # mismatch-free runs
    idx = np.flatnonzero(~neutral)
    good = e[idx] == 1
    runs = []
    if len(idx):
        bnd = np.zeros(len(idx), bool)                       # boundary between compact k-1 and k
        if len(idx) > 1:
            bnd[1:] = (cc[idx[1:]] - cc[idx[:-1]]) > 0
        st_flag = good & np.concatenate(([True], ~good[:-1])) | (good & bnd)
        sk = np.flatnonzero(st_flag)
        if len(sk):
            rid = np.cumsum(st_flag) - 1
            cnt = np.bincount(rid[good], minlength=len(sk))
            for kk, ln in zip(sk, cnt):
                runs.append((int(idx[kk]), int(idx[kk + ln - 1]), int(ln)))
    L_max = max((r[2] for r in runs), default=0)
    if k == 0:
        nlp, identical = 0.0, 1
    else:
        x = 1 - L_max / n_al if n_al else 1.0
        if x <= 0:
            nlp = NEGLOG_CAP
        else:
            nlp = -(math.log10(k + 1) + k * math.log10(x))
            nlp = min(NEGLOG_CAP, max(0.0, nlp))
        identical = 0
    idz = [(r[0], r[1], r[2]) for r in runs if r[2] >= IDENT_RUN_MIN]
    cal = np.concatenate(([0], np.cumsum(aligned)))
    cmm = np.concatenate(([0], np.cumsum(mism)))
    zones = []                                               # (type, s, e_excl, aligned, mm, ident)
    prev = 0
    for (s, t, ln) in idz:
        if s > prev:
            zones.append(("other", prev, s))
        zones.append(("identical", s, t + 1))
        prev = t + 1
    if prev < n:
        zones.append(("other", prev, n))
    zrows = []
    for kd, s, t in zones:
        al = int(cal[t] - cal[s])
        mm = int(cmm[t] - cmm[s])
        if kd == "other" and al == 0:
            continue
        idn = (1 - mm / al) if al else float("nan")
        if kd == "other" and al >= DIV_MIN_COLS and mm >= DIV_MIN_MM and idn <= DIV_MAX_IDENT:
            kd = "diverged"
        zrows.append((kd, s, t, al, mm, idn))
    idl = [z for z in zrows if z[0] == "identical"]
    dvl = [z for z in zrows if z[0] == "diverged"]
    pats = []
    if idl and dvl and nlp >= -math.log10(A_MAX_P):
        if any(any(i[2] <= d[1] for i in idl) and any(i[1] >= d[2] for i in idl) for d in dvl):
            pats.append("ends_identical_middle_diverged")
        if any(any(i[2] <= d[1] for i in idl) != any(i[1] >= d[2] for i in idl) for d in dvl):
            pats.append("diverged_island_side")
        if any(any(d[2] <= i[1] for d in dvl) and any(d[1] >= i[2] for d in dvl) for i in idl):
            pats.append("identical_island")
    call_a = int(bool(pats))
    reps = [bl for bl in blocks if bl[0] == "replaced"]
    call_b = int(any(any(i[2] <= r[1] for i in idl) and any(i[1] >= r[2] for i in idl) for r in reps))
    cnt = collections.Counter(bl[0] for bl in blocks)
    dv_al = sum(z[3] for z in dvl)
    dv_mm = sum(z[4] for z in dvl)
    return dict(n_al=n_al, k=k, n_small=n_small, L_max=L_max, nlp=nlp, identical=identical, idz=idl, dvz=dvl, zones=zrows,
                blocks=blocks, bcount=cnt, identical_bp=sum(z[3] for z in idl), diverged_bp=dv_al,
                diverged_identity=(1 - dv_mm / dv_al) if dv_al else float("nan"), call_A=call_a,
                pattern_A=";".join(pats) if pats else "", call_B=call_b)


# ---------------------------------------------------------------- selftest
def selftest():
    ops, t = parse_cs(":3*ag+ccc:2-tt:1", 10)
    assert ops == [("M", 10, 3), ("X", 13, 1), ("I", 14, 3), ("M", 14, 2), ("D", 16, 2), ("M", 18, 1)], ops
    assert t == 19
    # element = 6000 columns: identical 2000 | diverged 2000 (every 20th column mismatching) | identical 2000
    st = np.ones(6000 + 200, np.int8)
    a, b = 100, 6100
    st[a + 2000:a + 4000:20] = 2
    r = analyse(st, [(a + 500, 3)], [], a, b, 100)
    assert r["call_A"] == 1 and r["pattern_A"] == "ends_identical_middle_diverged", r["pattern_A"]
    assert r["k"] == 100 and r["L_max"] > 1900 and r["nlp"] > 15
    assert len(r["idz"]) == 2 and len(r["dvz"]) == 1 and r["n_small"] == 1
    # uniformly spread mismatches give no identical zone; 60 bp insertion splits a run, 30 bp deletion does not
    st2 = np.ones(3200, np.int8)
    st2[100:3100:40] = 2
    assert analyse(st2, [], [], 100, 3100, 100)["call_A"] == 0
    st3 = np.ones(3200, np.int8)
    st3[1500:1530] = 3
    r3 = analyse(st3, [(2500, 60)], [], 100, 3100, 100)
    assert r3["identical"] == 1 and len(r3["idz"]) == 1 and r3["L_max"] == 2371 and r3["n_small"] == 1, r3["L_max"]
    # a replaced block (300 target bp / 320 query bp) between identical zones is class B
    st4 = np.ones(5000, np.int8)
    st4[2000:2300] = 0
    r4 = analyse(st4, [], [(2000, 2300, 320)], 100, 4900, 100)
    assert r4["call_B"] == 1 and r4["bcount"]["replaced"] == 1, (r4["call_B"], r4["bcount"])
    print("selftest ok")


# ---------------------------------------------------------------- globals shared by fork
G = {}


def load_inputs(O, S):
    ctx = {}
    for r in csv.DictReader(open(f"{O}/input/cpr_contexts.tsv"), delimiter="\t"):
        for c in ("start", "end", "left_flank", "element_len", "right_flank"):
            r[c] = int(r[c])
        r["tlen"] = r["left_flank"] + r["element_len"] + r["right_flank"]
        r["phylum"], r["class"], r["genus"] = (tax_part(r["taxonomy"], "p"), tax_part(r["taxonomy"], "c"),
                                               tax_part(r["taxonomy"], "g"))
        ctx[r["rec"]] = r
    qinfo = {}
    for r in csv.DictReader(open(f"{O}/input/queries.tsv"), delimiter="\t"):
        r["phylum"], r["class"], r["genus"] = (tax_part(r["taxonomy"], "p"), tax_part(r["taxonomy"], "c"),
                                               tax_part(r["taxonomy"], "g"))
        qinfo[r["qname"]] = r
    genes = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{S}/context_genes.tsv"), delimiter="\t"):
        if r["rec"] in ctx and r["class"] != "flank":      # flank_edge / in_element genes touch the element
            genes[r["rec"]].append((r["protein"], int(r["start"]), int(r["end"]), r["strand"], int(r["partial"]),
                                    int(r["aa_len"])))
    uid2clu = collections.defaultdict(set)
    for r in ctx.values():
        uid2clu[r["record_uid"]].add(r["cluster"])
    G.update(ctx=ctx, qinfo=qinfo, genes=genes, uid2clu=uid2clu)


def query_uid(qname):
    """indel|<uid>[|removed|inserted] -> (uid, side or '')."""
    s = qname[len("indel|"):]
    for sd in ("removed", "inserted"):
        if s.endswith("|" + sd):
            return s[:-len(sd) - 1], sd
    return s, ""


def genome_context(c):
    """True when the context is the genome sequence itself (DEL, REP removed side)."""
    return c["type"] == "DEL" or (c["type"] == "REP" and c["side"] == "removed")


def site_window_overlap(c, q0, q1):
    return q0 <= c["end"] + c["right_flank"] + SELF_WINDOW and q1 >= c["start"] - c["left_flank"] - SELF_WINDOW


def is_self(c, qn, qi, q0, q1):
    if qi["kind"] == "genome":
        return qi["genome_id"] == c["genome_id"] and genome_context(c) and site_window_overlap(c, q0, q1)
    if qi["kind"] == "indel":
        uid, sd = query_uid(qn)
        return uid == c["record_uid"] and (sd == "" or sd == c["side"])
    return False


def allele_of_same_site(c, qn, qi, q0, q1):
    if qi["kind"] == "genome":
        return qi["genome_id"] == c["genome_id"] and not genome_context(c) and site_window_overlap(c, q0, q1)
    if qi["kind"] == "indel":
        uid, sd = query_uid(qn)
        return uid == c["record_uid"] and sd != "" and sd != c["side"]
    return False


def codon_stats(genes, left, st, zones, a):
    """Mismatches of the diverged zones inside complete genes by codon position."""
    cnt = [0, 0, 0]
    for z in zones:
        if z[0] != "diverged":
            continue
        pos = np.flatnonzero(st[a + z[1]:a + z[2]] == 2) + a + z[1] + 1       # 1-based context positions
        used = np.zeros(len(pos), bool)
        for (pid, gs, ge, strand, partial, aa) in genes:
            if partial:
                continue
            cs_, ce_ = gs + left, ge + left
            sel = (pos >= cs_) & (pos <= ce_) & ~used
            if not sel.any():
                continue
            used |= sel
            pp = pos[sel]
            cod = ((pp - cs_) % 3) if strand == "+" else ((ce_ - pp) % 3)
            for c in range(3):
                cnt[c] += int((cod == c).sum())
    return cnt


def window_profile(st, a, b):
    e = st[a:b]
    out = []
    for w in range(0, len(e), WINDOW):
        x = e[w:w + WINDOW]
        out.append((w + 1, int(((x == 1) | (x == 2)).sum()), int((x == 2).sum())))
    return out


def process_query(qn, lines):
    ctx, qinfo = G["ctx"], G["qinfo"]
    qi = qinfo.get(qn)
    if qi is None:
        return [], collections.Counter()
    groups = collections.defaultdict(list)
    for ln in lines:
        f = ln.split("\t", 12)
        if len(f) < 13:
            continue
        ts, te = int(f[7]), int(f[8])
        if te - ts < MIN_LINE_TSPAN or "\tcs:Z:" not in ln:
            continue
        groups[(f[5], f[4])].append((int(f[2]), int(f[3]), ts, te, ln))
    res, selfc = [], collections.Counter()
    for (rec, strand), pcs in groups.items():
        c = ctx.get(rec)
        if c is None:
            continue
        a, b = c["left_flank"], c["left_flank"] + c["element_len"]
        pcs.sort()
        loci, cur, qend = [], [], -1
        for p in pcs:
            if cur and p[0] > qend + LOCUS_QGAP:
                loci.append(cur)
                cur, qend = [], -1
            cur.append(p)
            qend = max(qend, p[1])
        if cur:
            loci.append(cur)
        for lp in loci:
            chain = best_chain(lp, strand)
            if chain_cover(chain, a, b) < MIN_ELEMENT_COVER:
                continue
            # the span test above is cheap; a PAF line may bridge a deleted element (cg D), so the aligned bases decide
            st, ins, gaps = build_profile(chain, strand, c["tlen"])
            an = analyse(st, ins, gaps, a, b, a)
            if an["n_al"] < MIN_ELEMENT_COVER:
                continue
            q0 = min(p[0] for p in chain) + 1
            q1 = max(p[1] for p in chain)
            if is_self(c, qn, qi, q0, q1):
                selfc[rec] += 1
                continue
            res.append(locus_row(c, qn, qi, strand, chain, q0, q1, st, an))
    return res, selfc


def locus_row(c, qn, qi, strand, chain, q0, q1, st, an):
    a, b = c["left_flank"], c["left_flank"] + c["element_len"]
    e = st[a:b]
    al_pos = np.flatnonzero((e == 1) | (e == 2))
    lf, rf = st[:a], st[b:]
    lfa, rfa = int(((lf == 1) | (lf == 2)).sum()), int(((rf == 1) | (rf == 2)).sum())
    lfi = 1 - (lf == 2).sum() / lfa if lfa else float("nan")
    rfi = 1 - (rf == 2).sum() / rfa if rfa else float("nan")
    same_site = int(qi["kind"] != "indel" and lfa >= SAME_SITE_FLANK and rfa >= SAME_SITE_FLANK)
    same_genome = int(qi["genome_id"] == c["genome_id"])
    same_sample = int(bool(qi["sample"]) and qi["sample"] == c["sample"])
    same_genus = int(bool(qi["genus"]) and qi["genus"] == c["genus"])
    cross = int(qi["host_group"] != "CPR")
    same_cluster = 0
    if qi["kind"] == "indel":
        same_cluster = int(c["cluster"] in G["uid2clu"].get(query_uid(qn)[0], ()))
    row = dict(rec=c["rec"], record_uid=c["record_uid"], genome_id=c["genome_id"], rec_phylum=c["phylum"],
               rec_class=c["class"], rec_genus=c["genus"], type=c["type"], side=c["side"],
               class_in_element=c["class_in_element"], cluster=c["cluster"], element_len=c["element_len"],
               qname=qn, kind=qi["kind"], q_genome=qi["genome_id"], q_host_group=qi["host_group"],
               q_phylum=qi["phylum"], q_class=qi["class"], q_genus=qi["genus"], q_sample=qi["sample"], strand=strand,
               q_start=q0, q_end=q1, n_pieces=len(chain),
               el_first=int(al_pos[0]) + 1 if len(al_pos) else 0, el_last=int(al_pos[-1]) + 1 if len(al_pos) else 0,
               coverage=an["n_al"] / c["element_len"], n_aligned=an["n_al"], n_mismatch=an["k"],
               identity=(1 - an["k"] / an["n_al"]) if an["n_al"] else float("nan"), n_small_indels=an["n_small"],
               L_max=an["L_max"], neglog10_p=an["nlp"], identical=an["identical"], n_identical_zones=len(an["idz"]),
               identical_bp=an["identical_bp"], n_diverged_zones=len(an["dvz"]), diverged_bp=an["diverged_bp"],
               diverged_identity=an["diverged_identity"], n_replaced=an["bcount"]["replaced"],
               n_absent_in_query=an["bcount"]["absent_in_query"], n_extra_in_query=an["bcount"]["extra_in_query"],
               n_other_blocks=an["bcount"]["other"], left_flank_aln=lfa, left_flank_ident=lfi, right_flank_aln=rfa,
               right_flank_ident=rfi, same_site=same_site,
               same_site_allele=int(allele_of_same_site(c, qn, qi, q0, q1)), same_genome=same_genome,
               same_sample=same_sample, same_genus=same_genus, cross_group=cross, same_cluster=same_cluster,
               call_A=an["call_A"], pattern_A=an["pattern_A"], call_B=an["call_B"], diverged_pos3_share=float("nan"),
               diverged_genic_mismatches=0)
    extra = None
    if an["call_A"] or an["call_B"]:
        cnt = codon_stats(G["genes"].get(c["rec"], []), a, st, an["zones"], a)
        tot = sum(cnt)
        row["diverged_genic_mismatches"] = tot
        row["diverged_pos3_share"] = cnt[2] / tot if tot else float("nan")
        zr = [dict(zone_type=z[0], s=z[1] + 1, e=z[2], al=z[3], mm=z[4], ident=z[5], qlen="") for z in an["zones"]]
        for bl in an["blocks"]:
            zr.append(dict(zone_type=bl[0], s=bl[1] + 1, e=max(bl[2], bl[1] + 1),
                           al=0, mm=0, ident=float("nan"), qlen=bl[3]))
        extra = dict(zones=zr, windows=window_profile(st, a, b), codon=cnt)
    return row, extra


def run_chunk(args):
    path, b0, b1 = args
    out, selfc = [], collections.Counter()
    n = 0
    with open(path, "rb") as fh:
        fh.seek(b0)
        pos = b0
        cur, lines = None, []
        while pos < b1:
            raw = fh.readline()
            if not raw:
                break
            pos += len(raw)
            if not raw.endswith(b"\n"):
                break                                       # incomplete last line of a file still being written
            ln = raw.decode()
            qn = ln[:ln.index("\t")]
            n += 1
            if qn != cur:
                if cur is not None:
                    r, s = process_query(cur, lines)
                    out += r
                    selfc.update(s)
                cur, lines = qn, []
            lines.append(ln)
        if cur is not None:
            r, s = process_query(cur, lines)
            out += r
            selfc.update(s)
    return out, selfc, n


def boundaries(path, nchunks):
    size = os.path.getsize(path)
    bs = [0]
    with open(path, "rb") as fh:
        for i in range(1, nchunks):
            off = size * i // nchunks
            if off <= bs[-1]:
                continue
            fh.seek(off)
            fh.readline()
            p = fh.tell()
            ln = fh.readline()
            if not ln:
                break
            q0 = ln[:ln.index(b"\t")]
            while True:
                p2 = fh.tell()
                ln = fh.readline()
                if not ln:
                    p2 = size
                    break
                if ln[:ln.index(b"\t")] != q0:
                    break
            if p2 > bs[-1]:
                bs.append(p2)
    bs.append(size)
    return sorted(set(bs))


# ---------------------------------------------------------------- Pfam and gene annotation
def run_pfam(recs, S, outdir, ctx):
    need = set()
    faa = f"{outdir}/ab_proteins.faa"
    keep = False
    with open(f"{S}/context_proteins.faa") as fi, open(faa, "w") as fo:
        for line in fi:
            if line[0] == ">":
                pid = line[1:].split()[0]
                keep = pid.split("_")[0] in recs
                if keep:
                    need.add(pid)
            if keep:
                fo.write(line)
    dom = f"{outdir}/ab_pfam.domtbl"
    idsf = f"{outdir}/ab_proteins.ids"
    have = set(open(idsf).read().split()) if os.path.exists(idsf) and os.path.exists(dom) else set()
    if not need <= have:
        subprocess.run(["/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmsearch", "--cut_ga", "--cpu", "8", "--domtblout", dom,
                        "-o", "/dev/null", "/shared/db/pfam/36/Pfam-A.hmm", faa], check=True)
        open(idsf, "w").write("\n".join(sorted(need)))
    hits = collections.defaultdict(list)
    for line in open(dom):
        if line[0] == "#":
            continue
        f = line.split()
        hits[f[0]].append((float(f[13]), int(f[17]), int(f[18]), f[3]))
    pf = {}
    for pid, hs in hits.items():
        hs.sort(reverse=True)
        kept = []
        for sc, s, e, nm in hs:
            if all(e < k[1] or s > k[2] for k in kept):
                kept.append((sc, s, e, nm))
        pf[pid] = ",".join(k[3] for k in sorted(kept, key=lambda x: x[1]))
    return pf


def mobility_classes(S, recs):
    from pattern_common import classify_protein
    doms = collections.defaultdict(set)
    for line in open(f"{S}/mob.domtbl"):
        if line[0] != "#":
            f = line.split(None, 4)
            if f[0].split("_")[0] in recs:
                doms[f[0]].add(f[3])
    mob = {}
    for pid, d in doms.items():
        # aa length is only needed for the Resolvase-only rule; the gene table gives it
        mob[pid] = d
    return mob, classify_protein


def gene_label(g, pf, mobd, classify, cache):
    pid = g[0]
    d = sorted(mobd.get(pid, ()))
    ssr, tyr, isf = classify(d, g[5])
    cls = "LSR" if ssr in ("LSR", "LSR_fragment") else "small_SR" if ssr else "tyrosine_recombinase" if tyr else \
        "IS_transposase" if isf else ""
    cache[pid] = cls
    return f"{pid}{'[' + cls + ']' if cls else ''}:{pf.get(pid, '-')}"


def genes_in(rec, s, e, genes):
    """Genes of the record overlapping the ELEMENT interval [s, e] by >= GENE_ZONE_OVERLAP bp."""
    out = []
    for g in genes.get(rec, []):
        ov = min(e, g[2]) - max(s, g[1]) + 1
        if ov >= GENE_ZONE_OVERLAP:
            out.append((g, ov))
    return out


# ---------------------------------------------------------------- main
LOCI_COLS = ["rec", "record_uid", "genome_id", "rec_phylum", "rec_class", "rec_genus", "type", "side", "class_in_element",
             "cluster", "element_len", "qname", "kind", "q_genome", "q_host_group", "q_phylum", "q_class", "q_genus",
             "q_sample", "strand", "q_start", "q_end", "n_pieces", "el_first", "el_last", "coverage", "n_aligned",
             "n_mismatch", "identity", "n_small_indels", "L_max", "neglog10_p", "identical", "n_identical_zones",
             "identical_bp", "n_diverged_zones", "diverged_bp", "diverged_identity", "n_replaced", "n_absent_in_query",
             "n_extra_in_query", "n_other_blocks", "left_flank_aln", "left_flank_ident", "right_flank_aln",
             "right_flank_ident", "same_site", "same_site_allele", "same_genome", "same_sample", "same_genus",
             "cross_group", "same_cluster", "call_A", "pattern_A", "call_B", "diverged_pos3_share",
             "diverged_genic_mismatches"]


def fmt(v):
    if isinstance(v, float):
        return "NA" if v != v else f"{v:.6g}"
    return str(v)


def best_key(r):
    return (r["neglog10_p"], r["diverged_bp"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("O", nargs="?")
    ap.add_argument("S", nargs="?")
    ap.add_argument("paf", nargs="?")
    ap.add_argument("out", nargs="?")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
        return
    O, S, paf, out = a.O, a.S, a.paf, a.out
    os.makedirs(out, exist_ok=True)
    load_inputs(O, S)
    ctx = G["ctx"]
    nproc = min(a.procs, 8)
    bs = boundaries(paf, max(1, nproc * CHUNKS_PER_PROC) if os.path.getsize(paf) > 50_000_000 else 4)
    tasks = [(paf, bs[i], bs[i + 1]) for i in range(len(bs) - 1)]
    print(f"{len(tasks)} chunks, {nproc} procs", flush=True)
    selfc = collections.Counter()
    nl = 0
    per = {r: collections.Counter() for r in ctx}
    best = {}
    ab = []                                                  # (row, extra) of class A / B loci
    fo = open(f"{out}/loci.tsv", "w")
    fo.write("\t".join(LOCI_COLS) + "\n")
    with mp.Pool(nproc) as pool:
        for i, (res, sc, n) in enumerate(pool.imap_unordered(run_chunk, tasks)):
            nl += n
            selfc.update(sc)
            for row, extra in res:
                fo.write("\t".join(fmt(row[c]) for c in LOCI_COLS) + "\n")
                p = per[row["rec"]]
                for pre, ok in (("", True), ("x_", row["cross_group"] == 1), ("g_", row["same_genome"] == 0)):
                    if not ok:
                        continue
                    p[pre + "n"] += 1
                    p[pre + "ident"] += row["identical"]
                    p[pre + "diff"] += 1 - row["identical"]
                    p[pre + "A"] += row["call_A"]
                    p[pre + "B"] += row["call_B"]
                if row["call_A"]:
                    if row["rec"] not in best or best_key(row) > best_key(best[row["rec"]]):
                        best[row["rec"]] = row
                if extra is not None:
                    ab.append((row, extra))
            if i % 20 == 0:
                print(f"chunk {i + 1}/{len(tasks)} lines {nl} AB loci {len(ab)}", flush=True)
    fo.close()
    print(f"PAF lines {nl}; AB loci {len(ab)}", flush=True)
    write_ab_outputs(O, S, out, ab, per, best, selfc)


def write_ab_outputs(O, S, out, ab, per, best, selfc):
    ctx, genes = G["ctx"], G["genes"]
    abrecs = {r["rec"] for r, _ in ab}
    pf, mobd, classify, mcache = {}, {}, None, {}
    if abrecs:
        pf = run_pfam(abrecs, S, out, ctx)
        mobd, classify = mobility_classes(S, abrecs)

    def glabels(rec, s, e):
        return [(gene_label(g, pf, mobd, classify, mcache), g, ov) for g, ov in genes_in(rec, s, e, genes)]

    zf = open(f"{out}/zones.tsv", "w")
    zf.write("\t".join(["rec", "qname", "strand", "q_start", "q_end", "zone_type", "el_start", "el_end", "aligned_cols",
                        "mismatches", "identity", "query_len", "genes"]) + "\n")
    wf = open(f"{out}/windows.tsv", "w")
    wf.write("\t".join(["rec", "qname", "strand", "q_start", "el_window_start", "aligned", "mismatches"]) + "\n")
    for row, ex in ab:
        for z in ex["zones"]:
            gl = glabels(row["rec"], z["s"], z["e"]) if z["e"] >= z["s"] else []
            zf.write("\t".join(fmt(x) for x in [row["rec"], row["qname"], row["strand"], row["q_start"], row["q_end"],
                                                z["zone_type"], z["s"], z["e"], z["al"], z["mm"], z["ident"], z["qlen"],
                                                ";".join(g[0] for g in gl)]) + "\n")
        for w in ex["windows"]:
            wf.write("\t".join(fmt(x) for x in [row["rec"], row["qname"], row["strand"], row["q_start"], *w]) + "\n")
    zf.close()
    wf.close()
    # records.tsv
    cols = ["rec", "record_uid", "genome_id", "rec_class", "rec_genus", "type", "side", "class_in_element", "cluster",
            "element_len", "n_self_loci", "n_loci", "n_loci_identical", "n_loci_with_differences", "n_loci_A",
            "n_loci_B", "n_loci_A_cross_group", "n_loci_A_other_genome", "best_qname", "best_pattern", "best_identical_bp", "best_diverged_bp",
            "best_diverged_identity", "best_neglog10_p", "best_pos3_share", "best_same_site", "best_same_site_allele"]
    with open(f"{out}/records.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for rec, c in ctx.items():
            p = per[rec]
            b = best.get(rec)
            vals = [rec, c["record_uid"], c["genome_id"], c["class"], c["genus"], c["type"], c["side"],
                    c["class_in_element"], c["cluster"], c["element_len"], selfc[rec], p["n"], p["ident"], p["diff"],
                    p["A"], p["B"], p["x_A"], p["g_A"]]
            vals += [b["qname"], b["pattern_A"], b["identical_bp"], b["diverged_bp"], b["diverged_identity"],
                     b["neglog10_p"], b["diverged_pos3_share"], b["same_site"], b["same_site_allele"]] if b else [""] * 9
            f.write("\t".join(fmt(v) for v in vals) + "\n")
    # clusters.tsv
    clus = collections.defaultdict(list)
    for rec, c in ctx.items():
        clus[c["cluster"]].append(rec)
    ab_by_rec = collections.defaultdict(list)
    for row, ex in ab:
        ab_by_rec[row["rec"]].append((row, ex))
    ccols = ["cluster", "class_in_element", "n_records", "n_records_A", "n_records_B", "rep_element_len", "genomes",
             "taxonomy_classes", "best_rec", "best_record_uid", "best_qname", "best_pattern", "best_identical_bp",
             "best_diverged_bp", "best_diverged_identity", "best_neglog10_p", "best_pos3_share", "best_same_site",
             "best_same_site_allele", "best_cross_group", "diverged_zone_genes", "identical_zone_genes",
             "lsr_gene_location"]
    cl_rows = []
    for cl, recs in clus.items():
        nA = sum(1 for r in recs if per[r]["A"])
        nB = sum(1 for r in recs if per[r]["B"])
        if not (nA or nB):
            continue
        rep = ctx.get(cl, ctx[recs[0]])
        cand = [(row, ex) for r in recs for row, ex in ab_by_rec.get(r, []) if row["call_A"]]
        if cand:
            row, ex = max(cand, key=lambda t: best_key(t[0]))
        else:
            row, ex = max(((row, ex) for r in recs for row, ex in ab_by_rec.get(r, [])), key=lambda t: best_key(t[0]))
        dz = [z for z in ex["zones"] if z["zone_type"] == "diverged"]
        iz = [z for z in ex["zones"] if z["zone_type"] == "identical"]
        dg = sorted({x[0] for z in dz for x in glabels(row["rec"], z["s"], z["e"])})
        ig = sorted({x[0] for z in iz for x in glabels(row["rec"], z["s"], z["e"])})
        lsr_loc = lsr_location(row, ex, genes, mobd, classify)
        cl_rows.append([cl, rep["class_in_element"], len(recs), nA, nB, rep["element_len"],
                        ";".join(sorted({ctx[r]["genome_id"] for r in recs})),
                        ";".join(sorted({ctx[r]["class"] for r in recs})), row["rec"], row["record_uid"], row["qname"],
                        row["pattern_A"], row["identical_bp"], row["diverged_bp"], row["diverged_identity"],
                        row["neglog10_p"], row["diverged_pos3_share"], row["same_site"], row["same_site_allele"],
                        row["cross_group"], ";".join(dg), ";".join(ig), lsr_loc])
    with open(f"{out}/clusters.tsv", "w") as f:
        f.write("\t".join(ccols) + "\n")
        for r in sorted(cl_rows, key=lambda r: -float(r[15])):
            f.write("\t".join(fmt(v) for v in r) + "\n")
    # summary.tsv
    write_summary(out, ctx, per, clus)
    print("done", flush=True)


def lsr_location(row, ex, genes, mobd, classify):
    ids = [z for z in ex["zones"] if z["zone_type"] == "identical"]
    dv = [z for z in ex["zones"] if z["zone_type"] == "diverged"]
    locs = []
    for g in genes.get(row["rec"], []):
        if min(g[2], row["element_len"]) - max(g[1], 1) + 1 < GENE_ZONE_OVERLAP or not mobd.get(g[0]):
            continue
        ssr, _, _ = classify(sorted(mobd[g[0]]), g[5])
        if ssr not in ("LSR", "LSR_fragment"):
            continue
        oi = sum(max(0, min(g[2], z["e"]) - max(g[1], z["s"]) + 1) for z in ids)
        od = sum(max(0, min(g[2], z["e"]) - max(g[1], z["s"]) + 1) for z in dv)
        inn, dd = oi >= GENE_ZONE_OVERLAP, od >= GENE_ZONE_OVERLAP
        locs.append("both" if inn and dd else "identical" if inn else "diverged" if dd else "neither")
    return ";".join(locs) if locs else "no_LSR_gene"


def write_summary(out, ctx, per, clus):
    classes = sorted({c["class_in_element"] for c in ctx.values()})
    rows = []
    for cls in classes + ["all"]:
        for sz_lab, sz in (("all", 0), (">=2kb", 2000), (">=5kb", 5000)):
            for lf, pre in (("all_loci", ""), ("cross_group_loci", "x_"), ("other_genome_loci", "g_")):
                recs = [r for r, c in ctx.items() if (cls == "all" or c["class_in_element"] == cls) and
                        c["element_len"] >= sz]
                def has(k):
                    return [r for r in recs if per[r][pre + k] > 0]
                cl_all = {ctx[r]["cluster"] for r in recs}
                cl_a = {ctx[r]["cluster"] for r in has("A")}
                cl_b = {ctx[r]["cluster"] for r in has("B")}
                rows.append([cls, sz_lab, lf, len(recs), len(has("n")), len(has("diff")), len(has("A")), len(has("B")),
                             len(cl_all), len(cl_a), len(cl_b)])
    with open(f"{out}/summary.tsv", "w") as f:
        f.write("\t".join(["class_in_element", "element_size", "loci", "records", "records_with_locus",
                           "records_with_differences", "records_A", "records_B", "clusters", "clusters_A",
                           "clusters_B"]) + "\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
