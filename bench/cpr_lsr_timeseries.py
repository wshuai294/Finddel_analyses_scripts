#!/usr/bin/env python
"""Time-series census of CPR long InDels / LSR elements in the Madison activated-sludge metagenomes.

Interpreter: /home/shuaiw/miniconda3/envs/sv_bench/bin/python (pysam, pandas, numpy, scipy, edlib).
mappy is NOT in that env, so the check "does a clip match the record's inserted sequence" uses edlib
(HW alignment of the 300 bp of clip next to the junction against the matching 600 bp end of the record sequence,
edit distance <= 10 %) instead of mappy.

Sub-commands (all outputs under <root>, or --out-dir):
  sites    sites.tsv: every release record and every LSR gene of the 33 CPR representatives
  census   census_records.tsv, census_lsr_genes.tsv, denovo_events.tsv, denovo_clips.fa  (per sample x site)
  stats    persistence.tsv, trajectories_records.tsv, trajectories_lsr_genes.tsv, stats_notes.txt

Coordinates: 1-based closed (start = first affected base, end = last; INS start = end = the base before the
insertion). Internally a "junction" is the 0-based boundary J between 1-based bases J and J + 1 (pysam 0-based
values get +1 once, when events are extracted). Left junction of a record = start - 1 | start (J = start - 1),
right junction = end | end + 1 (J = end); INS: both J = start.

Reads: alignments (primary + supplementary) with identity 1 - de >= --identity and an aligned span >= 300 bp.
"""
import argparse
import itertools
import math
import os
import re
import sys
import time
import pickle
from collections import defaultdict
from multiprocessing import Pool

import numpy as np
import pandas as pd

ROOT = "/groups/banfield/projects/multienv/findel/cpr_lsr_timeseries/2026-11-24"
COABUND = "/groups/banfield/projects/multienv/findel/cpr_host_coabundance/2026-11-24"
RELEASE = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-24"
REFFA = COABUND + "/refs/reference.fa"
GENES = "/groups/banfield/projects/multienv/findel/lsr_genome_census/2026-11-21/genes.tsv"

MIN_SEG = 300      # aligned segment length used at all
FLANK = 200        # ref-allele flank on both sides of a junction
EVT_MIN = 50       # CIGAR D / I that counts as an event near a junction
ALT_MIN = 200      # clip / D / I that counts as an alternative-allele break
JTOL = 50          # junction tolerance for alt breaks
SPLIT_QGAP = 100   # split-deletion partners: query gap
DN_MIN = 500       # de novo event size
CLIP_PIECE = 300   # bases of clip next to the junction tested against the record sequence
CLIP_ID = 0.90


# ----------------------------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------------------------
def parse_sample(s):
    m = re.match(r"madison_(\d\d)(\d\d)(\d\d)([a-z]?)", s)
    return "20%s-%s-%s" % (m.group(1), m.group(2), m.group(3)) if m else s


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _qspan(r):
    """query interval of an alignment in read-forward orientation (hard clips counted)"""
    c = r.cigartuples
    qlen = sum(n for op, n in c if op in (0, 1, 4, 5, 7, 8))
    lead = c[0][1] if c[0][0] in (4, 5) else 0
    trail = c[-1][1] if c[-1][0] in (4, 5) else 0
    return (trail, qlen - lead) if r.is_reverse else (lead, qlen - trail)


def _ident(r):
    return 1.0 - r.get_tag("de") if r.has_tag("de") else 0.0


def read_fasta(path):
    d, k, buf = {}, None, []
    with open(path) as f:
        for l in f:
            if l[0] == ">":
                if k is not None:
                    d[k] = "".join(buf)
                k, buf = l[1:].strip().split()[0], []
            else:
                buf.append(l.strip())
    if k is not None:
        d[k] = "".join(buf)
    return d


def paths(a):
    out = a.out_dir or a.root
    os.makedirs(out, exist_ok=True)
    return out


# ----------------------------------------------------------------------------------------------------------------
# sites
# ----------------------------------------------------------------------------------------------------------------
def cmd_sites(a):
    out = paths(a)
    sp = pd.read_csv(f"{COABUND}/refs/species.tsv", sep="\t")
    cpr = set(sp[sp.is_cpr.astype(str) == "True"].representative)
    rec = pd.read_csv(f"{RELEASE}/complete_indels_ge500bp.tsv", sep="\t")
    rec = rec[rec.genome_id.isin(cpr)].copy()
    gn = pd.read_csv(GENES, sep="\t", usecols=range(16))
    gn = gn[gn.genome.isin(cpr) & gn.kind.isin(a.lsr_kinds.split(","))].copy()
    gn["begin"] = gn.begin.astype(int)
    gn["end"] = gn.end.astype(int)
    rows = []
    for _, r in rec.iterrows():
        g = gn[gn.genome == r.genome_id]
        inside = []
        if r["type"] in ("DEL", "REP"):
            inside = list(g[(g.begin >= r.start) & (g.end <= r.end)].gene)
        ann = " ".join(str(r.get(c, "")) for c in ("key_genes", "mobility_edge_gene"))
        lsr_annot = bool((r.get("n_integrase", 0) or 0) > 0 and re.search(r"Resolvase|Recombinase", ann))
        rows.append(dict(site_id=f"{r.genome_id}|{r.record_id}", genome=r.genome_id, site_kind="record",
                         record_id=r.record_id, type=r["type"], start=int(r.start), end=int(r.end),
                         removed_bp=r.removed_bp, inserted_bp=r.inserted_bp, event_bp=r.event_bp,
                         filter=r["filter"], sv_class=r.sv_class, key_genes=r.key_genes,
                         mobility_edge_gene=r.mobility_edge_gene, n_integrase=r.n_integrase,
                         own_af=r.af, own_support=r.support, own_sample=r["sample"],
                         lsr_gene_inside=";".join(inside), lsr_annot=lsr_annot,
                         has_lsr=bool(inside) or lsr_annot))
    for _, g in gn.iterrows():
        cont = ""
        sub = rec[(rec.genome_id == g.genome) & rec["type"].isin(["DEL", "REP"]) &
                  (rec.start <= g.begin) & (rec.end >= g.end)]
        if len(sub):
            cont = ";".join(sub.record_id)
        rows.append(dict(site_id=g.gene, genome=g.genome, site_kind="lsr_gene", record_id=cont,
                         type="LSR", start=g.begin, end=g.end, gene=g.gene, strand=g.strand, pfam=g.pfam,
                         at_tRNA=g.at_tRNA, tRNA=g.tRNA, tRNA_distance=g.tRNA_distance, kind=g.kind,
                         containing_record=cont))
    df = pd.DataFrame(rows)
    df.to_csv(f"{out}/sites.tsv", sep="\t", index=False)
    print(f"sites: {len(rec)} records, {len(gn)} LSR genes -> {out}/sites.tsv", file=sys.stderr)


# ----------------------------------------------------------------------------------------------------------------
# per sample x genome alignment data
# ----------------------------------------------------------------------------------------------------------------
class GD:
    """Compact alignment table of one genome in one sample (identity-passing segments >= MIN_SEG)."""

    def __init__(self):
        self.names = {}
        self.seg = []      # start, end, rev, qs, qe, lclip, rclip, nid  (start / end 0-based half-open)
        self.ev = []       # cigar events: type (0 D / 1 I), pos, len, seg, qpos
        self.seqs = {}     # nid -> (ref-oriented sequence, rev) for reads with a clip >= ALT_MIN
        self.rname = []
        self.insseq = {}   # seg -> read sequence, only for segments with a CIGAR I >= DN_MIN

    def nid(self, q):
        i = self.names.get(q)
        if i is None:
            i = self.names[q] = len(self.names)
            self.rname.append(q)
        return i

    def finish(self):
        s = np.array(self.seg, dtype=np.int64).reshape(-1, 8)
        self.start, self.end, self.rev, self.qs, self.qe, self.lclip, self.rclip, self.nidarr = s.T
        e = np.array(self.ev, dtype=np.int64).reshape(-1, 5)
        self.et, self.epos, self.elen, self.eseg, self.eqpos = e.T
        self.enid = self.nidarr[self.eseg] if len(self.eseg) else np.zeros(0, dtype=np.int64)
        self.find_splits()

    def find_splits(self):
        """colinear same-strand segment pairs adjacent on the read: a split deletion (virtual D event)"""
        by = defaultdict(list)
        for i in range(len(self.start)):
            by[self.nidarr[i]].append(i)
        sp = []
        self.expl = set()   # (seg, side) clip sides explained by a split deletion
        for n, ids in by.items():
            if len(ids) < 2 or len(ids) > 8:
                continue
            for i, j in itertools.permutations(ids, 2):
                if self.rev[i] != self.rev[j] or not self.start[i] < self.start[j]:
                    continue
                gap = (self.qs[j] - self.qe[i]) if not self.rev[i] else (self.qs[i] - self.qe[j])
                dg = self.start[j] - self.end[i]
                if abs(gap) <= SPLIT_QGAP and dg >= EVT_MIN:
                    sp.append((self.end[i], dg, n, i, j))
                    self.expl.add((i, 1))
                    self.expl.add((j, 0))
        sp = np.array(sp, dtype=np.int64).reshape(-1, 5)
        self.sp_pos, self.sp_len, self.sp_nid, self.sp_i, self.sp_j = sp.T
        # D-like events = cigar D + split deletions: (pos, len, nid)
        m = self.et == 0
        self.dl_pos = np.concatenate([self.epos[m], self.sp_pos])
        self.dl_len = np.concatenate([self.elen[m], self.sp_len])
        self.dl_nid = np.concatenate([self.enid[m], self.sp_nid])
        m = self.et == 1
        self.il_pos, self.il_len, self.il_nid = self.epos[m], self.elen[m], self.enid[m]

    # ---- queries -------------------------------------------------------------------------------------------
    def ref_names(self, J):
        """reads with ONE segment covering J +- FLANK without a D / I >= EVT_MIN within that window"""
        m = (self.start <= J - FLANK) & (self.end >= J + FLANK)
        if not m.any():
            return set()
        bad = set()
        if len(self.epos):
            b = (self.epos <= J + FLANK) & (self.epos + self.elen >= J - FLANK)
            bad = set(self.eseg[b].tolist())
        ids = [i for i in np.nonzero(m)[0] if i not in bad]
        return set(self.nidarr[ids].tolist())

    def alt_tags(self, J, side, slide=None, exp_d=0, exp_i=0):
        """reads that break at junction J. side 'L': alignment from the left stops at J (clip / D / I starting at J);
        side 'R': alignment resumes at J. Returns {nid: [tags]}, tag = ('D'|'I', len) or ('clip', seg, side)"""
        out = defaultdict(list)
        a_, b_ = slide if slide else (0, 0)
        # an event of the record's own length may sit anywhere in the slide range of the event (equivalent
        # placements inside a direct repeat at the junction); other events only within JTOL of the junction
        def near(x, lens, exp):
            ok = np.abs(x - J) <= JTOL
            if exp and (a_ or b_):
                ok = ok | ((x >= J - a_ - JTOL) & (x <= J + b_ + JTOL) & (np.abs(lens - exp) <= max(0.1 * exp, 100)))
            return ok
        if side == "L":
            m = (np.abs(self.end - J) <= JTOL) & (self.rclip >= ALT_MIN) & (self.start <= J - 100)
            for i in np.nonzero(m)[0]:
                out[self.nidarr[i]].append(("clip", int(i), "L"))
            m = near(self.dl_pos, self.dl_len, exp_d) & (self.dl_len >= ALT_MIN)
            for k in np.nonzero(m)[0]:
                out[self.dl_nid[k]].append(("D", int(self.dl_len[k])))
            m = near(self.il_pos, self.il_len, exp_i) & (self.il_len >= ALT_MIN)
        else:
            m = (np.abs(self.start - J) <= JTOL) & (self.lclip >= ALT_MIN) & (self.end >= J + 100)
            for i in np.nonzero(m)[0]:
                out[self.nidarr[i]].append(("clip", int(i), "R"))
            m = near(self.dl_pos + self.dl_len, self.dl_len, exp_d) & (self.dl_len >= ALT_MIN)
            for k in np.nonzero(m)[0]:
                out[self.dl_nid[k]].append(("D", int(self.dl_len[k])))
            m = near(self.il_pos, self.il_len, exp_i) & (self.il_len >= ALT_MIN)
        for k in np.nonzero(m)[0]:
            out[self.il_nid[k]].append(("I", int(self.il_len[k])))
        return out

    def clip_piece(self, seg, side, n=CLIP_PIECE):
        """the n bases of the clip next to the junction, reference orientation, or None if the sequence is unknown"""
        nid = int(self.nidarr[seg])
        s = self.seqs.get(nid)
        if s is None:
            return None
        sq, rev0 = s
        if rev0 != bool(self.rev[seg]):
            sq = revcomp(sq)
        if side == "L":
            cl = self.rclip[seg]
            piece = sq[len(sq) - cl:][:n]
        else:
            cl = self.lclip[seg]
            piece = sq[:cl][-n:]
        return piece if len(piece) >= 150 else None


def load_genome(bf, contig, ident_cut):
    """read all alignments of one contig into a GD"""
    g = GD()
    for r in bf.fetch(contig):
        if r.flag & 0x4 or r.flag & 0x100:
            continue
        if r.reference_length is None or r.reference_length < MIN_SEG:
            continue
        if _ident(r) < ident_cut:
            continue
        c = r.cigartuples
        lcl = c[0][1] if c[0][0] in (4, 5) else 0
        rcl = c[-1][1] if c[-1][0] in (4, 5) else 0
        qs, qe = _qspan(r)
        nid = g.nid(r.query_name)
        si = len(g.seg)
        g.seg.append((r.reference_start, r.reference_end, int(r.is_reverse), qs, qe, lcl, rcl, nid))
        pos, qp = r.reference_start, lcl if c[0][0] == 4 else 0
        for op, n in c:
            if op in (0, 7, 8):
                pos += n
                qp += n
            elif op == 2:
                if n >= EVT_MIN:
                    g.ev.append((0, pos, n, si, qp))
                pos += n
            elif op == 3:
                pos += n
            elif op == 1:
                if n >= EVT_MIN:
                    g.ev.append((1, pos, n, si, qp))
                qp += n
            elif op == 4:
                pass
        if (lcl >= ALT_MIN or rcl >= ALT_MIN) and r.query_sequence is not None and nid not in g.seqs:
            g.seqs[nid] = (r.query_sequence, bool(r.is_reverse))
        elif r.query_sequence is not None and "insq" not in g.__dict__:
            pass
        if r.query_sequence is not None and any(op == 1 and n >= DN_MIN for op, n in c):
            g.__dict__.setdefault("insseq", {})[(si)] = r.query_sequence
    g.finish()
    return g


# ----------------------------------------------------------------------------------------------------------------
# site evaluation
# ----------------------------------------------------------------------------------------------------------------
def junctions(r):
    if r["type"] == "INS":
        return r["start"], r["start"]
    return r["start"] - 1, r["end"]


def _within(x, y, rel=0.10, floor=0):
    return abs(x - y) <= max(rel * y, floor)


def slide_range(fa, genome, r, recseq):
    """(left, right) number of bases the record's event can slide along the reference with the same result
    (a direct repeat at the junction): the aligner may place the D / I anywhere in that range."""
    if fa is None or genome not in fa.references:
        return (0, 0)
    L = fa.get_reference_length(genome)
    if r["type"] == "DEL":
        s0, e0 = r["start"] - 1, r["end"]
        a = b = 0
        while s0 - a - 1 >= 0 and fa.fetch(genome, s0 - a - 1, s0 - a).upper() == fa.fetch(genome, e0 - a - 1, e0 - a).upper() and a < 20000:
            a += 1
        while e0 + b < L and fa.fetch(genome, s0 + b, s0 + b + 1).upper() == fa.fetch(genome, e0 + b, e0 + b + 1).upper() and b < 20000:
            b += 1
        return (a, b)
    if r["type"] == "INS" and recseq:
        p0 = r["start"]          # insertion after 1-based base p0 = before 0-based index p0
        ins = recseq.upper()
        b, q, x = 0, p0, ins
        while q < L and b < 20000 and fa.fetch(genome, q, q + 1).upper() == x[0]:
            x, q, b = x[1:] + x[0], q + 1, b + 1
        a, q, x = 0, p0, ins
        while q - 1 >= 0 and a < 20000 and fa.fetch(genome, q - 1, q).upper() == x[-1]:
            x, q, a = x[-1] + x[:-1], q - 1, a + 1
        return (a, b)
    return (0, 0)


def eval_record(g, r, recseq, fa=None):
    JL, JR = junctions(r)
    refL, refR = g.ref_names(JL), g.ref_names(JR)
    sl = slide_range(fa, r["genome"], r, recseq)
    ed = float(r.get("removed_bp") or 0) if r["type"] in ("DEL",) else 0
    ei = float(r.get("inserted_bp") or 0) if r["type"] in ("INS",) else 0
    tagL, tagR = g.alt_tags(JL, "L", sl, ed, ei), g.alt_tags(JR, "R", sl, ed, ei)
    refL -= set(tagL)
    refR -= set(tagR)
    names = set(tagL) | set(tagR)
    typ = r["type"]
    rem, ins = float(r.get("removed_bp") or 0), float(r.get("inserted_bp") or 0)
    n_cons, n_unver = 0, 0
    for n in names:
        tags = tagL.get(n, []) + tagR.get(n, [])
        ok = False
        unver = False
        for t in tags:
            if t[0] == "D" and typ in ("DEL", "REP") and rem > 0 and _within(t[1], rem, 0.10, 100):
                ok = True
            elif t[0] == "I" and typ in ("INS", "REP") and ins > 0 and _within(t[1], ins, 0.10):
                ok = True
            elif t[0] == "clip" and typ in ("INS", "REP") and recseq:
                piece = g.clip_piece(t[1], t[2])
                if piece is None:
                    unver = True
                    continue
                tgt = recseq[:CLIP_PIECE + 300] if t[2] == "L" else recseq[-(CLIP_PIECE + 300):]
                import edlib
                k = int((1 - CLIP_ID) * len(piece))
                if edlib.align(piece, tgt, mode="HW", task="distance", k=k)["editDistance"] != -1:
                    ok = True
        n_cons += ok
        n_unver += (not ok) and unver
    aL, aR, rL, rR = len(tagL), len(tagR), len(refL), len(refR)
    den = aL + aR + rL + rR
    af = (aL + aR) / den if den else np.nan
    pf = np.nan
    if den:
        pf = 1 - af if typ == "DEL" else (af if typ == "INS" else np.nan)
    reads = [(g.rname[n], "ref_L") for n in refL] + [(g.rname[n], "ref_R") for n in refR] + \
            [(g.rname[n], "alt_L") for n in tagL] + [(g.rname[n], "alt_R") for n in tagR]
    return dict(_reads=reads, slide_left=sl[0], slide_right=sl[1], ref_L=rL, ref_R=rR, alt_L=aL, alt_R=aR, alt_unique=len(names),
                alt_consistent=n_cons if (recseq or typ == "DEL") else np.nan,
                alt_unverified=n_unver, alt_af=af, n_reads=den, present_frac=pf)


def cluster_pairs(pairs, tol=50):
    """pairs: list of (start, end); greedy single-link clustering on sorted order; returns list of (med_s, med_e, n)"""
    pairs = sorted(pairs)
    out, cur = [], []
    for p in pairs:
        if cur and p[0] - cur[-1][0] > tol:
            out.append(cur)
            cur = []
        cur.append(p)
    if cur:
        out.append(cur)
    res = []
    for c in out:
        # split by end
        c = sorted(c, key=lambda x: x[1])
        sub, cc = [], []
        for p in c:
            if cc and p[1] - cc[-1][1] > tol:
                sub.append(cc)
                cc = []
            cc.append(p)
        if cc:
            sub.append(cc)
        for s in sub:
            res.append((int(np.median([x[0] for x in s])), int(np.median([x[1] for x in s])), len(s)))
    return sorted(res, key=lambda x: -x[2])


def eval_gene(g, s):
    b0, e = int(s["start"]) - 1, int(s["end"])      # 0-based half-open gene interval
    m = (g.start <= b0 - FLANK) & (g.end >= e + FLANK)
    bad = set()
    if len(g.epos):
        b = (g.epos < e) & (g.epos + g.elen > b0)
        bad = set(g.eseg[b].tolist())
    present = {int(g.nidarr[i]) for i in np.nonzero(m)[0] if i not in bad}
    mm = (g.dl_pos <= b0) & (g.dl_pos + g.dl_len >= e)
    absent = {int(x) for x in g.dl_nid[mm]}
    ints = [(int(p) + 1, int(p + l)) for p, l in zip(g.dl_pos[mm], g.dl_len[mm])]   # 1-based closed deleted interval
    cl = cluster_pairs(ints)
    absent -= set() if False else set()
    reads = [(g.rname[n], "present") for n in present - absent] + [(g.rname[n], "absent") for n in absent]
    return dict(_reads=reads, present=len(present - absent), absent=len(absent), n_reads=len(present - absent) + len(absent),
                present_frac=(len(present - absent) / (len(present - absent) + len(absent))
                              if (present or absent) else np.nan),
                absent_intervals=";".join(f"{s0}-{e0}:{n}" for s0, e0, n in cl[:3]),
                absent_top_start=cl[0][0] if cl else np.nan, absent_top_end=cl[0][1] if cl else np.nan,
                absent_top_n=cl[0][2] if cl else 0)


def denovo_events(g, genome, sample):
    """de novo events (1-based): DEL (CIGAR D / split) >= DN_MIN, INS_cigar >= DN_MIN, clips >= DN_MIN"""
    ev = []
    rn = g.rname
    for t, pos, ln, seg, qp in zip(g.et, g.epos, g.elen, g.eseg, g.eqpos):
        if ln < DN_MIN:
            continue
        nm = rn[g.nidarr[seg]]
        if t == 0:
            ev.append((genome, sample, "DEL", int(pos) + 1, int(pos + ln), int(ln), nm, None))
        else:
            sq = g.insseq.get(int(seg))
            ev.append((genome, sample, "INS_cigar", int(pos), int(pos), int(ln), nm,
                       sq[qp:qp + ln][:5000] if sq else None))
    for p, l, n in zip(g.sp_pos, g.sp_len, g.sp_nid):
        if l >= DN_MIN:
            ev.append((genome, sample, "DEL", int(p) + 1, int(p + l), int(l), rn[n], None))
    for i in range(len(g.start)):
        if g.end[i] - g.start[i] < 1000:
            continue
        if g.rclip[i] >= DN_MIN and (i, 1) not in g.expl:
            pc = g.clip_piece(i, "L", 5000)
            ev.append((genome, sample, "CLIP_right", int(g.end[i]), int(g.end[i]), int(g.rclip[i]),
                       rn[g.nidarr[i]], pc))
        if g.lclip[i] >= DN_MIN and (i, 0) not in g.expl:
            pc = g.clip_piece(i, "R", 5000)
            ev.append((genome, sample, "CLIP_left", int(g.start[i]) + 1, int(g.start[i]) + 1, int(g.lclip[i]),
                       rn[g.nidarr[i]], pc))
    return ev


def read_state(typ, call):
    """does the read carry the sequence of the site? DEL: ref = present; INS: alt = present; REP: NA"""
    if typ == "DEL":
        return "present" if call.startswith("ref") else "absent"
    if typ == "INS":
        return "present" if call.startswith("alt") else "absent"
    return "NA"


def process_sample(args):
    (sample, bam, sites, seqs, genomes, ident, cache_dir) = args
    import pysam
    t0 = time.time()
    rec_rows, gene_rows, dn, reads = [], [], [], []
    cache = {}
    fa = pysam.FastaFile(REFFA)
    with pysam.AlignmentFile(bam, "rb") as bf:
        idx = {s.contig: s.mapped for s in bf.get_index_statistics()}
        for genome in genomes:
            if idx.get(genome, 0) == 0:
                continue
            g = load_genome(bf, genome, ident)
            cache[genome] = {k: getattr(g, k) for k in ("start", "end", "nidarr", "epos", "elen", "eseg")}
            for _, s in sites[sites.genome == genome].iterrows():
                base = dict(sample=sample, genome=genome, site_id=s.site_id, record_id=s.record_id, type=s["type"],
                            start=s.start, end=s.end)
                if s.site_kind in ("record", "extra"):
                    base.update(removed_bp=s.removed_bp, inserted_bp=s.inserted_bp)
                    res = eval_record(g, s, seqs.get(s.site_id), fa)
                    for q, c in res.pop("_reads"):
                        reads.append((sample, s.site_id, genome, q, c, read_state(s["type"], c)))
                    base.update(res)
                    rec_rows.append(base)
                else:
                    base.update(gene=s.gene)
                    res = eval_gene(g, s)
                    for q, c in res.pop("_reads"):
                        reads.append((sample, s.site_id, genome, q, c, c))
                    base.update(res)
                    gene_rows.append(base)
            dn.extend(denovo_events(g, genome, sample))
    with open(f"{cache_dir}/{sample}.pkl", "wb") as f:
        pickle.dump(cache, f, protocol=4)
    print(f"  {sample}: {len(cache)} genomes, {len(rec_rows)} record sites, {len(gene_rows)} gene sites, "
          f"{len(dn)} raw de novo events, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    return sample, rec_rows, gene_rows, dn, reads


def ref_counts_phase(args):
    """second pass: reads spanning each de novo cluster position (reference allele) in one sample"""
    sample, cache_dir, clusters = args
    with open(f"{cache_dir}/{sample}.pkl", "rb") as f:
        cache = pickle.load(f)
    out = {}
    for cid, genome, typ, J in clusters:
        d = cache.get(genome)
        if d is None:
            out[cid] = 0
            continue
        m = (d["start"] <= J - FLANK) & (d["end"] >= J + FLANK)
        bad = set()
        if len(d["epos"]):
            b = (d["epos"] <= J + FLANK) & (d["epos"] + d["elen"] >= J - FLANK)
            bad = set(d["eseg"][b].tolist())
        ids = [i for i in np.nonzero(m)[0] if i not in bad]
        out[cid] = len(set(d["nidarr"][ids].tolist()))
    return sample, out


def cmd_census(a):
    out = paths(a)
    mapdir = a.map_dir or f"{a.root}/map"
    sites = pd.read_csv(f"{out}/sites.tsv", sep="\t") if os.path.exists(f"{out}/sites.tsv") \
        else pd.read_csv(f"{a.root}/sites.tsv", sep="\t")
    if a.extra_sites:
        ex = pd.read_csv(a.extra_sites, sep="\t")   # genome, start, end, type, [removed_bp, inserted_bp]
        ex["site_kind"] = "extra"
        ex["record_id"] = ["extra_%s_%d_%d" % (t, s, e) for t, s, e in zip(ex["type"], ex.start, ex.end)]
        ex["site_id"] = ex.genome + "|" + ex.record_id
        for c in ("removed_bp", "inserted_bp"):
            if c not in ex:
                ex[c] = 0
        sites = pd.concat([sites, ex], ignore_index=True)
    seqs = read_fasta(f"{RELEASE}/complete_indels_ge500bp.fna")
    seqs = {k.replace("|", "|", 1): v for k, v in seqs.items()}
    sp = pd.read_csv(f"{COABUND}/refs/species.tsv", sep="\t")
    genomes = list(sp[sp.is_cpr.astype(str) == "True"].representative)
    dep = pd.read_csv(f"{COABUND}/depth_matrix.tsv", sep="\t", index_col=0)
    samples = [s for s in dep.columns]
    if a.samples:
        samples = a.samples.split(",")
    cache_dir = f"{out}/cache"
    os.makedirs(cache_dir, exist_ok=True)
    jobs = []
    for s in samples:
        bam = f"{mapdir}/{s}.{a.bam_suffix}"
        if not os.path.exists(bam):
            print(f"  missing BAM, skipped: {bam}", file=sys.stderr)
            continue
        jobs.append((s, bam, sites, seqs, genomes, a.identity, cache_dir))
    t0 = time.time()
    with Pool(min(a.threads, len(jobs))) as p:
        res = p.map(process_sample, jobs, chunksize=1)
    rec = pd.DataFrame([r for _, rr, _, _, _ in res for r in rr])
    gen = pd.DataFrame([r for _, _, gg, _, _ in res for r in gg])
    for df in (rec, gen):
        if len(df):
            df["genome_depth"] = [dep.loc[g, s] if g in dep.index else np.nan for g, s in zip(df.genome, df["sample"])]
    rec.to_csv(f"{out}/census_records.tsv", sep="\t", index=False)
    gen.to_csv(f"{out}/census_lsr_genes.tsv", sep="\t", index=False)
    pd.DataFrame([x for r_ in res for x in r_[4]],
                 columns=["sample", "site_id", "genome", "read", "call", "state"]).to_csv(
        f"{out}/census_reads.tsv.gz", sep="\t", index=False)
    print(f"census sites done in {time.time() - t0:.0f} s", file=sys.stderr)

    # ---- de novo clustering across samples ----------------------------------------------------------------------
    dn = pd.DataFrame([e for _, _, _, ee, _ in res for e in ee],
                      columns=["genome", "sample", "type", "start", "end", "len", "read", "seq"])
    done = [x[0] for x in res]
    clus = []
    fa = []
    cid = 0
    recs = sites[sites.site_kind.isin(["record", "extra"])]
    gl = sites[sites.site_kind == "lsr_gene"]
    for (genome, typ), d in dn.groupby(["genome", "type"]):
        d = d.sort_values("start")
        if typ == "DEL":
            groups = []
            cur = []
            for i, r in d.iterrows():
                if cur and r.start - d.loc[cur[-1], "start"] > 50:
                    groups.append(cur)
                    cur = []
                cur.append(i)
            if cur:
                groups.append(cur)
            sub = []
            for gi in groups:
                dd = d.loc[gi].sort_values("end")
                cc = []
                for i, r in dd.iterrows():
                    if cc and r.end - dd.loc[cc[-1], "end"] > 50:
                        sub.append(cc)
                        cc = []
                    cc.append(i)
                if cc:
                    sub.append(cc)
            groups = sub
        else:
            groups = []
            cur = []
            for i, r in d.iterrows():
                if cur and r.start - d.loc[cur[-1], "start"] > 50:
                    groups.append(cur)
                    cur = []
                cur.append(i)
            if cur:
                groups.append(cur)
        for gi in groups:
            dd = d.loc[gi]
            nreads = dd[["sample", "read"]].drop_duplicates().shape[0]
            if nreads < 3:
                continue
            cid += 1
            s0, e0 = int(dd.start.median()), int(dd.end.median())
            row = dict(cluster_id=f"dn{cid}", genome=genome, type=typ, start=s0, end=e0,
                       median_len=int(dd["len"].median()), n_reads=nreads)
            rr = recs[recs.genome == genome]
            hit = ""
            for _, r in rr.iterrows():
                if min(abs(s0 - r.start), abs(s0 - r.end), abs(e0 - r.start), abs(e0 - r.end)) <= 100:
                    hit = r.record_id
                    break
            row["record_id"] = hit
            if typ == "DEL":
                gg = gl[gl.genome == genome]
                row["lsr_genes_inside"] = ";".join(gg[(gg.start >= s0) & (gg.end <= e0)].gene)
                row["lsr_genes_overlap"] = ";".join(gg[(gg.start <= e0) & (gg.end >= s0)].gene)
            cnt = dd.groupby("sample").read.nunique()
            for s in done:
                row["n_" + s] = int(cnt.get(s, 0))
            J = {"DEL": s0 - 1, "INS_cigar": s0, "CLIP_right": s0, "CLIP_left": s0 - 1}[typ]
            row["Jb"] = J
            clus.append(row)
            if typ != "DEL" and not hit:
                sq = dd.dropna(subset=["seq"])
                if len(sq):
                    best = sq.loc[sq.seq.str.len().idxmax()]
                    fa.append((f"dn{cid}", genome, typ, s0, best.seq))
    cdf = pd.DataFrame(clus)
    if len(cdf):
        ref = {s: {} for s in done}
        jobs2 = []
        cl = [(r.cluster_id, r.genome, r.type, r.Jb) for r in cdf.itertuples()]
        for s in done:
            jobs2.append((s, cache_dir, cl))
        with Pool(min(a.threads, len(jobs2))) as p:
            for s, o in p.map(ref_counts_phase, jobs2, chunksize=1):
                ref[s] = o
        for s in done:
            cdf["ref_" + s] = cdf.cluster_id.map(ref[s])
        cdf = cdf.drop(columns="Jb")
    cdf.to_csv(f"{out}/denovo_events.tsv", sep="\t", index=False)
    with open(f"{out}/denovo_clips.fa", "w") as f:
        for c, gn, t, p, s in fa:
            f.write(f">{c} {gn} {t} {p}\n{s}\n")
    print(f"denovo: {len(cdf)} clusters (>= 3 reads), {len(fa)} sequences; total {time.time() - t0:.0f} s",
          file=sys.stderr)
    if not a.keep_cache:
        for s in done:
            try:
                os.remove(f"{cache_dir}/{s}.pkl")
            except OSError:
                pass


# ----------------------------------------------------------------------------------------------------------------
# stats
# ----------------------------------------------------------------------------------------------------------------
def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full(len(p), np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    if not len(pv):
        return q
    o = np.argsort(pv)
    r = pv[o] * len(pv) / (np.arange(len(pv)) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    qq = np.empty(len(pv))
    qq[o] = np.minimum(r, 1)
    q[ok] = qq
    return q


def hetero_test(a_cnt, b_cnt):
    """a_cnt, b_cnt: per informative sample alt/ref (or absent/present) read counts"""
    from scipy.stats import fisher_exact, chi2_contingency
    k = len(a_cnt)
    if k < 2:
        return np.nan
    tab = np.array([a_cnt, b_cnt])
    if tab.sum(axis=1).min() == 0:
        return 1.0
    if k == 2:
        return fisher_exact(tab)[1]
    tab = tab[:, tab.sum(axis=0) > 0]
    if tab.shape[1] < 2:
        return 1.0
    return chi2_contingency(tab, correction=False)[1]


def date_of(s):
    return re.sub(r"[a-z]$", "", s)


def trajectories(df, key_cols, num, den_other, flip, a, samples):
    """wide table per site; num / den_other give the alt / ref (or absent / present) counts of a row;
    flip(row) = True when the plotted fraction is 1 - alt share (DEL, LSR gene); REP is the alt share.
    Returns the table and {site_id: {sample: (alt, ref)}}."""
    rows, cnts = [], {}
    dates = sorted({date_of(x) for x in samples})
    for sid, d in df.groupby("site_id", sort=False):
        d = d.set_index("sample")
        fl = flip(d.iloc[0])
        row = {c: d.iloc[0][c] for c in key_cols}
        cn = {s: (int(num(d.loc[s])), int(den_other(d.loc[s]))) if s in d.index else (0, 0) for s in samples}
        # A site is read only where its host genome is present: reads of ANOTHER genome that carries the same
        # element (and >= 300 bp of similar flank) reach the junction too (madison_200702b_1473_C 533520-557857:
        # 21 to 27 one-sided junction reads in 2021-06 to 2021-10, genome depth 0). Those samples are listed in
        # host_absent_samples and take no part in fractions or tests.
        raw = dict(cn)
        for s in samples:
            if s in d.index and not d.loc[s, "genome_depth"] >= a.min_genome_depth:
                cn[s] = (0, 0)
        row["host_absent_samples"] = ";".join(f"{s}:{sum(raw[s])}" for s in samples
                                              if cn[s] == (0, 0) and sum(raw[s]) >= a.min_reads)
        cnts[sid] = (cn, fl)

        def fr(x, y):
            return np.nan if x + y == 0 else (1 - x / (x + y) if fl else x / (x + y))
        inf = []
        for s in samples:
            x, y = cn[s]
            ok = x + y >= a.min_reads
            row[f"frac_{s}"] = fr(x, y) if ok else np.nan
            row[f"n_{s}"] = x + y
            if ok:
                inf.append(s)
        row["n_samples_informative"] = len(inf)
        vals = [row[f"frac_{s}"] for s in inf]
        row["min_frac"] = min(vals) if vals else np.nan
        row["max_frac"] = max(vals) if vals else np.nan
        row["range"] = row["max_frac"] - row["min_frac"] if vals else np.nan
        if len(inf) >= 2:
            row["test"] = "fisher" if len(inf) == 2 else "chi2"
            row["p"] = hetero_test([cn[s][0] for s in inf], [cn[s][1] for s in inf])
        else:
            row["test"], row["p"] = "", np.nan
        # dates: replicates pooled
        dc = {}
        for s in samples:
            x, y = dc.get(date_of(s), (0, 0))
            dc[date_of(s)] = (x + cn[s][0], y + cn[s][1])
        idt = [dd for dd in dates if sum(dc[dd]) >= a.min_reads]
        row["n_dates_informative"] = len(idt)
        dv = [fr(*dc[dd]) for dd in idt]
        row["range_between_dates"] = (max(dv) - min(dv)) if dv else np.nan
        row["p_dates"] = hetero_test([dc[dd][0] for dd in idt], [dc[dd][1] for dd in idt]) if len(idt) >= 2 else np.nan
        rows.append(row)
    t = pd.DataFrame(rows)
    return t, cnts


def finish_flags(t, thr):
    t["q"] = bh(t.p.values)
    t["dynamic"] = (t.q < 0.05) & (t["range"] >= 0.2)
    t["q_dates"] = bh(t.p_dates.values)
    t["dynamic_strict"] = (t.q_dates < 0.05) & (t.range_between_dates > thr) if thr == thr else False
    return t


def pair_stats(x1, y1, x2, y2):
    from scipy.stats import fisher_exact
    f1, f2 = x1 / (x1 + y1), x2 / (x2 + y2)
    return abs(f1 - f2), fisher_exact([[x1, y1], [x2, y2]])[1], f1, f2


def baseline(cnts_all, samples, a, out):
    """replicate noise baseline (same date, a / b) and the between-date comparison"""
    by = defaultdict(list)
    for s in samples:
        by[date_of(s)].append(s)
    reps = [(d, v) for d, v in by.items() if len(v) == 2]
    rep_rows, btw = [], []
    for kind, cnts in cnts_all.items():
        for sid, (cn, fl) in cnts.items():
            inf = [s for s in samples if sum(cn[s]) >= a.min_reads]
            for s1, s2 in itertools.combinations(inf, 2):
                ad, pf, f1, f2 = pair_stats(*cn[s1], *cn[s2])
                if date_of(s1) == date_of(s2):
                    rep_rows.append(dict(site_id=sid, site_kind=kind, date=parse_sample(s1), sample_a=s1,
                                         sample_b=s2, fraction_a=f1, fraction_b=f2, n_a=sum(cn[s1]),
                                         n_b=sum(cn[s2]), abs_diff=ad, fisher_p=pf))
                else:
                    btw.append((date_of(s1) + "|" + date_of(s2), ad, pf))
    rb = pd.DataFrame(rep_rows)
    rb.to_csv(f"{out}/replicate_baseline.tsv", sep="\t", index=False)

    def summ(label, ad, pv):
        ad, pv = np.asarray(ad, float), np.asarray(pv, float)
        r = dict(group=label, n_sites=len(ad))
        for q in (50, 90, 95, 99):
            r[f"p{q}_abs_diff"] = np.percentile(ad, q) if len(ad) else np.nan
        r["share_fisher_p_lt_0.05"] = (pv < 0.05).mean() if len(pv) else np.nan
        return r
    sm = []
    if len(rb):
        for d, g in rb.groupby("date"):
            sm.append(summ("replicates " + d, g.abs_diff, g.fisher_p))
    sm.append(summ("replicates overall", rb.abs_diff if len(rb) else [], rb.fisher_p if len(rb) else []))
    sm.append(summ("between dates overall", [b[1] for b in btw], [b[2] for b in btw]))
    pd.DataFrame(sm).to_csv(f"{out}/replicate_baseline_summary.tsv", sep="\t", index=False)
    return float(np.percentile(rb.abs_diff, 95)) if len(rb) else float("nan"), sm


def cmd_stats(a):
    out = paths(a)
    sp = pd.read_csv(f"{COABUND}/refs/species.tsv", sep="\t")
    sp = sp[sp.is_cpr.astype(str) == "True"].set_index("representative")
    dep = pd.read_csv(f"{COABUND}/depth_matrix.tsv", sep="\t", index_col=0)
    samples = list(dep.columns)
    dates = {s: parse_sample(s) for s in samples}
    rows = []
    for gnm in sp.index:
        if gnm not in dep.index:
            continue
        d = dep.loc[gnm]
        row = dict(genome=gnm, tax_class=sp.loc[gnm, "tax_class"], tax_genus=sp.loc[gnm, "tax_genus"],
                   genome_length=sp.loc[gnm, "genome_length"])
        for s in samples:
            row["depth_" + s] = round(d[s], 3)
        for thr in (1, 5):
            ok = [s for s in samples if d[s] >= thr]
            row[f"n_samples_ge{thr}x"] = len(ok)
            row[f"n_dates_ge{thr}x"] = len({dates[s] for s in ok})
        ok = sorted(dates[s] for s in samples if d[s] >= 1)
        row["first_date_1x"] = ok[0] if ok else ""
        row["last_date_1x"] = ok[-1] if ok else ""
        row["max_depth"] = round(d.max(), 3)
        row["max_depth_sample"] = d.idxmax()
        rows.append(row)
    pd.DataFrame(rows).to_csv(f"{out}/persistence.tsv", sep="\t", index=False)
    notes = []
    ns, cnts_all = {}, {}
    cr = f"{out}/census_records.tsv"
    if os.path.exists(cr):
        rec = pd.read_csv(cr, sep="\t")
        sites = pd.read_csv(f"{out}/sites.tsv" if os.path.exists(f"{out}/sites.tsv") else f"{a.root}/sites.tsv",
                            sep="\t")
        has = dict(zip(sites.site_id, sites.has_lsr))
        keys = ["site_id", "genome", "record_id", "type", "start", "end", "removed_bp", "inserted_bp"]
        # Counts per junction (mean of the left and the right junction, rounded half up): a read that spans both
        # junctions (a deletion read, a reference read at an insertion point) is in alt_L and alt_R (ref_L and
        # ref_R), so the sums count it twice and a test on the sums is anti-conservative.
        def per_junction(x, y):
            return int(np.floor((x + y) / 2 + 0.5))
        t, cnts_all["record"] = trajectories(rec, keys, lambda r: per_junction(r.alt_L, r.alt_R),
                                             lambda r: per_junction(r.ref_L, r.ref_R),
                                             lambda r: r["type"] == "DEL", a, samples)
        t["frac_is"] = np.where(t.type == "DEL", "1-alt_af (element present)",
                                np.where(t.type == "INS", "alt_af (element present)", "alt_af (REP: no polarity)"))
        t["has_lsr"] = t.site_id.map(has).fillna(False).astype(bool)
        ns["records"] = t
    cg = f"{out}/census_lsr_genes.tsv"
    if os.path.exists(cg) and os.path.getsize(cg) > 5:
        gen = pd.read_csv(cg, sep="\t")
        keys = ["site_id", "genome", "gene", "record_id", "start", "end"]
        t, cnts_all["lsr_gene"] = trajectories(gen, keys, lambda r: r.absent, lambda r: r.present,
                                               lambda r: True, a, samples)
        ns["lsr_genes"] = t
    thr, sm = baseline(cnts_all, samples, a, out)
    for k, t in ns.items():
        finish_flags(t, thr)
        t.to_csv(f"{out}/trajectories_{'records' if k == 'records' else 'lsr_genes'}.tsv", sep="\t", index=False)
    notes.append(f"replicate 95th percentile of the abs fraction difference (dynamic_strict threshold): {thr:.3f}")
    for r in sm:
        notes.append("  " + ", ".join(f"{k}={v:.3g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
    for k, t in ns.items():
        tested = int(t.p.notna().sum())
        notes.append(f"{k}: {len(t)} sites, {int((t.n_samples_informative >= 1).sum())} informative in >= 1 sample, "
                     f"{int((t.n_samples_informative >= 2).sum())} in >= 2 samples, {tested} tested, "
                     f"{int(t.dynamic.sum())} dynamic (q < 0.05 and range >= 0.2), {int(t.dynamic_strict.sum())} dynamic_strict")
        if k == "records":
            d = t[t.dynamic]
            notes.append(f"  dynamic records with an LSR (has_lsr): {int(d.has_lsr.sum())}; other: {int((~d.has_lsr).sum())}")
            notes.append(f"  all records with has_lsr: {int(t.has_lsr.sum())}, tested {int(t[t.has_lsr].p.notna().sum())}")
    notes.append(f"min genome depth of the host in a sample: {a.min_genome_depth}x (samples below it: column host_absent_samples)")
    notes.append("record counts are reads per junction (mean of the two junctions), so n_<sample> and the tests count a read once")
    notes.append(f"min-reads per sample and site: {a.min_reads}; test: Fisher exact for 2 informative samples, "
                 f"chi-square (no correction) for >= 3; Benjamini-Hochberg over all tested sites of one table")
    with open(f"{out}/stats_notes.txt", "w") as f:
        f.write("\n".join(notes) + "\n")
    print("\n".join(notes), file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--out-dir", default=None)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sites")
    s.add_argument("--lsr-kinds", default="LSR")
    s = sub.add_parser("census")
    s.add_argument("--map-dir", default=None, help="default <root>/map")
    s.add_argument("--bam-suffix", default="cpr.bam")
    s.add_argument("--identity", type=float, default=0.97)
    s.add_argument("--threads", type=int, default=8)
    s.add_argument("--samples", default=None, help="comma list (default: all columns of depth_matrix.tsv)")
    s.add_argument("--extra-sites", default=None, help="tsv genome,type,start,end[,removed_bp,inserted_bp]")
    s.add_argument("--keep-cache", action="store_true")
    s = sub.add_parser("stats")
    s.add_argument("--min-reads", type=int, default=5)
    s.add_argument("--min-genome-depth", type=float, default=2.0,
                   help="a sample counts for a site only when the host genome depth there is at least this (depth_matrix.tsv)")
    a = ap.parse_args()
    {"sites": cmd_sites, "census": cmd_census, "stats": cmd_stats}[a.cmd](a)


if __name__ == "__main__":
    main()
