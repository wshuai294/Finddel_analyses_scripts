#!/usr/bin/env python3
"""Can an insertion that the greedy walk leaves open be crossed by ANY path through the same reads?

The pipeline extends a site one read per round per side and never revises that choice. This script takes the same
site, the same seeds and the same read pool and explores EVERY branch instead, under several qualification rule
sets, to separate three possibilities:

  * a path exists under the pipeline's own rules  -> the failure was the greedy CHOICE (backtracking is the fix);
  * a path exists only under a relaxed rule       -> the failure is the qualification TEST, not the search;
  * no path exists under any rule                 -> the reads do not contain the insertion.

A node is a walk state keyed by the last `tip_len` bases: only the tip decides which reads can extend it, so all
read orders that reach the same point collapse into one node and the search traverses positions in the unknown
insertion rather than a tree over read orders. Nothing under finddel/ is modified; this only imports it.

Usage:
  python bench/path_search.py --contig <full contig name> --pos <start> --end <end> \
      --candidates <big1k.tsv> --signals <signals.tsv> --ref <ref.fa> --pool <pool dir> --out <dir> [--arms B,C]
"""
from __future__ import annotations

import argparse
import collections
import csv
import os
import sys
import time

import mappy
import pandas as pd

sys.path.insert(0, os.environ.get("FINDDEL_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from finddel.bridge import bridge_tails, cluster_tails          # noqa: E402
from finddel.candidates import MAX_READ_NAMES, _present_cols     # noqa: E402
from finddel.extend import revcomp                               # noqa: E402
from finddel.pair import RefIndex                                # noqa: E402
from finddel.pool import ReadPool                                # noqa: E402
from finddel.signals import CLIP_L, CLIP_R                       # noqa: E402


# --------------------------------------------------------------------------- the site, exactly as cmd_extend sees it
def load_site(candidates_tsv, signals_tsv, contig, start, end, ref, window=300):
    """Seeds and site reads of one candidate row, built the way finddel/cli.py:cmd_extend builds them.

    Primary clips only (round 9), longest clip per read, trimmed of reference flank, >= 200 bp; the row's own read
    names filter the tails when the row is an INS_PAIR whose read list was not truncated."""
    cand = pd.read_csv(candidates_tsv, sep="\t", low_memory=False)
    m = cand[(cand.contig == contig) & (cand.start == start) & (cand.end == end)]
    if not len(m):
        raise SystemExit(f"no candidate row at {contig}:{start}-{end}")
    i = m.index[0]
    row = cand.loc[i]
    r_tails, l_tails = {}, {}
    cols = _present_cols(signals_tsv, ["contig", "pos", "kind", "read_id", "clip_seq"])
    for chunk in pd.read_csv(signals_tsv, sep="\t", usecols=cols,
                             dtype={"contig": str, "kind": str, "read_id": str, "clip_seq": str}, chunksize=200000):
        chunk = chunk[chunk.kind.isin([CLIP_L, CLIP_R]) & (chunk.contig == contig)]
        for r in chunk.itertuples(index=False):
            if not isinstance(r.clip_seq, str):
                continue
            if r.kind == CLIP_R and abs(r.pos - start) <= window:
                d = r_tails
            elif r.kind == CLIP_L and abs(r.pos - end) <= window:
                d = l_tails
            else:
                continue
            if r.read_id not in d or len(r.clip_seq) > len(d[r.read_id]):
                d[r.read_id] = r.clip_seq
    own = [x for x in str(row.get("reads", "")).split(",") if x]
    if own and len(own) < MAX_READ_NAMES and str(row["type"]) == "INS_PAIR":
        r_tails = {k: v for k, v in r_tails.items() if k in own}
        l_tails = {k: v for k, v in l_tails.items() if k in own}
    r_tails = {k: t for k, t in ((k, ref.trim_tail(v, "R", contig, start)) for k, v in r_tails.items()) if len(t) >= 200}
    l_tails = {k: t for k, t in ((k, ref.trim_tail(v, "L", contig, end)) for k, v in l_tails.items()) if len(t) >= 200}
    if not r_tails or not l_tails:
        raise SystemExit(f"{contig}:{start}-{end}: no usable tails on one side (R {len(r_tails)} L {len(l_tails)})")
    info = dict(type=str(row["type"]), support=int(row["support"]), status=str(row.get("status", "")),
                n_r_tails=len(r_tails), n_l_tails=len(l_tails),
                r_clusters=len(cluster_tails(r_tails, "R")), l_clusters=len(cluster_tails(l_tails, "L")),
                seed_r=len(max(r_tails.values(), key=len)), seed_l=len(max(l_tails.values(), key=len)))
    return r_tails, l_tails, info


# --------------------------------------------------------------------------- one round of qualification
class Rules:
    """A qualification rule set. S0 is what finddel/extend.py applies."""

    def __init__(self, name, min_overlap=1000, min_identity=0.99, min_ext=200, tip_slack=50, tip_len=5000,
                 allow_prefix=False, note=""):
        self.name, self.min_overlap, self.min_identity = name, min_overlap, min_identity
        self.min_ext, self.tip_slack, self.tip_len = min_ext, tip_slack, tip_len
        self.allow_prefix, self.note = allow_prefix, note

    def __repr__(self):
        return (f"{self.name}(ov={self.min_overlap},id={self.min_identity},ext={self.min_ext},"
                f"prefix={'allowed' if self.allow_prefix else 'rejected'})")


RULE_SETS = [
    Rules("S0", note="the pipeline's own rule"),
    Rules("S1", min_identity=0.98, note="identity 0.98, the BAM's own cutoff"),
    Rules("S2", allow_prefix=True, note="a read with an unaligned prefix is not assumed to be another haplotype"),
    Rules("S3", min_overlap=500, note="half the overlap"),
    Rules("S4", min_overlap=500, min_identity=0.98, allow_prefix=True, note="S1 + S2 + S3"),
]


def overhangs(seed, cand_reads, rules):
    """Reads that reach the end of `seed`, agree with it over their overlap and continue past it.

    The body is finddel/extend.py:_overhangs with the rule set made explicit, so S0 is that function exactly."""
    idx = mappy.Aligner(seq=seed, preset="map-hifi")
    need = min(rules.min_overlap, len(seed))
    tip_start = max(0, len(seed) - rules.tip_len)
    out = []
    for rid, s in cand_reads.items():
        best = None
        for h in idx.map(s):
            if len(seed) - h.r_en > rules.tip_slack:
                continue
            idt = h.mlen / max(h.blen, 1)
            match_len = h.r_en - h.r_st
            if match_len < need or idt < rules.min_identity:
                continue
            q = s if h.strand == 1 else revcomp(s)
            q_st = h.q_st if h.strand == 1 else len(s) - h.q_en
            q_en = h.q_en if h.strand == 1 else len(s) - h.q_st
            full_tip = h.r_st <= tip_start + rules.tip_slack
            if q_st > rules.tip_slack and not full_tip and not rules.allow_prefix:
                continue
            over = q[q_en + (len(seed) - h.r_en):]
            if len(over) < rules.min_ext:
                continue
            cand = (rid, over, idt, match_len, full_tip)
            if best is None or (cand[4], cand[2], cand[3]) > (best[4], best[2], best[3]):
                best = cand
        if best:
            out.append(best)
    return out


# --------------------------------------------------------------------------- the search
class SideSearch:
    """Every distinct position one side of the walk can reach, under one rule set.

    `orient` is "R" (grows to the right, reference orientation) or "L" (grows to the LEFT in reference orientation,
    so it is searched reverse-complemented and flipped back at the end)."""

    def __init__(self, pool, seed, site_reads, rules, orient, max_nodes=2000, max_len=300000, fanout=None):
        self.pool, self.rules, self.orient = pool, rules, orient
        self.max_nodes, self.max_len, self.fanout = max_nodes, max_len, fanout
        self.site_reads = site_reads
        self.start = seed
        self.nodes = []               # (sequence, used reads) of every node expanded
        self.leaves = []              # nodes with no qualifying read left
        self.branch_census = collections.Counter()
        self.deaths = collections.Counter()
        self.recruit_seconds = 0.0

    def candidates(self, seq, used):
        t0 = time.time()
        ids = [rid for rid, _ in self.pool.recruit(seq[-self.rules.tip_len:],
                                                   min_match=min(self.rules.min_overlap, len(seq)), exclude=used)]
        cand = self.pool.get(ids)
        self.recruit_seconds += time.time() - t0
        cand.update({k: v for k, v in self.site_reads.items() if k not in used})
        return cand

    def run(self, log=lambda m: None):
        seen = set()
        stack = [(self.start, frozenset())]
        seen.add(self.start[-self.rules.tip_len:])
        expanded = 0
        while stack and expanded < self.max_nodes:
            seq, used = stack.pop()
            expanded += 1
            self.nodes.append((seq, used))
            if len(seq) > self.max_len:
                self.deaths["max_len"] += 1
                self.leaves.append((seq, used))
                continue
            ov = overhangs(seq, self.candidates(seq, set(used)), self.rules)
            self.branch_census[min(len(ov), 20)] += 1
            if not ov:
                self.deaths["no_qualifying_read"] += 1
                self.leaves.append((seq, used))
                continue
            ov.sort(key=lambda o: -len(o[1]))            # furthest reach first
            if self.fanout:
                ov = ov[:self.fanout]
            added = 0
            for rid, over, idt, mlen, full in ov:
                nxt = seq + over
                key = nxt[-self.rules.tip_len:]
                if key in seen:
                    continue
                seen.add(key)
                stack.append((nxt, used | {rid}))
                added += 1
            if not added:
                self.deaths["all_branches_already_seen"] += 1
                self.leaves.append((seq, used))
            if expanded % 200 == 0:
                log(f"      {self.orient} {self.rules.name}: {expanded} nodes, {len(stack)} open, "
                    f"longest {max(len(s) for s, _ in self.nodes)} bp")
        if expanded >= self.max_nodes:
            self.deaths["node_cap"] += 1
        return self

    @property
    def reach(self):
        return max((len(s) for s, _ in self.nodes), default=len(self.start))


def _fasta(path, seqs):
    with open(path, "w") as fh:
        for name, s in seqs:
            fh.write(f">{name}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    return path


def search_site(pool, ref, contig, a_pos, b_pos, r_tails, l_tails, rules, out_dir, max_nodes, fanout, log):
    """Arm B for one rule set: expand both sides, then look for any R x L overlap or a re-entry closure."""
    seed_r = max(r_tails.values(), key=len)
    seed_l = max(l_tails.values(), key=len)
    site_r = {f"tailR:{k}": v for k, v in r_tails.items()}
    site_l = {f"tailL:{k}": revcomp(v) for k, v in l_tails.items()}
    t0 = time.time()
    R = SideSearch(pool, seed_r, site_r, rules, "R", max_nodes=max_nodes, fanout=fanout).run(log)
    L = SideSearch(pool, revcomp(seed_l), site_l, rules, "L", max_nodes=max_nodes, fanout=fanout).run(log)
    log(f"    {rules.name}: R {len(R.nodes)} nodes reach {R.reach} bp, L {len(L.nodes)} nodes reach {L.reach} bp, "
        f"{time.time()-t0:.0f}s")

    # closure 1: any R node overlapping any L node. The R nodes are indexed once and every L node is mapped to them.
    work = os.path.join(out_dir, f"work_{rules.name}")
    os.makedirs(work, exist_ok=True)
    r_seqs = [(f"R{i}", s) for i, (s, _) in enumerate(R.nodes)]
    idx = mappy.Aligner(_fasta(os.path.join(work, "r_nodes.fa"), r_seqs), preset="map-hifi")
    best = None
    if idx:
        for j, (s_rc, used_l) in enumerate(L.nodes):
            s = revcomp(s_rc)                                   # back to reference orientation
            for h in idx.map(s):
                if h.mlen < 300 or h.mlen / max(h.blen, 1) < rules.min_identity or h.strand != 1:
                    continue
                r_seq = dict(r_seqs)[h.ctg]
                br = bridge_tails({"R": r_seq}, {"L": s}, min_overlap=300, min_identity=rules.min_identity)
                if br and (best is None or br.size < best[0].size):
                    best = (br, h.ctg, j)
            if best:
                break
    # closure 2: an R node re-entering the reference at the partner breakpoint (and the mirror on L)
    reentry = None
    for s, _ in sorted(R.nodes, key=lambda x: -len(x[0]))[:50]:
        hit = ref.reentry_right(s, contig, a_pos)
        if hit and abs(hit[0] - (b_pos + 1)) <= 300:
            reentry = ("R", len(s), hit[1]); break
    if reentry is None:
        for s_rc, _ in sorted(L.nodes, key=lambda x: -len(x[0]))[:50]:
            s = revcomp(s_rc)
            hit = ref.reentry_left(s, contig, b_pos)
            if hit and abs(hit[0] - a_pos) <= 300:
                reentry = ("L", len(s), hit[1]); break

    closed, how, size, seq = False, "", 0, ""
    if best is not None:
        closed, how, size, seq = True, f"overlap {best[0].overlap}", best[0].size, best[0].seq
    elif reentry is not None:
        closed, how, size = True, f"reentry_{reentry[0].lower()}", reentry[2]
    branchy = sum(v for k, v in (R.branch_census | L.branch_census).items() if k >= 2)
    row = dict(arm="B", rules=rules.name, note=rules.note, closed=int(closed), how=how, size=size,
               reach_r=R.reach, reach_l=L.reach, nodes_r=len(R.nodes), nodes_l=len(L.nodes),
               branch_nodes=branchy,
               nodes_with_1=(R.branch_census[1] + L.branch_census[1]),
               nodes_with_0=(R.branch_census[0] + L.branch_census[0]),
               deaths=";".join(f"{k}={v}" for k, v in sorted((R.deaths + L.deaths).items())),
               seconds=round(time.time() - t0, 1))
    if seq:
        _fasta(os.path.join(out_dir, f"closed_{rules.name}.fa"), [(f"{contig}:{a_pos}-{b_pos} {how} len={size}", seq)])
        hit = ref.scan_reference(seq, "R", min_block=2000, contig=contig)
        row["runaway_block"] = "" if hit is None else f"{hit[1]}:{hit[2]} after {hit[0]} bp"
    _fasta(os.path.join(out_dir, f"longest_{rules.name}.fa"),
           [("R_longest", max((s for s, _ in R.nodes), key=len)),
            ("L_longest", revcomp(max((s for s, _ in L.nodes), key=len)))])
    return row, R, L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contig"); ap.add_argument("--pos", type=int); ap.add_argument("--end", type=int)
    ap.add_argument("--sites", help="file of '<short contig> <start> <end>' lines: every site is run in THIS "
                                    "process, so the 61 GB pool index is loaded once (one process per site ran "
                                    "the node out of memory at six of them, 72 GB resident each)")
    ap.add_argument("--contig-prefix", default="", help="prepended to the short contig names of --sites")
    ap.add_argument("--root", help="with --sites: <root>/<short contig>/ holds the big1k and signals tables")
    ap.add_argument("--out-root", help="with --sites: results go to <out-root>/<short contig>_<start>/")
    ap.add_argument("--candidates", required=True); ap.add_argument("--signals", required=True)
    ap.add_argument("--ref", required=True); ap.add_argument("--pool", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--arms", default="B", help="comma list: B (path search), C (recruit and assemble)")
    ap.add_argument("--rules", default="S0,S1,S2,S3,S4")
    ap.add_argument("--max-nodes", type=int, default=2000)
    ap.add_argument("--fanout", type=int, default=0, help="keep only the N best branches per node (0 = all); 1 = the greedy walk")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--assembler", default="/home/shuaiw/miniconda3/envs/methy3/bin/hifiasm")
    ap.add_argument("--rounds", type=int, default=10, help="arm C: max recruit/assemble rounds")
    a = ap.parse_args()
    sites = []
    if a.sites:
        for line in open(a.sites):
            f = line.split()
            if len(f) >= 3:
                sites.append((f[0], int(f[1]), int(f[2])))
    else:
        sites = [(a.contig, a.pos, a.end)]
    t0 = time.time()
    ref = RefIndex(a.ref)
    print(f"reference indexed in {time.time()-t0:.0f}s", flush=True)
    t0 = time.time()
    pool = ReadPool(os.path.join(a.pool, "pool.fa"), n_threads=a.threads)
    print(f"pool: {pool.n} reads, index {pool.index_seconds}s ({time.time()-t0:.0f}s total)", flush=True)
    for short, pos, end in sites:
        run_one(a, ref, pool, short, pos, end)


def run_one(a, ref, pool, short, pos, end):
    contig = (a.contig_prefix + short) if a.sites else short
    candidates = os.path.join(a.root, short, f"{short}.big1k.tsv") if a.sites else a.candidates
    signals = os.path.join(a.root, short, f"{short}.signals.tsv") if a.sites else a.signals
    out = os.path.join(a.out_root, f"{short}_{pos}") if a.sites else a.out
    os.makedirs(out, exist_ok=True)
    a = argparse.Namespace(**{**vars(a), "out": out})

    def log(m):
        print(m, flush=True)
        with open(os.path.join(out, "run.log"), "a") as fh:
            fh.write(m + "\n")

    log(f"== {contig}:{pos}-{end}  arms={a.arms}  {time.strftime('%H:%M:%S')}")
    try:
        r_tails, l_tails, info = load_site(candidates, signals, contig, pos, end, ref)
    except SystemExit as exc:
        log(f"   skipped: {exc}")
        return
    log(f"site: {info}")
    a.contig, a.pos, a.end = contig, pos, end
    rows = []
    if "B" in a.arms:
        want = a.rules.split(",")
        for rules in [r for r in RULE_SETS if r.name in want]:
            log(f"  arm B, {rules}")
            row, R, L = search_site(pool, ref, a.contig, a.pos, a.end, r_tails, l_tails, rules, a.out,
                                    a.max_nodes, a.fanout or None, log)
            rows.append(row)
            log(f"  -> {row}")
            with open(os.path.join(a.out, f"branch_census_{rules.name}.tsv"), "w") as fh:
                fh.write("side\tqualifying_reads\tnodes\n")
                for side, S in (("R", R), ("L", L)):
                    for k, v in sorted(S.branch_census.items()):
                        fh.write(f"{side}\t{k}\t{v}\n")
    if "C" in a.arms:
        from recruit_assemble import recruit_and_assemble
        rows.append(recruit_and_assemble(pool, ref, a.contig, a.pos, a.end, r_tails, l_tails, a.out,
                                         assembler=a.assembler, rounds=a.rounds, threads=a.threads, log=log))
    if rows:
        keys = sorted({k for r in rows for k in r})
        with open(os.path.join(a.out, "summary.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["arm", "rules", "closed", "how", "size"] +
                               [k for k in keys if k not in ("arm", "rules", "closed", "how", "size")],
                               delimiter="\t", extrasaction="ignore")
            w.writeheader(); w.writerows(rows)
    log(f"== done {time.strftime('%H:%M:%S')}")


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
