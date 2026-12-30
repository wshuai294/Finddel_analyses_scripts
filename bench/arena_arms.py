#!/usr/bin/env python3
"""Arms B and C on the simulated repeat-insertion sites, with the read pool loaded once.

Arm A is the pipeline itself (`finddel extend` -> refine -> vcf), run by the case wrapper. This script runs the
other two arms on the SAME candidate rows, the SAME clipped tails and the SAME pool, so the three arms differ
only in what happens after the seeds are in hand:

  B  greedy + backtracking : every branch of the walk is explored (bench/path_search.py), which separates a
                             failure of the CHOICE from a failure of the qualification rule;
  C  recruit and assemble  : the pool only grows and the whole pool is re-assembled every round
                             (bench/recruit_assemble.py), so no read order is ever committed to.

Both are imported unchanged - the code that runs here is the code that runs on susan. What this script adds is
the truth-to-candidate matching (the pipeline's breakpoint is not exactly the simulated position) and one
uniform output: `arms.tsv` plus, per site and arm, `reported/<arch>__<arm>.fa` holding what that arm believes
the inserted sequence is (the complete insert when it closed, the recovered novel sequence when it did not),
which bench/arena_report.py then scores against the simulated payload.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.environ.get("FINDDEL_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import mappy  # noqa: E402
import pandas as pd  # noqa: E402

import path_search  # noqa: E402
from recruit_assemble import recruit_and_assemble  # noqa: E402

from finddel.pair import RefIndex  # noqa: E402
from finddel.pool import ReadPool  # noqa: E402


def write_fasta(path, seqs):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        for nm, s in seqs:
            if not s:
                continue
            fh.write(f">{nm}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def read_fasta_dict(path):
    out, nm, buf = {}, None, []
    if not os.path.exists(path):
        return out
    for line in open(path):
        if line.startswith(">"):
            if nm:
                out[nm] = "".join(buf)
            nm, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if nm:
        out[nm] = "".join(buf)
    return out


def nearest_row(cand, contig, pos, window):
    """The candidate row the pipeline itself would extend at this simulated position.

    An insertion's breakpoint as the reads place it is a few bases from the simulated one, so an exact match on
    the position would silently skip sites. Preference: a two-sided insertion row, then support, then distance."""
    m = cand[(cand.contig == contig) & ((cand.start - pos).abs() <= window)]
    if not len(m):
        return None
    order = {"INS_PAIR": 0, "REP_PAIR": 1}
    m = m.assign(_o=[order.get(str(t), 2) for t in m["type"]],
                 _d=(m.start - pos).abs())
    m = m.sort_values(["_o", "support", "_d"], ascending=[True, False, True])
    return m.iloc[0]


def _rc(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def blocks_of(seq, host_idx, min_gap=500, min_block=500):
    """Alignment blocks of a contig against the host, SPLIT at every indel of >= min_gap bases.

    Without the split this whole comparison is biased against the assembly arm: minimap2 (asm20) chains the two
    flanks of an insertion into ONE alignment whose CIGAR carries the insertion as a single gap, so a contig that
    spans the insertion reports one block covering everything. `recruit_assemble.anchor_report` then finds its R
    and L anchor in the SAME hit, computes a negative query gap and calls the spanning contig a reference
    haplotype: measured here on the pilot, where the contigs of A0 / A2 / A5 carried the complete payload while
    the arm reported nothing (2026-09-20). The arena therefore re-derives closure from the final assembly itself.

    Returns (oriented sequence, [(r_st, r_en, q_st, q_en)]) with the contig flipped when it aligns reverse."""
    fwd = sum(h.mlen for h in host_idx.map(seq) if h.strand == 1)
    rev = sum(h.mlen for h in host_idx.map(seq) if h.strand == -1)
    if rev > fwd:
        seq = _rc(seq)
    out = []
    for h in host_idx.map(seq):
        if h.strand != 1 or h.mlen < min_block:
            continue
        r, q, b_r, b_q = h.r_st, h.q_st, h.r_st, h.q_st
        for ln, op in (h.cigar or [[h.blen, 0]]):
            if op == 0:
                r += ln; q += ln
            elif op in (1, 2):
                if ln >= min_gap:
                    if r - b_r >= min_block and q - b_q >= min_block:
                        out.append((b_r, r, b_q, q))
                    r += ln if op == 2 else 0
                    q += ln if op == 1 else 0
                    b_r, b_q = r, q
                    continue
                r += ln if op == 2 else 0
                q += ln if op == 1 else 0
        if r - b_r >= min_block and q - b_q >= min_block:
            out.append((b_r, r, b_q, q))
    return seq, sorted(out, key=lambda b: b[2])


def span_insert(seq, host_idx, a_pos, b_pos, flank=500, min_insert=300, slack=300):
    """The bases of a contig lying BETWEEN the two breakpoint flanks, or '' when it does not carry both.

    `flank` is the project's anchor length (500 bp), not the 4 kb of `recruit_assemble.anchor_report`: an
    assembled contig often ends a few hundred bases past the junction, and demanding 4 kb of host on each side
    discards a contig that carries the WHOLE insertion. Measured at af0.15_rel0_s1 A3, where ptg000004l holds
    the complete 24,000 bp payload with 858 bp of host on one side and 894 bp on the other."""
    seq, blocks = blocks_of(seq, host_idx)
    r_b = [b for b in blocks if b[0] <= a_pos - flank and a_pos - slack <= b[1] <= a_pos + slack]
    l_b = [b for b in blocks if b[1] >= b_pos + flank and b_pos - slack <= b[0] <= b_pos + slack]
    if not (r_b and l_b):
        return ""
    r = max(r_b, key=lambda b: b[1] - b[0]); l = max(l_b, key=lambda b: b[1] - b[0])
    return seq[r[3]:l[2]] if l[2] - r[3] >= min_insert else ""


def novel_parts(seq, host_idx, min_novel=300):
    """The stretches of a contig the host cannot explain: what this arm actually recovered."""
    seq, blocks = blocks_of(seq, host_idx)
    if not blocks:
        return [seq] if len(seq) >= min_novel else []
    out, cur = [], 0
    for _, _, q_st, q_en in blocks:
        if q_st - cur >= min_novel:
            out.append(seq[cur:q_st])
        cur = max(cur, q_en)
    if len(seq) - cur >= min_novel:
        out.append(seq[cur:])
    return out


def res_closed(row):
    return int(row.get("closed", 0) or 0) == 1


def reentry_insert(ref, R, L, contig, a_pos, b_pos, slack=300, top=50):
    """The inserted sequence of a re-entry closure, rebuilt from the walk's own nodes.

    Same rule as `path_search.search_site`: the first of the 50 longest nodes whose extension re-enters the
    reference at the partner breakpoint. `RefIndex._junction` returns (position, novel_len), and the novel part
    is the prefix of an R node and the suffix of an L node (reference orientation)."""
    for s_, _ in sorted(R.nodes, key=lambda x: -len(x[0]))[:top]:
        hit = ref.reentry_right(s_, contig, a_pos)
        if hit and abs(hit[0] - (b_pos + 1)) <= slack:
            return s_[:hit[1]]
    for s_rc, _ in sorted(L.nodes, key=lambda x: -len(x[0]))[:top]:
        s_ = _rc(s_rc)
        hit = ref.reentry_left(s_, contig, b_pos)
        if hit and abs(hit[0] - a_pos) <= slack:
            return s_[len(s_) - hit[1]:]
    return ""


def arm_c_result(site_out, host_idx, a_pos, b_pos):
    """Closure, insert and recovered novel sequence of arm C, re-derived from its FINAL assembly.

    EVERY spanning contig is reported, not only the longest: at a multi-allelic site the assembler resolves the
    haplotypes into one contig each, and keeping one of them credited the arm with half the site and looked
    exactly like a collapse (af1.0_rel0_s1 A7: ptg000002l carries allele 1 at raw identity 1.0000 and
    ptg000001l allele 2 at 1.0000, and the arm was scored ALLELE_MISSED for allele 2)."""
    ctgs = last_round_contigs(os.path.join(site_out, "assembly"))
    spans, recs = [], []
    for nm, s in ctgs:
        ins = span_insert(s, host_idx, a_pos, b_pos)
        if ins:
            spans.append((f"C_insert_{nm}", ins))
    if spans:
        return True, sorted(spans, key=lambda r: -len(r[1])), len(ctgs)
    k = 0
    for nm, s in ctgs:
        for part in novel_parts(s, host_idx):
            k += 1
            recs.append((f"C_novel{k}_{nm}", part))
        if k >= 8:
            break
    return False, recs, len(ctgs)


def last_round_contigs(work):
    """The contigs of the final hifiasm round of arm C."""
    best, best_r = None, -1
    for f in glob.glob(os.path.join(work, "r*.p_ctg.fa")) + glob.glob(os.path.join(work, "r*.bp.p_ctg.fa")):
        base = os.path.basename(f)
        try:
            r = int(base.split(".")[0][1:])
        except ValueError:
            continue
        if r > best_r:
            best, best_r = f, r
    return list(read_fasta_dict(best).items()) if best else []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim-dir", required=True, help="holds truth.tsv, reads.fq and ref_multi.fa")
    ap.add_argument("--candidates", required=True); ap.add_argument("--signals", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--arms", default="B,C"); ap.add_argument("--rules", default="S0")
    ap.add_argument("--max-nodes", type=int, default=600)
    ap.add_argument("--fanout", type=int, default=0)
    ap.add_argument("--rounds", type=int, default=8)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--window", type=int, default=500)
    ap.add_argument("--only-arch", default="", help="comma list of architectures, for testing one site")
    ap.add_argument("--reuse", action="store_true",
                    help="arm C: score the assembly already in the output directory instead of assembling again")
    ap.add_argument("--assembler", default="/home/shuaiw/miniconda3/envs/methy3/bin/hifiasm")
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    log_path = os.path.join(a.out, "arms.log")

    def log(m):
        print(m, flush=True)
        with open(log_path, "a") as fh:
            fh.write(m + "\n")

    ref_fa = os.path.join(a.sim_dir, "ref_multi.fa")
    if not os.path.exists(ref_fa):
        ref_fa = os.path.join(a.sim_dir, "ref.fa")
    t0 = time.time()
    ref = RefIndex(ref_fa)
    # rescoring an assembly that is already on disk needs no pool, and building one costs minutes per case
    pool = None
    if not (a.reuse and set(a.arms.split(",")) == {"C"}):
        pool = ReadPool.from_fastq(os.path.join(a.sim_dir, "reads.fq"), os.path.join(a.out, "pool"),
                                   n_threads=a.threads)
    log(f"reference {ref_fa}, pool {pool.n if pool else 'not loaded (rescoring)'}, {time.time()-t0:.0f}s")

    truth = list(csv.DictReader(open(os.path.join(a.sim_dir, "truth.tsv")), delimiter="\t"))
    sites, seen = [], set()
    for t in truth:
        key = (t["contig"], int(t["start"]))
        if key in seen:
            continue                      # A7's two alleles are one site
        seen.add(key)
        if a.only_arch and t["arch"] not in a.only_arch.split(","):
            continue
        sites.append((t["contig"], int(t["start"]), t["arch"]))

    cand = pd.read_csv(a.candidates, sep="\t", low_memory=False)
    host_idx = mappy.Aligner(seq=ref.idx.seq(sites[0][0]), preset="asm20")
    rows = []
    for contig, pos, arch in sites:
        row = nearest_row(cand, contig, pos, a.window)
        if row is None:
            log(f"== {arch} {pos}: no candidate row within {a.window} bp")
            for arm in a.arms.split(","):
                rows.append(dict(arch=arch, pos=pos, arm=arm, closed=0, how="no_candidate_row"))
            continue
        start, end = int(row.start), int(row.end)
        site_out = os.path.join(a.out, f"{arch}_{pos}")
        os.makedirs(site_out, exist_ok=True)
        log(f"== {arch} {pos} -> candidate {row['type']} {start}-{end} support {row.support}")
        try:
            r_tails, l_tails, info = path_search.load_site(a.candidates, a.signals, contig, start, end, ref)
        except SystemExit as exc:
            log(f"   no usable tails: {exc}")
            for arm in a.arms.split(","):
                rows.append(dict(arch=arch, pos=pos, arm=arm, closed=0, how="no_tails",
                                 candidate_type=str(row["type"]), support=int(row.support)))
            continue
        log(f"   {info}")
        common = dict(arch=arch, pos=pos, cand_start=start, cand_end=end, candidate_type=str(row["type"]),
                      support=int(row.support), r_tails=info["n_r_tails"], l_tails=info["n_l_tails"],
                      r_clusters=info["r_clusters"], l_clusters=info["l_clusters"])
        if "B" in a.arms:
            for rules in [r for r in path_search.RULE_SETS if r.name in a.rules.split(",")]:
                res, R, L = path_search.search_site(pool, ref, contig, start, end, r_tails, l_tails, rules,
                                                    site_out, a.max_nodes, a.fanout or None, log)
                seqs = []
                closed_fa = read_fasta_dict(os.path.join(site_out, f"closed_{rules.name}.fa")) \
                    if res_closed(res) else {}
                if closed_fa:
                    seqs = [(f"{arch}_B_closed", list(closed_fa.values())[0])]
                else:
                    # A re-entry closure has a size but `search_site` writes no sequence for it, and scoring the
                    # LONGEST NODE in its place made every such closure look 10x too long (it is not: at
                    # af1.0_rel0_s1 the two re-entry closures report 24,007 and 23,495 bp against payloads of
                    # 24,000 and 23,487). The closing node is found again here by the rule search_site used,
                    # and `_junction` gives the novel part: the first novel_len bases on the R side, the last
                    # novel_len on the L side.
                    ins = ""
                    if res_closed(res):
                        ins = reentry_insert(ref, R, L, contig, start, end)
                    if ins:
                        seqs = [(f"{arch}_B_closed_reentry", ins)]
                    else:
                        longest = read_fasta_dict(os.path.join(site_out, f"longest_{rules.name}.fa"))
                        seqs = [(f"{arch}_B_{k}", v) for k, v in longest.items()]
                write_fasta(os.path.join(a.out, "reported", f"{arch}__B.fa"), seqs)
                rows.append({**common, **res, "arm": "B"})
        if "C" in a.arms:
            have = last_round_contigs(os.path.join(site_out, "assembly"))
            if a.reuse and have:
                log(f"   arm C: reusing the {len(have)} contig(s) of the last round in {site_out}")
                res = dict(arm="C", how="reused", seconds="")
            else:
                res = recruit_and_assemble(pool, ref, contig, start, end, r_tails, l_tails, site_out,
                                           assembler=a.assembler, rounds=a.rounds, threads=a.threads, log=log)
            closed, seqs, n_ctg = arm_c_result(site_out, host_idx, start, end)
            res["closed"] = int(closed)
            res["size"] = max((len(s) for _, s in seqs), default=0)
            res["contigs_final"] = n_ctg
            if closed:
                res["how"] = "assembly spans both flanks"
            write_fasta(os.path.join(a.out, "reported", f"{arch}__C.fa"),
                        [(f"{arch}_{nm}", sq) for nm, sq in seqs])
            rows.append({**common, **res, "arm": "C"})
    old = {}
    prev = os.path.join(a.out, "arms.tsv")
    if os.path.exists(prev):
        for r_ in csv.DictReader(open(prev), delimiter="\t"):
            old[(r_["arch"], r_["arm"])] = r_
    for r_ in rows:
        old.pop((r_["arch"], r_["arm"]), None)
    rows = rows + list(old.values())
    keys = ["arch", "pos", "arm", "closed", "how", "size"] + \
           sorted({k for r in rows for k in r} - {"arch", "pos", "arm", "closed", "how", "size"})
    with open(os.path.join(a.out, "arms.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    log(f"{len(rows)} arm results -> {os.path.join(a.out, 'arms.tsv')}")


if __name__ == "__main__":
    main()
