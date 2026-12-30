#!/usr/bin/env python3
"""Arm C: recruit and assemble, alternately, instead of extending one read at a time.

The greedy walk is an irreversible sequential commitment: the read chosen at step i is written into the seed and
every later inference rests on it, with no mechanism to revise it when new reads contradict it (shuai, 2026-09-20).
Here the read pool only grows, and every round re-assembles the WHOLE pool, so the previous round's layout has no
privileged status; the bait of the next round is an assembler consensus rather than one read, so a single read's
errors never enter it; and repeats and haplotypes are handled by the assembler's own transitive reduction, bubble
popping and tip removal - and, more usefully, they SHOW in its output:

  pool grows, contig count grows, total length flat  -> a repeat or several haplotypes;
  two contigs of nearly equal length, few differences -> two strains;
  pool stops growing with the anchors still apart     -> a real coverage gap.

Recruitment is deliberately permissive (no identity gate, no cap): over-recruiting costs nothing because unrelated
reads become low-coverage isolated branches that the assembler drops. Precision is the assembler's job.

Imported by bench/path_search.py so both arms share one loaded read pool. Nothing under finddel/ is modified.
"""
from __future__ import annotations

import os
import subprocess
import time

import mappy

from finddel.extend import revcomp


def _write_fasta(path, seqs):
    with open(path, "w") as fh:
        for name, s in seqs:
            fh.write(f">{name}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    return path


def _gfa_to_fasta(gfa, fasta):
    n = 0
    with open(fasta, "w") as out:
        for line in open(gfa):
            if line.startswith("S\t"):
                f = line.split("\t")
                out.write(f">{f[1]}\n{f[2].strip()}\n"); n += 1
    return n


def _n50(lengths):
    if not lengths:
        return 0
    tot = sum(lengths); acc = 0
    for l in sorted(lengths, reverse=True):
        acc += l
        if acc >= tot / 2:
            return l
    return 0


def assemble(reads, work, prefix, assembler, threads, log):
    """hifiasm on the pool; returns [(name, sequence)] of the primary contigs ([] when it produced nothing)."""
    os.makedirs(work, exist_ok=True)
    fa = _write_fasta(os.path.join(work, f"{prefix}.reads.fa"), reads)
    out = os.path.join(work, prefix)
    cmd = [assembler, "-o", out, "-t", str(threads), "-f", "0", "--primary", fa]
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        log(f"      hifiasm failed ({p.returncode}): {p.stderr.strip().splitlines()[-1] if p.stderr.strip() else ''}")
        return []
    ctgs = []
    for cand in (f"{out}.p_ctg.gfa", f"{out}.bp.p_ctg.gfa", f"{out}.asm.p_ctg.gfa"):
        if os.path.exists(cand):
            f2 = cand.replace(".gfa", ".fa")
            if _gfa_to_fasta(cand, f2):
                name, buf = None, []
                for line in open(f2):
                    if line.startswith(">"):
                        if name:
                            ctgs.append((name, "".join(buf)))
                        name, buf = line[1:].split()[0], []
                    else:
                        buf.append(line.strip())
                if name:
                    ctgs.append((name, "".join(buf)))
            break
    log(f"      hifiasm: {len(ctgs)} contig(s), {sum(len(s) for _, s in ctgs)} bp, {time.time()-t0:.0f}s")
    return ctgs


def anchor_report(ctgs, host, a_pos, b_pos, flank=4000, min_block=1000, min_insert=500):
    """Which assembled contig carries which breakpoint flank, and does one carry both?

    R anchor = the reference ending at a_pos (the last base before the insertion), L anchor = the reference from
    b_pos on. A contig that carries both, in order and orientation, spans the insertion."""
    al = mappy.Aligner(seq=host, preset="asm20")
    out = []
    for name, seq in ctgs:
        hits = [h for h in al.map(seq) if h.mlen >= min_block]
        r_hit = [h for h in hits if h.r_st <= a_pos - flank and h.r_en >= a_pos - 50]
        l_hit = [h for h in hits if h.r_en >= b_pos + flank and h.r_st <= b_pos + 50]
        span = ""; ref_hap = False
        if r_hit and l_hit:
            r = max(r_hit, key=lambda h: h.mlen); l = max(l_hit, key=lambda h: h.mlen)
            if r.strand == l.strand:
                q_r_end = r.q_en if r.strand == 1 else len(seq) - r.q_st
                q_l_start = l.q_st if l.strand == 1 else len(seq) - l.q_en
                gap = q_l_start - q_r_end
                # a contig carrying both flanks with (almost) nothing between them is the REFERENCE haplotype,
                # the reads without the insertion; only a real gap is a spanned insertion
                span = f"{gap}" if gap >= min_insert else ""
                ref_hap = gap < min_insert
        out.append(dict(contig=name, length=len(seq), blocks=len(hits), r_anchor=bool(r_hit), l_anchor=bool(l_hit),
                        insert_len=span, ref_haplotype=bool(r_hit and l_hit and not span),
                        seq=seq))
    return out


def new_tips(rep, a_pos, b_pos, host, tip=5000, min_novel=300, anchored_only=False):
    """Baits for the next round: the ENDS of every contig that are still growing.

    shuai, 2026-09-20: assemble the pool, take the several seeds the contigs give, and recruit from each of them
    separately - but only from "延伸的那段", the growing end. A contig end that sits inside the reference is
    anchored and needs no bait, and a stretch the host does not explain that lies BETWEEN two host blocks is
    bounded on both sides, so it is not a growth point either. What is left is exactly the contig ends whose last
    `min_novel` bases the host cannot explain: that is where the assembly can still be pushed outward.
    Every contig is considered, not only the two anchored ones, because a piece of the insertion that carries
    neither flank assembles into a contig of its own and would otherwise never be reached."""
    al = mappy.Aligner(seq=host, preset="asm20")
    tips = []
    for r in rep:
        if anchored_only and not (r["r_anchor"] or r["l_anchor"]):
            continue
        seq = r["seq"]
        blocks = sorted((h.q_st, h.q_en) for h in al.map(seq) if h.mlen >= 1000)
        if blocks:
            left_free = blocks[0][0] >= min_novel                      # the 5' end is not reference
            right_free = len(seq) - max(b[1] for b in blocks) >= min_novel
        else:
            left_free = right_free = len(seq) >= min_novel             # nothing of it is reference
        if left_free:
            tips.append((f"{r['contig']}:start", seq[:tip]))
        if right_free:
            tips.append((f"{r['contig']}:end", seq[-tip:]))
    return tips


def recruit_and_assemble(pool, ref, contig, a_pos, b_pos, r_tails, l_tails, out_dir, assembler, rounds, threads,
                         log, max_pool=20000):
    """Round 0 pool = the site's own reads + everything the two seeds and the two flanks recruit; then iterate."""
    work = os.path.join(out_dir, "assembly")
    os.makedirs(work, exist_ok=True)
    host = ref.idx.seq(contig) or ""
    if not host:
        raise SystemExit(f"cannot read {contig} from the reference")
    seed_r = max(r_tails.values(), key=len)
    seed_l = max(l_tails.values(), key=len)
    ids = set(r_tails) | set(l_tails)
    baits = [seed_r[-5000:], seed_l[:5000],
             host[max(0, a_pos - 10000):a_pos], host[b_pos - 1:b_pos - 1 + 10000]]
    rows = []
    prev = -1
    closed, insert_len, insert_seq, how = False, 0, "", ""
    for rnd in range(rounds):
        t0 = time.time()
        for b in baits:
            if len(b) >= 500 and len(ids) < max_pool:
                ids |= {rid for rid, _ in pool.recruit(b, min_match=500)}
        if len(ids) == prev:
            log(f"    round {rnd}: the pool stopped growing at {len(ids)} reads")
            rows.append(dict(round=rnd, pool=len(ids), note="pool stopped growing"))
            break
        prev = len(ids)
        reads = list(pool.get(sorted(ids)).items())
        log(f"    round {rnd}: pool {len(reads)} reads ({sum(len(s) for _, s in reads)/1e6:.1f} Mb)")
        ctgs = assemble(reads, work, f"r{rnd}", assembler, threads, log)
        if not ctgs:
            rows.append(dict(round=rnd, pool=len(reads), contigs=0, note="assembler produced nothing"))
            break
        rep = anchor_report(ctgs, host, a_pos, b_pos)
        lens = [r["length"] for r in rep]
        anchored = [r for r in rep if r["r_anchor"] or r["l_anchor"]]
        spanning = [r for r in rep if r["insert_len"]]
        rows.append(dict(round=rnd, pool=len(reads), contigs=len(ctgs), total_bp=sum(lens), n50=_n50(lens),
                         anchored=len(anchored), spanning=len(spanning),
                         reference_haplotype=sum(1 for r in rep if r["ref_haplotype"]),
                         anchored_lengths=",".join(str(r["length"]) for r in anchored[:6]),
                         seconds=round(time.time() - t0, 1)))
        log(f"      contigs {len(ctgs)}, total {sum(lens)} bp, N50 {_n50(lens)}, anchored {len(anchored)}, "
            f"spanning {len(spanning)}, reference-haplotype {sum(1 for r in rep if r['ref_haplotype'])}")
        if spanning:
            s = spanning[0]
            closed, insert_len, how = True, int(s["insert_len"]), "assembly spans both flanks"
            insert_seq = s["seq"]
            _write_fasta(os.path.join(out_dir, "assembled_span.fa"),
                         [(f"{contig}:{a_pos}-{b_pos} spanning contig {s['contig']} insert={insert_len}", insert_seq)])
            log(f"      CLOSED: contig {s['contig']} ({s['length']} bp) carries both flanks, insert {insert_len} bp")
            break
        tips = new_tips(rep, a_pos, b_pos, host)
        log(f"      {len(tips)} bait(s) from {len(ctgs)} contig(s) for the next round")
        baits = [t for _, t in tips] or baits
    with open(os.path.join(out_dir, "rounds.tsv"), "w") as fh:
        keys = sorted({k for r in rows for k in r})
        fh.write("\t".join(keys) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")
    last = rows[-1] if rows else {}
    return dict(arm="C", rules="hifiasm", note="recruit and assemble", closed=int(closed), how=how,
                size=insert_len, nodes_r=last.get("contigs", 0), nodes_l=last.get("pool", 0),
                deaths=str(last.get("note", "")), seconds=sum(r.get("seconds", 0) for r in rows))
