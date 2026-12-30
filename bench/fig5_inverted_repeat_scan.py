#!/usr/bin/env python
"""Inverted repeats of the elements shared by a CPR genome and another lineage (Figure 5, the seven pairs of panel a).

Question (shuai 2026-12-08): do the elements of Figure 5 carry the two inverted repeats of the CPR LSR elements
(Figure 3: element = s . U1 . rc(s) | rc(e) . U2 . e, an inverted copy of the start arm and of the end arm inside the
element, abutting at the internal site)?

Input = fig5_lsr_host_source_data_a_blocks.csv (one row per shared block; block coordinates are 1-based on the contig).
Every copy of a block that is in an assembly is scanned, on the CPR side and on the other side: one row per
(sequence, block). The copies that exist only as a Finddel insertion (cpr_block_in_assembly == no) are not in a contig;
their rows are read from the Figure 3 scan (--fig3-scan, the same strict rule on the insert sequence).

Two scans of every copy:
  strict     the arm rule of bench/lsr_inverted_junction_noncpr.py with the block as the element: blastn (task blastn,
             word 7, no dust, evalue 1e-2, identity >= 70) of E[1..L] and E[n-L+1..n] against E, L = min(2,500, n / 2);
             an arm = a minus-strand HSP that touches the element start (end) within 12 nt, >= 30 bp at >= 90 %
             identity, subject disjoint from the query; the longest such HSP.
  tolerant   a block is the aligned part of two copies, not the element (the att core and whatever differs at the ends
             are outside it), so the strict rule can miss an arm that starts beyond a block end. The window block +-
             --flank is aligned to itself on the minus strand (same blastn settings) and every inverted pair (two
             disjoint copies, >= --minlen bp at >= --minpid %) is listed. start-arm candidate = a pair whose left copy
             starts within --tol bp of the block start and whose right copy lies inside the block; end-arm candidate =
             the mirror at the block end. two_units = a start-arm and an end-arm candidate whose inner copies abut
             (|gap| <= --gap): the architecture of Figure 3.
Output (--out): ir_scan.tsv (one row per copy), ir_pairs.tsv (every inverted pair of every window, with its place
relative to the block), ir_summary.tsv (one row per pair of Figure 5).

Run (login node, a few minutes, 8 threads):
  python bench/fig5_inverted_repeat_scan.py --threads 8
"""
import argparse
import csv
import glob
import os
import subprocess
import tempfile
from multiprocessing import Pool

F = "/groups/banfield/projects/multienv/findel"
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BLASTN = "/shared/software/bin/blastn"
A = None


def find_fasta(sid):
    sample = sid.rsplit("_", 2)[0]
    for pat in (f"{F}/batch/*/genomes/{sid}/{sid}.fa", f"{F}/public/*/{sample}/bins/{sid}.fasta"):
        hit = sorted(glob.glob(pat))
        if hit:
            return hit[0]
    raise FileNotFoundError(sid)


def read_one(path):
    name, seq = None, []
    for ln in open(path):
        if ln.startswith(">"):
            assert name is None, f"{path} holds more than one sequence"
            name = ln[1:].split()[0]
        else:
            seq.append(ln.strip())
    return name, "".join(seq).upper()


def blast(q, s, td, minus_only):
    open(td + "/q.fa", "w").write("".join(">%s\n%s\n" % kv for kv in q))
    open(td + "/s.fa", "w").write(">S\n%s\n" % s)
    out = subprocess.run(
        "%s -task blastn -word_size 7 -dust no -evalue 1e-2 -perc_identity 70 %s -num_threads 1 -query %s/q.fa "
        "-subject %s/s.fa -outfmt '6 qseqid qstart qend sstart send length pident'"
        % (BLASTN, "-strand minus" if minus_only else "", td, td),
        shell=True, check=True, capture_output=True, text=True).stdout
    for ln in out.splitlines():
        qn, qs, qe, ss, se, aln, pid = ln.split("\t")
        qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
        yield dict(q=qn, q1=qs, q2=qe, s1=min(ss, se), s2=max(ss, se), strand="-" if ss > se else "+", aln=int(aln),
                   pid=float(pid))


def strict_arms(E, td):
    """blast_self + pick_arm of bench/lsr_inverted_junction_noncpr.py (L 2,500, tol 12, >= 30 bp, >= 90 %)."""
    n = len(E)
    L = min(2500, n // 2)
    hits = []
    for h in blast([("s", E[:L]), ("e", E[-L:])], E, td, False):
        off = 0 if h["q"] == "s" else n - L
        h["q1"] += off
        h["q2"] += off
        hits.append(h)
    arms = {}
    for q in "se":
        best = None
        for h in hits:
            if h["q"] != q or h["strand"] != "-" or h["aln"] < 30 or h["pid"] < 90.0:
                continue
            if q == "s" and h["q1"] > 1 + 12:
                continue
            if q == "e" and h["q2"] < n - 12:
                continue
            if not (h["s2"] < h["q1"] or h["s1"] > h["q2"]):
                continue
            if best is None or (h["aln"], h["pid"]) > (best["aln"], best["pid"]):
                best = h
        arms[q] = best
    return arms


def task(job):
    sid, bs, be, pairs_id, side, lsr = job
    name, seq = read_one(find_fasta(sid))
    assert name == sid, (name, sid)
    n = len(seq)
    o = dict(pair_ids=pairs_id, side=side, sequence=sid, sequence_bp=n, block_start=bs, block_end=be,
             block_bp=be - bs + 1, lsr_genes=lsr)
    with tempfile.TemporaryDirectory(dir=A.tmp) as td:
        E = seq[bs - 1:be]
        arms = strict_arms(E, td)
        for q, tag in (("s", "strict_start_arm"), ("e", "strict_end_arm")):
            a = arms[q]
            o[tag] = "%d-%d|%d-%d" % (a["q1"] + bs - 1, a["q2"] + bs - 1, a["s1"] + bs - 1, a["s2"] + bs - 1) if a else ""
            o[tag + "_bp"] = a["q2"] - a["q1"] + 1 if a else ""
            o[tag + "_identity"] = a["pid"] if a else ""
        o["strict_call"] = {(1, 1): "both", (1, 0): "start_only", (0, 1): "end_only", (0, 0): "none"}[
            (int(bool(arms["s"])), int(bool(arms["e"])))]
        w1, w2 = max(1, bs - A.flank), min(n, be + A.flank)
        o["window"] = "%d-%d" % (w1, w2)
        o["flank_left_bp"], o["flank_right_bp"] = bs - w1, w2 - be
        W = seq[w1 - 1:w2]
        prs = []
        for h in blast([("w", W)], W, td, True):
            if h["aln"] < A.minlen or h["pid"] < A.minpid or not h["q2"] < h["s1"]:      # each pair once, copies disjoint
                continue
            l1, l2, r1, r2 = h["q1"] + w1 - 1, h["q2"] + w1 - 1, h["s1"] + w1 - 1, h["s2"] + w1 - 1
            p = dict(sequence=sid, pair_ids=pairs_id, side=side, block_start=bs, block_end=be, left_start=l1, left_end=l2,
                     right_start=r1, right_end=r2, left_bp=l2 - l1 + 1, right_bp=r2 - r1 + 1, aligned=h["aln"],
                     identity=h["pid"], left_start_minus_block_start=l1 - bs, right_end_minus_block_end=r2 - be,
                     spacer_bp=r1 - l2 - 1)
            ins = lambda a, b: a >= bs - A.tol and b <= be + A.tol
            p["start_arm_candidate"] = int(abs(l1 - bs) <= A.tol and ins(r1, r2))
            p["end_arm_candidate"] = int(abs(r2 - be) <= A.tol and ins(l1, l2))
            p["both_copies_in_block"] = int(l1 >= bs and r2 <= be)
            prs.append(p)
        prs.sort(key=lambda p: (-p["aligned"], p["left_start"]))
        sa = [p for p in prs if p["start_arm_candidate"] and not p["end_arm_candidate"]]
        ea = [p for p in prs if p["end_arm_candidate"] and not p["start_arm_candidate"]]
        whole = [p for p in prs if p["start_arm_candidate"] and p["end_arm_candidate"]]      # terminal inverted repeat
        two = [(s, e) for s in sa for e in ea if abs(e["left_start"] - s["right_end"] - 1) <= A.gap]
        fmt = lambda p: "%d-%d|%d-%d|%dbp|%.1f%%" % (p["left_start"], p["left_end"], p["right_start"], p["right_end"],
                                                   p["aligned"], p["identity"])
        o["inverted_pairs_in_window"] = len(prs)
        o["inverted_pairs_inside_block"] = sum(p["both_copies_in_block"] for p in prs)
        o["longest_inverted_pair"] = fmt(prs[0]) if prs else ""
        o["start_arm_candidates"] = ";".join(fmt(p) for p in sa)
        o["end_arm_candidates"] = ";".join(fmt(p) for p in ea)
        o["terminal_inverted_repeat"] = ";".join(fmt(p) for p in whole)
        o["two_units"] = int(bool(two))
        if two:
            s, e = max(two, key=lambda t: t[0]["aligned"] + t[1]["aligned"])
            o["two_units_start_arm_bp"], o["two_units_end_arm_bp"] = s["left_bp"], e["right_bp"]
            o["two_units_start_arm_identity"], o["two_units_end_arm_identity"] = s["identity"], e["identity"]
            o["internal_site_after"] = s["right_end"]
            o["gap_between_inner_copies"] = e["left_start"] - s["right_end"] - 1
            o["unit1_bp"], o["unit2_bp"] = s["right_end"] - s["left_start"] + 1, e["right_end"] - e["left_start"] + 1
            for p in prs:
                p["in_two_units"] = int(p is s or p is e)
    return o, prs


def main():
    global A
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--blocks", default=f"{R}/bench/figures/paper_final_v2/fig5_lsr_host/source_data/fig5_lsr_host_source_data_a_blocks.csv")
    ap.add_argument("--fig3-scan", default=f"{R}/bench/figures/paper_final_v2/fig3_cpr_indels/source_data/fig3_panel_e_inverted_repeat_elements.csv")
    ap.add_argument("--out", default=f"{F}/lsr_rna_scar/2026-12-08_fig5_pairs")
    ap.add_argument("--flank", type=int, default=3000)
    ap.add_argument("--tol", type=int, default=300, help="an arm candidate starts (ends) within this distance of the block start (end)")
    ap.add_argument("--gap", type=int, default=20, help="largest |gap| between the two inner copies of two_units")
    ap.add_argument("--minlen", type=int, default=30)
    ap.add_argument("--minpid", type=float, default=90.0)
    ap.add_argument("--threads", type=int, default=8)
    A = ap.parse_args()
    A.tmp = A.out + "/tmp"
    os.makedirs(A.tmp, exist_ok=True)
    rows = list(csv.DictReader(open(A.blocks)))
    jobs, ins = {}, {}
    for r in rows:
        if r["cpr_block_in_assembly"] == "yes":
            k = (r["cpr_sequence"], int(r["cpr_block_start"]), int(r["cpr_block_end"]), "CPR")
            jobs.setdefault(k, [set(), r["cpr_lsr_gene"]])[0].add(r["pair_id"])
        else:
            ins.setdefault((r["cpr_findel_record"], r["cpr_sequence"]), set()).add(r["pair_id"])
        k = (r["host_sequence"], int(r["host_block_start"]), int(r["host_block_end"]), "other lineage")
        jobs.setdefault(k, [set(), r["host_lsr_gene"]])[0].add(r["pair_id"])
    order = lambda p: int(p[1:])
    jl = sorted(((s, b, e, ",".join(sorted(v[0], key=order)), side, v[1]) for (s, b, e, side), v in jobs.items()),
                key=lambda j: (order(j[3].split(",")[0]), j[4] != "CPR", j[0], j[1]))
    with Pool(A.threads) as pool:
        res = pool.map(task, jl, chunksize=1)
    scan = [o for o, _ in res]
    pairs = [p for _, pr in res for p in pr]
    # the copies that are a Finddel insertion: the Figure 3 scan of the insert sequence (strict rule)
    f3 = {r["record_uid"]: r for r in csv.DictReader(open(A.fig3_scan)) if r["set"] == "LSR elements"}
    for (rec, sid), pids in sorted(ins.items()):
        r = f3[rec]
        both = r["two_inverted_repeats"] == "1"
        scan.append(dict(pair_ids=",".join(sorted(pids, key=order)), side="CPR", sequence=sid, block_bp=r["element_len"],
                         lsr_genes=r["recombinase_genes_in_element"], window="insert sequence of " + rec,
                         strict_start_arm=r["start_arm"], strict_start_arm_bp=r["start_arm_bp"],
                         strict_start_arm_identity=r["start_arm_identity"], strict_end_arm=r["end_arm"],
                         strict_end_arm_bp=r["end_arm_bp"], strict_end_arm_identity=r["end_arm_identity"],
                         strict_call="both" if both else ("start_only" if r["start_arm"] else "end_only" if r["end_arm"] else "none"),
                         two_units=int(both), two_units_start_arm_bp=r["start_arm_bp"], two_units_end_arm_bp=r["end_arm_bp"],
                         two_units_start_arm_identity=r["start_arm_identity"], two_units_end_arm_identity=r["end_arm_identity"],
                         internal_site_after=r["internal_site"], gap_between_inner_copies=r["gap_between_inner_copies"],
                         unit1_bp=r["unit1_size"], unit2_bp=r["unit2_size"]))
    scan.sort(key=lambda o: (order(o["pair_ids"].split(",")[0]), o["side"] != "CPR", o["sequence"]))
    cols = ["pair_ids", "side", "sequence", "sequence_bp", "block_start", "block_end", "block_bp", "lsr_genes", "window",
            "flank_left_bp", "flank_right_bp", "strict_call", "strict_start_arm", "strict_start_arm_bp",
            "strict_start_arm_identity", "strict_end_arm", "strict_end_arm_bp", "strict_end_arm_identity",
            "inverted_pairs_in_window", "inverted_pairs_inside_block", "longest_inverted_pair", "start_arm_candidates",
            "end_arm_candidates", "terminal_inverted_repeat", "two_units", "two_units_start_arm_bp",
            "two_units_start_arm_identity", "two_units_end_arm_bp", "two_units_end_arm_identity", "internal_site_after",
            "gap_between_inner_copies", "unit1_bp", "unit2_bp"]

    def write(path, rs, cs):
        with open(path, "w") as f:
            w = csv.DictWriter(f, cs, delimiter="\t", extrasaction="ignore", restval="")
            w.writeheader()
            w.writerows(rs)
    write(A.out + "/ir_scan.tsv", scan, cols)
    write(A.out + "/ir_pairs.tsv", pairs,
          ["pair_ids", "side", "sequence", "block_start", "block_end", "left_start", "left_end", "right_start", "right_end",
           "left_bp", "right_bp", "aligned", "identity", "spacer_bp", "left_start_minus_block_start",
           "right_end_minus_block_end", "both_copies_in_block", "start_arm_candidate", "end_arm_candidate", "in_two_units"])
    summ = []
    for pid in sorted({p for o in scan for p in o["pair_ids"].split(",")}, key=order):
        for side in ("CPR", "other lineage"):
            x = [o for o in scan if pid in o["pair_ids"].split(",") and o["side"] == side]
            summ.append(dict(pair_id=pid, side=side, copies=len(x), copies_two_units=sum(int(o["two_units"]) for o in x),
                             copies_strict_both=sum(o["strict_call"] == "both" for o in x),
                             copies_with_an_arm_candidate=sum(bool(o.get("start_arm_candidates") or o.get("end_arm_candidates")
                                                                   or o.get("strict_start_arm") or o.get("strict_end_arm")) for o in x),
                             copies_with_a_terminal_inverted_repeat=sum(bool(o.get("terminal_inverted_repeat")) for o in x),
                             sequences=",".join(o["sequence"] for o in x)))
    write(A.out + "/ir_summary.tsv", summ, list(summ[0]))
    for s in summ:
        print("\t".join(str(v) for v in s.values()))
    print("->", A.out)


if __name__ == "__main__":
    main()
