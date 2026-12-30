#!/usr/bin/env python
"""Data step of Supplementary Figure (Fig5 supp2): gene maps of five CPR / non-CPR shared-element pairs (L2, L4, L7, L11, L12).
Modelled on bench/R21093_gene_map_data.py (pyrodigal meta, Pfam 36 hmmsearch --cut_ga, tRNAscan-SE, mappy). Run once;
bench/plot_fig5_supp2_host_pair_gene_maps.py reads only the CSVs written here.

Inputs: the hand-over folder <data root>/share/cpr_host_pairs_2026-11-27 (pairs.tsv, sequences.tsv, cpr_genomes.fasta,
host_genomes.fasta, shared_blocks.fasta). One copy pair per pair id (CASES below, fixed by the caller).

Every track is cut in the orientation of the CPR block (the non-CPR window is reverse complemented when strand is -).
Gene-calling window = block +- GENE_FLANK (20 kb, or to the contig end), drawn = block +- DRAW_FLANK (4 kb, or to the contig end).
L4 since 2026-12-15 (shuai: panel b shows the OTHER CPR sequence of the element): the CPR track is the Katanobacteria contig
wwtp_slu1_18528_L (87,621 bp, GTDB genus JAAZNV01), whose assembly HOLDS the element (block 72194-81789, 9,596 bp, on the - strand
relative to the Syntrophorhabdus block wwtp_slu1_427_C:3078413-3088011, so the non-CPR window is reverse complemented as in L11 / L12).
It is an ordinary pair: no indel evidence on the CPR side (no INDEL entry), no built sequence.
L4N since 2026-12-15 (shuai: "第五对也应该画上去"): the Nomurabacteria / UBA5272 pair of the 2026-12-12 version (pair 5 of Table 1), drawn beside L4.
Its own id because the plot keys panels by pair id; PAIR_ROW maps it to the row id L4 of pairs.tsv / shared_blocks.fasta. The written CPR
genome holds the EMPTY site and the element-present allele is BUILT from the flanks and the Finddel insertion sequence (record
wwtp_slu1_192_C|findel_INS_2, inserted after base 251405; L4_INS, L4_INDEL_ALLELE, the built branch below). Its rows equal the old L4 rows
of 2026-12-12 apart from the pair id. The default breakpoint round (no --only) is defined for the version of 2026-12-12 only.
--base DIR: with --only, the rows of the pairs NOT named are taken unchanged from the tables (tracks, genes, pieces, unaligned) of DIR, so
a one-pair rerun gives the complete tables (the new folder then holds only those four tables and work/).
Coordinates: 1-based closed. win_* = position in the oriented gene-calling window; blk_* = position relative to the block
(1 = first block base, <= 0 left of the block, > block length right of it); contig_* = contig coordinates (blank inside the
L4 insertion, which has no contig coordinates).
--only L7 --curated bench/fig5_curated_cpr_genomes.tsv (shuai 2026-12-10: "在 H2 上重画 Figure 5c"): the CPR track of a pair of that table is cut from the
curated genome (madison_191009a_CAIXDN01_H2 for L7), reverse complemented where the table says the block is on the - strand, so that the block keeps the
orientation it has on the contig; contig_* are then positions on the curated genome. The breakpoint round is skipped with --only.
L11 since 2026-12-12 (shuai: "Weimeria 的元件画全"; later the same day "回到 2.9 k，宿主中 indel 可以画全"), table HOST_ELEMENT below: the
non-CPR track carries its whole element (the 4.8 kb interval that 87 reads of the sample lack), which is longer than the 2.9 kb block the
CPR contig holds (the contig ends inside the element): genes are element genes (column inside_block) when they lie in that interval, and
the breakpoints of the track are the two ends of the element (column blk_pos of breakpoints.csv = their place relative to the block
start), not of the block. The CPR track is the contig itself. (Commit ee930f6 drew the contig extended by the 689 bp of the ONE read that
runs past its start, block 3.6 kb; taken back: one read, and the species reference and the reads of the sample give no second one.)
L12 since 2026-12-12 (shuai: "d 图不是延长了吗？还是片段吗"), --curated bench/fig5_curated_cpr_genomes.tsv --curated-pairs L12: the CPR track is the
contig digester_2_7608_L extended by 12.1 kb with reads (digester_2_7608_L_ext, the sequence the table of the text names since 2026-12-10),
so the block no longer ends 313 bp before a contig end: its right flank is drawn and its right end is tested with reads (RUNS L12_cpr_ext;
the left end has the same position on both sequences and keeps the count of the read check of 2026-11-27). --curated-pairs limits --curated
to the pairs named (L7 of that table is the main Figure 5d and has no breakpoint round here).
indel boundaries since 2026-12-12 (shuai: "去除这个黑三角，很令人疑惑，但是用虚线标注 indel 的边界"), table INDEL below: every track on which the element is
an indel (present in some reads, absent in others: the column "indel evidence" of the table of the text) carries the interval that the
reads without the element lack (columns indel_contig, win_indel_start, win_indel_end, indel_evidence of tracks.csv); the figure marks its
two ends with dashed lines and no longer draws the triangles of breakpoints.csv (reads that cross a block end say that the junction is
assembled as the reads have it, not that the element is an indel). Where the interval is longer than the block (L11 non-CPR, L12 both
tracks) its genes are element genes (column inside_block).
usage: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/fig5_supp2_host_pair_gene_maps_data.py [--out DIR] [--only PAIR,..] [--base DIR] [--curated TSV [--curated-pairs PAIR,..]]
"""
import argparse
import csv
import os
import re
import subprocess
import sys

import edlib
import mappy
import pyrodigal

SHARE = "/groups/banfield/projects/multienv/findel/share/cpr_host_pairs_2026-11-27"
HMMSEARCH = "/shared/software/bin/hmmsearch"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
TRNASCAN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/tRNAscan-SE"
GENE_FLANK, DRAW_FLANK = 20000, 4000
MIN_PIECE = 500
# pair id -> (CPR sequence, host sequence); L4 = the Katanobacteria contig, L4N = the insertion allele of wwtp_slu1_192_C (row L4 of pairs.tsv)
CASES = [("L2", "madison_210120a_413_C", "madison_200702a_252_C"), ("L4", "wwtp_slu1_18528_L", "wwtp_slu1_427_C"),
         ("L4N", "wwtp_slu1_192_C", "wwtp_slu1_427_C"),
         ("L7", "madison_191009a_1315_L", "madison_210120a_177_C"), ("L11", "pig_1_16239_L", "pig_1_1903_L"),
         ("L12", "digester_2_7608_L", "digester_2_22717_L")]
PAIR_ROW = {"L4N": "L4"}                               # pair id drawn -> pair id of pairs.tsv / shared_blocks.fasta (the same Table 1 row family)
L4_INS = dict(sequence="wwtp_slu1_192_C", record="wwtp_slu1_192_C|findel_INS_2", after=251405, length=9577,
              block_id="L4|cpr|wwtp_slu1_192_C:251405-251405|host=wwtp_slu1_427_C")
# pair id -> the element of the non-CPR contig where it is longer than the block (the CPR contig ends inside the element). host_element =
# the interval the empty-site reads of the sample lack (ladder/reports/fig5_pairs_indel_evidence_2026-12-10.md; 1-based closed); host_run =
# the key of RUNS with the reads at its two ends
HOST_ELEMENT = {"L11": dict(host_element=(122770, 127570), host_run="L11_host_element")}
# (pair id, track) -> the indel of that track: sequence = the sequence drawn, interval = what the reads without the element lack on it
# (1-based closed; None = the block itself: the empty-site reads end within 50 bp of both block ends, or the Finddel insertion is the
# block), evidence = the counts. Source: ladder/reports/fig5_pairs_indel_evidence_2026-12-10.md (recount of 2026-12-10, rules there);
# a track that is not listed has no indel evidence (junction reads only, or one junction).
INDEL_SOURCE = "ladder/reports/fig5_pairs_indel_evidence_2026-12-10.md"
INDEL = {
    ("L2", "upper"): dict(sequence="madison_200702a_252_C", interval=None,
                          evidence="18 clean empty-site reads of Microthrix in 5 of the 13 samples of the dataset (lost interval within 50 bp of both block ends), against hundreds of reads with the element"),
    ("L4", "upper"): dict(sequence="wwtp_slu1_427_C", interval=None,
                          evidence="1 clean empty-site read (sample wwtp_slu3) against 36 / 32 reads with the element over the three samples of the dataset"),
    ("L4N", "upper"): dict(sequence="wwtp_slu1_427_C", interval=None,
                           evidence="1 clean empty-site read (sample wwtp_slu3) against 36 / 32 reads with the element over the three samples of the dataset"),
    ("L11", "upper"): dict(sequence="pig_1_1903_L", interval=(122770, 127570),
                           evidence="87 reads of the sample lack 122,770-127,570 (4,801 bp = the block and 1.9 kb beyond it) against 140 / 161 reads with the element"),
    ("L12", "upper"): dict(sequence="digester_2_22717_L", interval=(7217, 16626),
                           evidence="Finddel deletion DEL_1 of digester_2_22717_L, 7,217-16,626 (9,410 bp = the block and 2.0 kb beyond it); 77 reads lack it, 7 / 3 reads with the element"),
    ("L12", "lower"): dict(sequence="digester_2_7608_L_ext", interval=(31500, 39740),
                           evidence="7 reads of the co-occurring strain digester_2_132_C (flanks 96 to 98.6 % identical) lack 31,500-39,740 (8,241 bp = the block and 0.8 kb beyond it); "
                                    "6 / 5 reads of this strain with the element, none without"),
}
# the indel of the BUILT insertion allele (pair L4N); the Katanobacteria contig of L4 has none (the sequence is in the assembly,
# no read set lacks it on that contig)
L4_INDEL_ALLELE = dict(sequence="wwtp_slu1_192_C", interval=None,
                       evidence="Finddel insertion wwtp_slu1_192_C|findel_INS_2, 9,577 bp, 20 reads, and 7 empty-site reads (the assembled genome holds the empty site)")
assert all(HOST_ELEMENT[p_]["host_element"] == INDEL[(p_, "upper")]["interval"] for p_ in HOST_ELEMENT)
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
ARCHAEA = {"digester_2_22717_L"}                       # tRNAscan-SE -A


def rc(s):
    return s.translate(COMP)[::-1]


def read_fa(path):
    seqs, cur = {}, None
    for ln in open(path):
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(ln.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def run(cmd, **kw):
    print("+", " ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, check=True, **kw)


def write_csv(path, rows, cols=None):
    cols = cols or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, cols)
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="/groups/banfield/projects/multienv/findel/bench/figures/fig5_supp2_host_pair_gene_maps_2026-12-08")
    ap.add_argument("--cpu", type=int, default=8)
    ap.add_argument("--only", default="", help="comma-separated pair ids: only these pairs (no breakpoint round)")
    ap.add_argument("--curated", default="", help="bench/fig5_curated_cpr_genomes.tsv: pairs whose CPR track is cut from a curated genome")
    ap.add_argument("--curated-pairs", default="", help="comma-separated pair ids: only these pairs of --curated (default: all its pairs)")
    ap.add_argument("--base", default="", help="with --only: DIR whose tables (tracks, genes, pieces, unaligned) supply the rows of the pairs not named")
    ap.add_argument("--breakpoints-only", action="store_true", help="round 2: only write breakpoints.csv (reads tracks.csv and pieces.csv of --out)")
    a = ap.parse_args()
    out, work = a.out, f"{a.out}/work"
    os.makedirs(work, exist_ok=True)
    if a.breakpoints_only:
        breakpoints(out)
        return
    pairs = tsv(f"{SHARE}/pairs.tsv")
    seqt = {r["sequence_id"]: r for r in tsv(f"{SHARE}/sequences.tsv")}
    cprg, hostg, blocks = read_fa(f"{SHARE}/cpr_genomes.fasta"), read_fa(f"{SHARE}/host_genomes.fasta"), read_fa(f"{SHARE}/shared_blocks.fasta")

    only = [x for x in a.only.split(",") if x]
    assert not a.base or only, "--base needs --only"
    cases = [c for c in CASES if not only or c[0] in only]
    INDEL_USED = dict(INDEL)
    INDEL_USED[("L4N", "lower")] = L4_INDEL_ALLELE
    assert cases and len(cases) == (len(only) or len(CASES)), only
    cpairs = [x for x in a.curated_pairs.split(",") if x]
    curated = {c["pair_id"]: c for c in tsv(a.curated) if not cpairs or c["pair_id"] in cpairs} if a.curated else {}
    assert not cpairs or sorted(curated) == sorted(cpairs), (cpairs, sorted(curated))
    tracks, wins, blkseq = [], {}, {}
    for pid, cs, hs in cases:
        lower_sid, lower_type, lower_note = cs, None, ""
        row = [r for r in pairs if r["pair_id"] == PAIR_ROW.get(pid, pid) and r["cpr_sequence"] == cs and r["host_sequence"] == hs]
        assert len(row) == 1, (pid, len(row))
        r = row[0]
        strand = r["strand"]
        # ---- host (upper track) ----
        hb0, hb1, hl = int(r["host_block_start"]), int(r["host_block_end"]), int(r["host_length"])
        g = hostg[hs]
        assert len(g) == hl
        w0, w1 = max(1, hb0 - GENE_FLANK), min(hl, hb1 + GENE_FLANK)
        seg = g[w0 - 1:w1]
        if strand == "+":
            S, blk0, blk1 = seg, hb0 - w0 + 1, hb1 - w0 + 1
            cmap = lambda w, w0=w0: w0 + w - 1
        else:
            S, blk0, blk1 = rc(seg), w1 - hb1 + 1, w1 - hb0 + 1
            cmap = lambda w, w1=w1: w1 - w + 1
        hostblock = (g[hb0 - 1:hb1] if strand == "+" else rc(g[hb0 - 1:hb1]))
        ref = blocks.get(f"{PAIR_ROW.get(pid, pid)}|host|{hs}:{hb0}-{hb1}|cpr={cs}")
        if ref is not None:
            assert ref == hostblock, (pid, "host block differs from shared_blocks.fasta")
        wins[(pid, "upper")] = dict(seq=S, blk0=blk0, blk1=blk1, contig=hs, cmap=cmap, w0=w0, w1=w1, strand=strand, clen=hl, built=False)
        blkseq[(pid, "upper")] = hostblock
        # ---- CPR (lower track) ----
        cb0, cb1, cl = int(r["cpr_block_start"]), int(r["cpr_block_end"]), int(r["cpr_length"])
        g = cprg[cs]
        assert len(g) == cl
        if pid in curated:
            cur = curated[pid]
            assert cur["contig"] == cs and cur["block_strand"] in "+-", cur
            old = g[cb0 - 1:cb1]                                          # the block on the contig: the curated genome must hold the same bases
            g = read_fa(cur["fasta"])[cur["curated_sequence"]]
            cl, cb0, cb1, st_ = len(g), int(cur["block_start"]), int(cur["block_end"]), cur["block_strand"]
            assert cl == int(cur["length"]) and (g[cb0 - 1:cb1] if st_ == "+" else rc(g[cb0 - 1:cb1])) == old, (pid, "the block of the curated genome differs from the contig's")
            w0, w1 = cb0 - GENE_FLANK, cb1 + GENE_FLANK
            if cur["topology"].startswith("linear"):                      # a contig extended with reads: the window stops at its ends
                w0, w1 = max(1, w0), min(cl, w1)
            assert 1 <= w0 and w1 <= cl, "the window needs a wrap around the origin of the curated genome"
            if st_ == "+":
                S, blk0, blk1, cmap = g[w0 - 1:w1], cb0 - w0 + 1, cb1 - w0 + 1, (lambda w, w0=w0: w0 + w - 1)
            else:
                S, blk0, blk1, cmap = rc(g[w0 - 1:w1]), w1 - cb1 + 1, w1 - cb0 + 1, (lambda w, w1=w1: w1 - w + 1)
            lower_sid, lower_type = cur["curated_sequence"], cur["topology"].replace(" ", "_")
            lower_note = ((f"curated genome ({cur['topology']}, from {cur['curated_from']}) in place of the contig {cs}" if cur["topology"].startswith("circular") else
                           f"{cur['type_text']} ({cur['curated_sequence']}, {cl} bp), in place of the contig {cs}")
                          + ("; reverse complemented, so that the block has the orientation it has on the contig" if st_ == "-" else ""))
            wins[(pid, "lower")] = dict(seq=S, blk0=blk0, blk1=blk1, contig=lower_sid, cmap=cmap, w0=w0, w1=w1, strand=st_, clen=cl, built=False)
            blkseq[(pid, "lower")] = old
        elif cs == L4_INS["sequence"]:                                    # the built insertion allele (pair L4N)
            assert pid == "L4N"
            ins = blocks[L4_INS["block_id"]]
            assert len(ins) == L4_INS["length"] and cb0 == cb1 == L4_INS["after"]
            P = L4_INS["after"]
            left, right = g[P - GENE_FLANK:P], g[P:P + GENE_FLANK]
            S = left + ins + right
            blk0, blk1 = GENE_FLANK + 1, GENE_FLANK + len(ins)
            n = len(ins)
            def cmap(w, P=P, n=n):
                if w <= GENE_FLANK:
                    return P - GENE_FLANK + w
                if w > GENE_FLANK + n:
                    return P + (w - GENE_FLANK - n)
                return None
            wins[(pid, "lower")] = dict(seq=S, blk0=blk0, blk1=blk1, contig=cs, cmap=cmap, w0=P - GENE_FLANK + 1, w1=P + GENE_FLANK, strand="+", clen=cl, built=True)
            blkseq[(pid, "lower")] = ins
        else:
            w0, w1 = max(1, cb0 - GENE_FLANK), min(cl, cb1 + GENE_FLANK)
            S = g[w0 - 1:w1]
            ref = blocks.get(r["cpr_block_id"])
            assert ref is None or ref == g[cb0 - 1:cb1], (pid, "CPR block differs from shared_blocks.fasta")
            wins[(pid, "lower")] = dict(seq=S, blk0=cb0 - w0 + 1, blk1=cb1 - w0 + 1, contig=cs, cmap=lambda w, w0=w0: w0 + w - 1, w0=w0, w1=w1, strand="+", clen=cl, built=False)
            blkseq[(pid, "lower")] = g[cb0 - 1:cb1]
        for side, sid, tax, ty in (("upper", hs, r["host_taxonomy"], r["host_type"]), ("lower", lower_sid, r["cpr_taxonomy"], lower_type or r["cpr_type"])):
            W = wins[(pid, side)]
            lo, hi = max(1, W["blk0"] - DRAW_FLANK), min(len(W["seq"]), W["blk1"] + DRAW_FLANK)
            lin = dict(x.split("__", 1) for x in tax.split(";"))
            circ = ty.startswith("circular")
            # contig-end flags: only meaningful for linear contigs (a circular sequence continues around), and only where the 4 kb flank is cut
            left_end = (W["blk0"] - lo) < DRAW_FLANK and not circ
            right_end = (W["blk1"] + DRAW_FLANK > len(W["seq"])) and not circ
            W.update(draw_lo=lo, draw_hi=hi, lin=lin, tax=tax, type=ty, sid=sid, sample=seqt[cs if side == "lower" else sid]["sample"], left_end=left_end, right_end=right_end,
                     flank_left=W["blk0"] - lo, flank_right=hi - W["blk1"], side=side)
            assert not (circ and (lo != W["blk0"] - DRAW_FLANK or hi != W["blk1"] + DRAW_FLANK)), ("circular window needs a wrap", pid, side)
            ind = INDEL_USED.get((pid, side))
            if ind:                                               # the indel of this track, in window coordinates
                assert ind["sequence"] == sid, (pid, side, sid, "the indel is given on another sequence than the one drawn")
                if ind["interval"] is None:
                    W.update(indel0=W["blk0"], indel1=W["blk1"], indel_contig=(f"{sid}: the {L4_INS['length']} bp inserted after base {L4_INS['after']}" if W["built"] else
                                                                               f"{sid}:{cb0}-{cb1}" if side == "lower" else f"{sid}:{hb0}-{hb1}"))
                else:
                    i0, i1 = ind["interval"]
                    assert not W["built"] and W["w0"] <= i0 <= i1 <= W["w1"], (pid, side, i0, i1)
                    a0, a1 = (i0 - W["w0"] + 1, i1 - W["w0"] + 1) if W["strand"] == "+" else (W["w1"] - i1 + 1, W["w1"] - i0 + 1)
                    assert a0 <= W["blk1"] and a1 >= W["blk0"] and lo <= a0 and a1 <= hi, (pid, side, "the indel does not hold the block or leaves the window drawn")
                    # longer than the block: its genes are element genes
                    W.update(indel0=a0, indel1=a1, indel_contig=f"{sid}:{i0}-{i1}", elem0=min(a0, W["blk0"]), elem1=max(a1, W["blk1"]), element_contig=f"{sid}:{i0}-{i1}")
                W["indel_evidence"] = ind["evidence"]
            tracks.append(dict(pair=pid, track=side, side="non-CPR" if side == "upper" else "CPR", sequence=sid, sample=W["sample"], type=ty, taxonomy=tax,
                               phylum=lin["p"], cls=lin["c"], genus=lin["g"], species=lin.get("s", ""),
                               window_contig=f"{sid}:{W['w0']}-{W['w1']}", strand_vs_CPR_block=W["strand"], contig_length=W["clen"],
                               block_contig=(f"{sid}:{cb0}-{cb1}" if side == "lower" else f"{sid}:{hb0}-{hb1}"), block_length=W["blk1"] - W["blk0"] + 1,
                               draw_left_bp=W["blk0"] - lo, draw_right_bp=hi - W["blk1"], contig_end_left=int(left_end), contig_end_right=int(right_end),
                               note=("insertion allele built from the flanks and the Finddel insertion sequence; the assembled genome holds the empty site "
                                     f"(record {L4_INS['record']}, inserted after base {L4_INS['after']}; flanks {GENE_FLANK} bp each side)") if W["built"] else
                               (lower_note if side == "lower" and lower_note else
                                "reverse complemented to the orientation of the CPR block" if W["strand"] == "-" else ""),
                               element_contig=W.get("element_contig", ""), indel_contig=W.get("indel_contig", ""), indel_evidence=W.get("indel_evidence", ""),
                               indel_source=INDEL_SOURCE if ind else ""))
    # L4 orientation check: the CPR block (or the built insert) vs the host block in CPR orientation
    for pid_ in ("L4", "L4N"):
        if (pid_, "upper") in blkseq:
            ai = mappy.Aligner(seq=blkseq[(pid_, "upper")], preset="asm20")
            hits = sorted(ai.map(blkseq[(pid_, "lower")]), key=lambda h: -h.mlen)
            assert hits and hits[0].strand == 1, f"{pid_} CPR block / insert does not align on the + strand to the host block"
            print(pid_, "CPR block / insert vs host block: strand +, top hit mlen", hits[0].mlen, file=sys.stderr)

    # ---- genes: pyrodigal meta per window ----
    allg = []
    for (pid, side), W in wins.items():
        gf = pyrodigal.GeneFinder(meta=True)
        for x in gf.find_genes(W["seq"].encode()):
            prot = x.translate().rstrip("*")
            allg.append(dict(pair=pid, track=side, ws=x.begin, we=x.end, strand="+" if x.strand == 1 else "-", prot=prot, partial=int(bool(x.partial_begin or x.partial_end))))
    with open(f"{work}/proteins.faa", "w") as f:
        for i, g in enumerate(allg):
            f.write(f">g{i}\n{g['prot'] or 'M'}\n")
    dom = f"{work}/pfam.domtbl"
    run([HMMSEARCH, "--cut_ga", "--cpu", str(a.cpu), "--noali", "--domtblout", dom, PFAM, f"{work}/proteins.faa"], stdout=subprocess.DEVNULL)
    pf = {}
    for ln in open(dom):
        if ln.startswith("#"):
            continue
        f = ln.split()
        pf.setdefault(f[0], []).append((int(f[17]), f[3]))
    pfam = {k: [n for _, n in sorted(v)] for k, v in pf.items()}

    # ---- tRNAs ----
    trn = []
    for (pid, side), W in wins.items():
        fa, o = f"{work}/{pid}_{side}_win.fa", f"{work}/{pid}_{side}_trnascan.txt"
        write_csv_fa = open(fa, "w")
        write_csv_fa.write(f">w\n{W['seq']}\n")
        write_csv_fa.close()
        if os.path.exists(o):
            os.remove(o)                                     # tRNAscan-SE hangs on an existing -o file
        run([TRNASCAN, "-A" if W["contig"] in ARCHAEA else "-B", "-q", "-o", o, fa], stderr=subprocess.DEVNULL)
        for ln in open(o):
            f = ln.split("\t")
            if len(f) > 8 and f[1].strip().isdigit():
                b, e = int(f[2]), int(f[3])
                trn.append(dict(pair=pid, track=side, ws=min(b, e), we=max(b, e), strand="+" if b < e else "-", aa=f[4].strip(), ac=f[5].strip(), score=float(f[8])))

    # ---- rows ----
    rows = []
    for i, g in enumerate(allg):
        W = wins[(g["pair"], g["track"])]
        doms = pfam.get(f"g{i}", [])
        pdoms = ",".join(doms)
        b0, b1 = W["blk0"], W["blk1"]
        e0, e1 = W.get("elem0", b0), W.get("elem1", b1)          # the element where it is longer than the block (HOST_ELEMENT), else the block
        ov = max(0, min(g["we"], max(b1, e1)) - max(g["ws"], min(b0, e0)) + 1)
        is_lsr = bool(re.search(r"\bResolvase\b", pdoms) and re.search(r"\bRecombinase\b|Zn_ribbon_recom", pdoms))
        inside = ov >= 0.5 * (g["we"] - g["ws"] + 1) or (is_lsr and ov > 0)
        cls, lab, basis = "flanking gene", "", "outside the block" + (" and the element" if "elem0" in W else "")
        if inside:
            basis = "Pfam 36 --cut_ga" if doms else "no Pfam hit"
            if is_lsr:
                cls, lab = "large serine recombinase (LSR)", "LSR"
            else:
                cls = "unknown" if not doms else "other annotated"
                for n, rx in FALLBACK:
                    if re.search(rx, pdoms.lower()):
                        cls = n
                        break
                lab = doms[0] if doms else ""
        rows.append(dict(pair=g["pair"], track=g["track"], feature="CDS", win_start=g["ws"], win_end=g["we"], blk_start=g["ws"] - b0 + 1, blk_end=g["we"] - b0 + 1,
                         strand=g["strand"], **{"class": cls}, label=lab, pfam=pdoms, aa=len(g["prot"]), partial_at_window_edge=g["partial"],
                         inside_block="yes" if inside else "no", basis=basis))
    for t in trn:
        W = wins[(t["pair"], t["track"])]
        rows.append(dict(pair=t["pair"], track=t["track"], feature="tRNA", win_start=t["ws"], win_end=t["we"], blk_start=t["ws"] - W["blk0"] + 1, blk_end=t["we"] - W["blk0"] + 1,
                         strand=t["strand"], **{"class": "tRNA"}, label=f"tRNA-{t['aa']}({t['ac']})", pfam="", aa="", partial_at_window_edge=0,
                         inside_block="yes" if t["ws"] >= min(W["blk0"], W.get("elem0", W["blk0"])) and t["we"] <= max(W["blk1"], W.get("elem1", W["blk1"])) else "no", basis=f"tRNAscan-SE {'-A' if W['contig'] in ARCHAEA else '-B'} score {t['score']}"))
    # drop a CDS only when a tRNA covers > 50 % of it. (The rule of the R21093 map, any overlap > 20 bp, dropped the L4 non-CPR LSR: its ORF is
    # called 168 aa longer than the CPR copy, through the stop position of the CPR copy and into tRNA-Pro; such a gene stays, the tRNA is drawn over it.)
    tr_by = {}
    for r in rows:
        if r["feature"] == "tRNA":
            tr_by.setdefault((r["pair"], r["track"]), []).append(r)
    rows = [r for r in rows if not (r["feature"] == "CDS" and any(min(t["win_end"], r["win_end"]) - max(t["win_start"], r["win_start"]) + 1 > 0.5 * (r["win_end"] - r["win_start"] + 1) for t in tr_by.get((r["pair"], r["track"]), [])))]
    for r in rows:
        W = wins[(r["pair"], r["track"])]
        c1, c2 = W["cmap"](r["win_start"]), W["cmap"](r["win_end"])
        r["contig"] = W["contig"] if c1 is not None and c2 is not None else ""
        r["contig_start"], r["contig_end"] = ("", "") if c1 is None or c2 is None else (min(c1, c2), max(c1, c2))
        r["drawn"] = int(W["draw_lo"] <= (r["win_start"] + r["win_end"]) / 2 <= W["draw_hi"])
        r["win_lo_drawn"], r["win_hi_drawn"] = W["draw_lo"], W["draw_hi"]
    order = {"upper": 0, "lower": 1}
    rows.sort(key=lambda r: ([p for p, _, _ in cases].index(r["pair"]), order[r["track"]], r["win_start"]))
    cols = ["pair", "track", "feature", "contig", "contig_start", "contig_end", "win_start", "win_end", "blk_start", "blk_end", "strand", "class", "label", "pfam", "aa",
            "inside_block", "basis", "partial_at_window_edge", "drawn", "win_lo_drawn", "win_hi_drawn"]
    write_csv(f"{out}/genes.csv", rows, cols)
    for t in tracks:
        W = wins[(t["pair"], t["track"])]
        t.update(win_block_start=W["blk0"], win_block_end=W["blk1"], win_draw_lo=W["draw_lo"], win_draw_hi=W["draw_hi"], win_len=len(W["seq"]),
                 win_element_start=W.get("elem0", ""), win_element_end=W.get("elem1", ""), win_indel_start=W.get("indel0", ""), win_indel_end=W.get("indel1", ""))
    write_csv(f"{out}/tracks.csv", tracks)

    # ---- alignment pieces and unaligned stretches ----
    pieces, gaps = [], []
    for pid, _, _ in cases:
        cprb, hostb = blkseq[(pid, "lower")], blkseq[(pid, "upper")]
        al = mappy.Aligner(seq=cprb, preset="asm20")
        hs = sorted(al.map(hostb), key=lambda h: -h.blen)
        kept = []
        for h in hs:
            if h.blen < MIN_PIECE:
                continue
            def ovl(a0, a1, b0, b1):
                return max(0, min(a1, b1) - max(a0, b0))
            if any(ovl(h.r_st, h.r_en, k.r_st, k.r_en) > 0.1 * min(h.r_en - h.r_st, k.r_en - k.r_st) or ovl(h.q_st, h.q_en, k.q_st, k.q_en) > 0.1 * min(h.q_en - h.q_st, k.q_en - k.q_st) for k in kept):
                continue
            kept.append(h)
        kept.sort(key=lambda h: h.r_st)
        Wl, Wu = wins[(pid, "lower")], wins[(pid, "upper")]
        for i, h in enumerate(kept):
            pieces.append(dict(pair=pid, piece=chr(65 + i), cpr_blk_start=h.r_st + 1, cpr_blk_end=h.r_en, host_blk_start=h.q_st + 1, host_blk_end=h.q_en,
                               cpr_win_start=h.r_st + 1 + Wl["blk0"] - 1, cpr_win_end=h.r_en + Wl["blk0"] - 1, host_win_start=h.q_st + 1 + Wu["blk0"] - 1,
                               host_win_end=h.q_en + Wu["blk0"] - 1, strand="+" if h.strand == 1 else "-", mlen=h.mlen, blen=h.blen, identity=round(h.mlen / h.blen, 5),
                               cpr_len=h.r_en - h.r_st, host_len=h.q_en - h.q_st))
        pp = [p for p in pieces if p["pair"] == pid]
        covc, covh = sum(p["cpr_len"] for p in pp), sum(p["host_len"] for p in pp)
        collinear = all(pp[i]["host_blk_start"] > pp[i - 1]["host_blk_end"] for i in range(1, len(pp)))
        gaps.append(dict(pair=pid, kind="summary", cpr_block_len=len(cprb), host_block_len=len(hostb), n_pieces=len(pp), cpr_aligned_bp=covc, host_aligned_bp=covh,
                         collinear=int(collinear), note="pieces sorted by CPR start; collinear = host order equals CPR order"))
        # stretches at the ends of the block and between consecutive pieces (CPR order)
        cpos, hpos = 1, 1
        for i, p in enumerate(pp + [None]):
            c_end = (p["cpr_blk_start"] - 1) if p else len(cprb)
            h_end = (p["host_blk_start"] - 1) if (p and collinear) else (len(hostb) if p is None else None)
            kind = "block start" if i == 0 else ("block end" if p is None else "between pieces")
            if h_end is None:
                gaps.append(dict(pair=pid, kind=kind, after_piece=pp[i - 1]["piece"] if i else "", before_piece=p["piece"] if p else "", cpr_start=cpos, cpr_end=c_end,
                                 cpr_len=max(0, c_end - cpos + 1), host_start="", host_end="", host_len="", edlib_identity="",
                                 note="pieces are not collinear (swapped order): no unaligned stretch on the host side"))
            else:
                hs_, he_ = hpos, h_end
                cl_, hl_ = max(0, c_end - cpos + 1), max(0, he_ - hs_ + 1)
                eid = ""
                if kind == "between pieces" and cl_ > 0 and hl_ > 0:
                    r = edlib.align(cprb[cpos - 1:c_end], hostb[hs_ - 1:he_], mode="NW", task="distance")
                    eid = round(1 - r["editDistance"] / max(cl_, hl_), 4)
                gaps.append(dict(pair=pid, kind=kind, after_piece=pp[i - 1]["piece"] if i else "", before_piece=p["piece"] if p else "", cpr_start=cpos, cpr_end=c_end, cpr_len=cl_,
                                 host_start=hs_, host_end=he_, host_len=hl_, edlib_identity=eid,
                                 note="edlib global identity = 1 - edit distance / longer sequence" if eid != "" else ""))
            if p:
                cpos = p["cpr_blk_end"] + 1
                hpos = p["host_blk_end"] + 1
    write_csv(f"{out}/pieces.csv", pieces)
    write_csv(f"{out}/unaligned.csv", gaps)
    for pid in [c[0] for c in cases]:
        for t in ("upper", "lower"):
            W = wins[(pid, t)]
            with open(f"{work}/{pid}_{t}_window.fa", "w") as f:
                f.write(f">{pid}_{t} {W['contig']}\n{W['seq']}\n")
    if a.base:
        merge_base(a.base, out, [c[0] for c in CASES], [c[0] for c in cases])
    # summary to the screen
    for pid, _, _ in cases:
        print(pid, [(p["piece"], p["cpr_blk_start"], p["cpr_blk_end"], p["host_blk_start"], p["host_blk_end"], p["strand"], p["blen"], p["identity"]) for p in pieces if p["pair"] == pid])
    print("done", out, len(rows), "features", file=sys.stderr)
    if only:
        print("--only: the breakpoint round is skipped", file=sys.stderr)
        return
    breakpoints(out)


def merge_base(base, out, order, new):
    """rewrite the four tables of out: pairs in `order`; the rows of the pairs in `new` are those of this run, the others are taken unchanged from base"""
    for name in ("tracks", "genes", "pieces", "unaligned"):
        old = list(csv.DictReader(open(f"{base}/{name}.csv")))
        cur = list(csv.DictReader(open(f"{out}/{name}.csv")))
        cols = list(old[0])
        assert set(cur[0]) <= set(cols) and set(cols) <= set(cur[0]) | {"win_indel_start", "win_indel_end"}, (name, list(cur[0]), cols)
        rows = [r for pid in order for r in (cur if pid in new else old) if r["pair"] == pid]
        write_csv(f"{out}/{name}.csv", rows, cols)
        print("merged", name, len(rows), "rows;", len([r for r in rows if r["pair"] in new]), "new", file=sys.stderr)


FALLBACK = []                                          # set from bench/cpr_gene_map_common.py in __main__


# ------------------------------------------------------------------------------------------------ round 2: read-supported breakpoints
DATA_ROOT = "/groups/banfield/projects/multienv/findel"
RC_DIR = f"{DATA_ROOT}/cpr_host_screen/2026-11-27_read_check"
P2 = f"{RC_DIR}/tab/p2_summary.tsv"
RELEASE_TSV = f"{DATA_ROOT}/release/complete_indels_2026-11-24/complete_indels_ge500bp.tsv"
CHECK = "/home/shuaiw/Findel/bench/shared_block_read_check.py"
B = f"{DATA_ROOT}/batch"
# BAMs = one-genome non-competitive mappings of all reads of the sequence's own sample (rule spanning_995 of bench/shared_block_read_check.py:
# primary alignments, >= 1,500 bp aligned on each side of the position, identity >= 0.995, supported = >= 2 such reads)
RUNS = {  # key -> (bam, contig, start, end, source note)
    "L2_cpr": (f"{B}/sludge_madison/genomes/madison_210120a_413_C/madison_210120a_413_C.nc.bam", "madison_210120a_413_C", 440132, 467230, "batch nc.bam (<= 300x subsample of the sample)"),
    "L2_host": (f"{B}/sludge_madison/genomes/madison_200702a_252_C/madison_200702a_252_C.nc.bam", "madison_200702a_252_C", 4103077, 4130216, "batch nc.bam (<= 300x subsample of the sample)"),
    "L4_host": (f"{B}/sludge_wwtp/genomes/wwtp_slu1_427_C/wwtp_slu1_427_C.nc.bam", "wwtp_slu1_427_C", 3078415, 3088008, "batch nc.bam (<= 300x subsample of the sample)"),
    "L7_cpr_junction": (f"{RC_DIR}/bam/madison_191009a__on__madison_191009a_1315_L.bam", "madison_191009a_1315_L", 185688, 185688, "read-check bam, 1 bp boundary"),
    "L11_host_element": (f"{RC_DIR}/bam/pig_1__on__pig_1_1903_L.bam", "pig_1_1903_L", 122770, 127570, "read-check bam, the two ends of the element (the interval the empty-site reads lack)"),
    "L12_cpr_ext": (f"{RC_DIR}/recheck_2026-12-12/ext_7608_L_bam/digester_2__on__digester_2_7608_L_ext.bam", "digester_2_7608_L_ext", 31500, 38932,
                    "all reads of the sample on the contig extended with reads (minimap2 -ax map-hifi -Y --MD --secondary=no, as the read-check bams)"),
    "L7_host_junction": (f"{RC_DIR}/bam/madison_210120a__on__madison_210120a_177_C.bam", "madison_210120a_177_C", 4555997, 4555997, "read-check bam, 1 bp boundary"),
}


def read_summary(path):
    d = {}
    for ln in open(path):
        f = ln.rstrip("\n").split("\t")
        if len(f) == 4 and f[0] != "label":
            d[(f[1], f[2])] = f[3]
    return d


def breakpoints(out):
    """breakpoints.csv: one row per breakpoint (left / right end of the block of every track, and in L7 the junction between the two
    alignment pieces on each sequence). Counts come from bench/shared_block_read_check.py (this run, or the table p2_summary.tsv of the
    read check of 2026-11-27, which used the same tool on the same rule); the L4 CPR track (insertion allele, not in the assembly) uses the
    support of its Finddel record in the release table. left / right = in the orientation of the CPR block (the non-CPR windows of strand -
    are reverse complemented, so their contig-left end is the right end here)."""
    rd = f"{out}/breakpoint_reads"
    os.makedirs(rd, exist_ok=True)
    tracks = {(t["pair"], t["track"]): t for t in list(csv.DictReader(open(f"{out}/tracks.csv")))}
    pieces = list(csv.DictReader(open(f"{out}/pieces.csv")))
    p2 = {(r["sample"], r["ref"], r["block_kind"]): r for r in tsv(P2)}
    rows = []
    sums = {}
    for k, (bam, ctg, st, en, note) in RUNS.items():
        pre = f"{rd}/{k}"
        if not os.path.exists(pre + ".summary.tsv"):
            run([sys.executable, CHECK, "--bam", bam, "--contig", ctg, "--start", str(st), "--end", str(en), "--label", k, "--out-prefix", pre], stdout=subprocess.DEVNULL)
        sums[k] = read_summary(pre + ".summary.tsv")

    def row(pair, panel, side, bp, pos, s995, s99, supported, bam, source, note, total="", blk_pos=""):
        t = tracks[(pair, side)]
        rows.append(dict(pair=pair, panel=panel, track=side, sequence=t["sequence"], sample=t["sample"], breakpoint=bp, position=pos, spanning_995=s995, spanning_99=s99,
                         n_reads_total_at_site=total, supported=supported, bam=bam, source=source, note=note, blk_pos=blk_pos))
    panel = {"L2": "a", "L4N": "b", "L7": "c", "L11": "d", "L12": "e"}      # the letters of the version of 2026-12-12 (breakpoints.csv is no longer read by the plot)
    for pair in panel:
        for side in ("upper", "lower"):
            t = tracks[(pair, side)]
            seq = t["sequence"]
            ctg_blk = t["block_contig"].split(":")[1]
            b0, b1 = (int(x) for x in ctg_blk.split("-"))
            strand = t["strand_vs_CPR_block"]
            # counts per contig end: (left_995, left_99, right_995, right_99), source, bam
            src = None
            if (pair, side) == ("L4N", "lower"):
                rec = [r for r in tsv(RELEASE_TSV) if r[list(r)[0]] == L4_INS["record"]][0]
                for bp, pos, n in (("left end", f"{L4_INS['after']}|inserted base 1", rec["support_left"]), ("right end", f"inserted base {L4_INS['length']}|{L4_INS['after'] + 1}", rec["support_right"])):
                    row(pair, panel[pair], side, bp, pos, "", "", "yes" if int(n) >= 2 else "no", "", RELEASE_TSV,
                        f"Finddel record {L4_INS['record']} (insertion allele, {rec['inserted_bp']} bp, AF {rec['af']}): support {rec['support']} reads, {n} at this end; the assembled genome holds the empty site, so the spanning_995 rule is not applicable", rec["support"])
                continue
            if pair in HOST_ELEMENT and side == "upper":         # the two ends of the ELEMENT of the non-CPR contig (longer than the block)
                ext = HOST_ELEMENT[pair]
                m, (e0, e1) = sums[ext["host_run"]], ext["host_element"]
                assert RUNS[ext["host_run"]][2:4] == (e0, e1)
                for cside, pa, n95, n99 in (("contig-left", e0 - 1, int(m[("left", "span_995")]), int(m[("left", "span_99")])), ("contig-right", e1, int(m[("right", "span_995")]), int(m[("right", "span_99")]))):
                    bp = ("left end" if cside == "contig-left" else "right end") if strand == "+" else ("left end" if cside == "contig-right" else "right end")
                    row(pair, panel[pair], side, bp, f"{pa}|{pa + 1}", n95, n99, "yes" if n95 >= 2 else "no", RUNS[ext["host_run"]][0], "this run (bench/shared_block_read_check.py)",
                        f"end of the element {seq}:{e0}-{e1} (the block is {seq}:{b0}-{b1}); {cside} of the element" + ("; non-CPR window reverse complemented in the figure" if strand == "-" else ""),
                        blk_pos=(pa - b0 + 1) if strand == "+" else (b1 - pa))
                continue
            if pair in ("L2", "L4N") and side == "upper" or (pair, side) == ("L2", "lower") or (side == "lower" and f"{pair}_cpr_ext" in RUNS and seq == RUNS[f"{pair}_cpr_ext"][1]):
                key = {("L2", "upper"): "L2_host", ("L2", "lower"): "L2_cpr", ("L4N", "upper"): "L4_host"}.get((pair, side), f"{pair}_cpr_ext")
                assert RUNS[key][1] == seq and RUNS[key][2:4] == (b0, b1), (key, seq, b0, b1)
                m = sums[key]
                src = (int(m[("left", "span_995")]), int(m[("left", "span_99")]), int(m[("right", "span_995")]), int(m[("right", "span_99")]), "this run (bench/shared_block_read_check.py)", RUNS[key][0], RUNS[key][4])
            else:
                kind = "cpr_union" if side == "lower" else "host"
                r = p2[(t["sample"], seq, kind)]
                assert int(r["start"]) == b0 and int(r["end"]) == b1, (pair, side, r["start"], r["end"], b0, b1)
                src = (int(r["left_span995"]), int(r["left_span99"]), int(r["right_span995"]), int(r["right_span99"]), P2, f"{RC_DIR}/bam/{t['sample']}__on__{seq}.bam", "read check of 2026-11-27 (same tool)")
            l95, l99, r95, r99, source, bam, note0 = src
            # contig-left end = block start b0, contig-right end = b1
            ends = {"contig-left": (b0 - 1, b0, l95, l99), "contig-right": (b1, b1 + 1, r95, r99)}
            # a contig end with a flank shorter than 1,500 bp cannot be tested
            clen = int(t["contig_length"])
            testable = {"contig-left": b0 - 1 >= 1500, "contig-right": clen - b1 >= 1500}
            if t["type"].startswith("circular"):
                testable = {"contig-left": True, "contig-right": True}
            for cside, (pa, pb, n95, n99) in ends.items():
                if strand == "-":
                    bp = "left end" if cside == "contig-right" else "right end"
                else:
                    bp = "left end" if cside == "contig-left" else "right end"
                flank = (b0 - 1) if cside == "contig-left" else (clen - b1)
                if not testable[cside]:
                    sup, nt = "not testable", f"contig end: the flank is {flank} bp, shorter than the 1,500 bp the rule needs (counts of the table at this boundary: {n95} at 1,500 bp, not usable)"
                else:
                    sup, nt = ("yes" if n95 >= 2 else "no"), note0
                row(pair, panel[pair], side, bp, f"{pa}|{pb}", n95 if testable[cside] else "", n99 if testable[cside] else "", sup, bam, source, f"{nt}; {cside} of {seq}" + ("; non-CPR window reverse complemented in the figure" if strand == "-" else ""))
    # internal junction of L7 (the two alignment pieces on each sequence)
    pp = [x for x in pieces if x["pair"] == "L7"]
    A, Bp = pp[0], pp[1]
    for side, key, off in (("lower", "L7_cpr_junction", int(tracks[("L7", "lower")]["block_contig"].split(":")[1].split("-")[0]) - 1),
                           ("upper", "L7_host_junction", int(tracks[("L7", "upper")]["block_contig"].split(":")[1].split("-")[0]) - 1)):
        if side == "lower":
            a_end, b_st = int(A["cpr_blk_end"]) + off, int(Bp["cpr_blk_start"]) + off
            ov = f"CPR piece A ends {a_end}, piece B starts {b_st} (overlap {a_end - b_st + 1} bp)"
        else:
            b_end, a_st = int(Bp["host_blk_end"]) + off, int(A["host_blk_start"]) + off
            ov = f"non-CPR piece B ends {b_end}, piece A starts {a_st} (overlap {b_end - a_st + 1} bp)"
        m = sums[key]
        n = int(m[("left", "span_995")])
        row("L7", "c", side, "piece junction", f"{(a_end if side == 'lower' else b_end)}|{(b_st if side == 'lower' else a_st)}", n, int(m[("left", "span_99")]),
            "yes" if n >= 2 else "no", RUNS[key][0], "this run (bench/shared_block_read_check.py with --start = --end = a position in the overlap, 1 bp boundary)",
            f"{ov}; reads aligned >= 1,500 bp on each side of {RUNS[key][2]} at identity >= 0.995 in the own sample, i.e. reads that carry the two pieces in the order of this sequence")
    cols = ["pair", "panel", "track", "sequence", "sample", "breakpoint", "position", "spanning_995", "spanning_99", "n_reads_total_at_site", "supported", "bam", "source", "note", "blk_pos"]
    write_csv(f"{out}/breakpoints.csv", rows, cols)
    for r in rows:
        print("BP", r["pair"], r["track"], r["breakpoint"], r["position"], r["spanning_995"], r["supported"])

if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import cpr_gene_map_common as GMC
    FALLBACK = GMC.FALLBACK                               # the shared rule of the CPR element gene maps, applied to the lower-cased Pfam names as in plot_fig5_lsr_host.py
    main()
