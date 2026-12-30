#!/usr/bin/env python
"""Supplementary Figure (Fig5 supp2): gene maps of four CPR / non-CPR pairs that share a mobile element block (pairs L2, L4, L11, L12 of
the hand-over folder; the other three pairs of Figure 5, L3, L1 and L7, are its panels b, c and d).
STYLE since 2026-12-09 (shuai's standing rule): every text 7 pt, panel letters 9 pt bold, Arial (bench/paper_fonts.py; asserted before saving).
The page was re-laid out for it (spacing, row heights, header, key, page height); content, panels and the one scale are unchanged: the scale
is the constant SC_MM_PER_KB (1.5826 mm per kb, what the 90.6 kb panel took in the DejaVu 5 to 6 pt version; with 7 pt track names it would
no longer be computable from the page width).
NO SCALE BAR since 2026-12-09 (shuai: "图里都去掉这些scale bar，不必要"); the panels still share one scale, written to the source data.
FOUR PANELS since 2026-12-09 (shuai: the 90.6 kb element of pair L7 goes to the main figure as Figure 5d, "从补充图里删掉"): panels a (L2),
b (L4), c (L11), d (L12) in two rows (a, b) and (c, d); nothing else is laid out anew, and the scale is still the one the 90.6 kb panel
fixed (SCALE_REF: that panel took the page width). Every line below that speaks of five panels, of "panel c" as the 90.6 kb element, of
its bow ties or of --flip-c describes the version of git 5c7d825; the code paths for a pair with two crossing pieces stay.
PANEL c SINCE 2026-12-12 (shuai: "Weimeria 的元件画全"; later the same day "回到 2.9 k，宿主中 indel 可以画全"; table HOST_ELEMENT of the data
step): the Weimeria track carries its whole 4.8 kb element, of which the CPR contig holds 2.9 kb (it ends inside the element): the genes of
the element left of the band are element genes (class colours, names), and the two triangles are the ends of the element (column blk_pos
of breakpoints.csv), 1.9 kb left of the band and 5 bp inside its right end. The CPR track, the band and the header are those of the contig
and of the Figure 5 table (2.9 kb, 99.97 %), as before that day; the other panels are not touched. (Commit ee930f6 drew the CPR contig
extended by the 0.7 kb of one read, band 3.6 kb; taken back.)
PANEL d SINCE 2026-12-12 (shuai: "d 图不是延长了吗？还是片段吗"): the CPR track is the contig extended by 12.1 kb with reads (digester_2_7608_L_ext,
row L12 of bench/fig5_curated_cpr_genomes.tsv, the sequence the table of the text names since 2026-12-10), so the track no longer stops at a
contig end 0.3 kb right of the block: its right flank is drawn and the right block end carries its triangle when reads support it.
DASHED LINES AT THE indel BOUNDARIES, NO TRIANGLES, SINCE 2026-12-12 (shuai: "去除这个黑三角，很令人疑惑，但是用虚线标注 indel 的边界"). The triangles said
"at least two reads cross this block end", which reads as "indel" but is not (the junction is as assembled; whether reads WITHOUT the
element exist is another matter). Now: a track on which the element is an indel (table INDEL of the data step = the column "indel
evidence" of the table of the text) carries a dashed vertical line at each end of the interval that the reads without the element lack
(columns win_indel_start / win_indel_end of tracks.csv); a track without indel evidence carries none. In panel d the indel is longer than
the shared block on both tracks (9.4 and 8.2 kb against 7.4 kb), as in panel c on the Weimeria track; the genes of those parts are element
genes. breakpoints.csv is no longer read. Every line below that speaks of triangles describes the versions before this one; the space the
triangles took over the upper track is kept, so that no name moves.
Reads ONLY the CSVs of bench/fig5_supp2_host_pair_gene_maps_data.py (tracks.csv, genes.csv, pieces.csv, unaligned.csv) and
the table of Figure 5 panel a (header lines).
Round 2 (shuai 2026-12-08: "use the same scale, mark the breakpoint positions (if there is read support). Can c be turned the other way,
to avoid the overlap. The figure needs to be more compact."):
  * ONE scale for all panels (mm per kb fixed by the 90.6 kb panel c, which takes the page width) and ONE scale bar;
  * three rows: (a, b), (c), (d, e); panel letters a-e keep the order of the pairs (L2, L4, L7, L11, L12); 4 kb flank each side;
  * panel c since 2026-12-09 (shuai: "改回同向的画法"): BOTH tracks on the same strand (the two pieces are + / + in a swapped order), the two
    bands cross. The item below is the drawing of 2026-12-08, now only with --flip-c:
  * panel c: the UPPER (non-CPR) track is drawn reverse complemented (mirrored about the block centre, gene strands flipped), so the two alignment
    pieces come in the same order on both tracks; each piece is then a twisted band (bow tie). Column orientation_drawn of the source data;
  * breakpoints with read support (breakpoints.csv: reads spanning the position >= 1,500 bp on each side at identity >= 0.995 in the own sample,
    >= 2 reads) get a small black triangle on the side of the track facing away from the band: the two ends of every block and, in panel c, the
    junction of the two alignment pieces on each sequence. Not tested / not testable / unsupported breakpoints get no mark;
  * a header line per panel repeats its row of the Figure 5 table (names italic as there, shared block kb, identity %).
Drawing conventions as in bench/plot_fig5_lsr_host.py (panels b, c): page 183 mm, DejaVu Sans, gene arrows of half height 1.3 mm, upper track =
the non-CPR organism, lower track = the CPR sequence (always in the orientation of the CPR block), slanted names over the upper track (LSR orange
bold), tRNA = green tick with its name, colours of bench/cpr_gene_map_common.py. Alignment pieces (mappy asm20, >= 500 bp) are grey bands; a text
that does not fit on its band (panels b, d, e at the common scale) is written on white to the right of the block between the tracks (b: the
bands carry the numbers 1 and 2). x of a base = sx0 + (block position - 1) * scale (mirrored for the flipped track).
Source data: <fig dir>/fig5_supp2_host_pair_gene_maps_source_data_<a..e>.csv (one row per drawn feature, x in mm, orientation_drawn) and
<fig dir>/source_data_supp2/ (a copy of every table read).
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig5_supp2_host_pair_gene_maps.py [--data DIR] [--fig-dir DIR] [--repo-copy DIR]
"""
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_gene_map_common as GMC  # noqa: E402
import cpr_names  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
# the indel interval of every track; panel d on the extended contig; since 2026-12-15 panel b = Katanobacteria wwtp_slu1_18528_L (Table 1 pair 4)
# (the folder ..._2026-12-12_indel holds the same rows with the Nomurabacteria insertion allele as the CPR track of L4)
DATA_DIR = f"{F}/bench/figures/fig5_supp2_host_pair_gene_maps_2026-12-15_five_panels"
ap = argparse.ArgumentParser()
ap.add_argument("--data", default=DATA_DIR, help="tables of the data step (tracks, genes, pieces, unaligned)")
ap.add_argument("--fig-dir", default=DATA_DIR)
# the table of the pairs: until 2026-12-12 the default was .../source_data/fig5_lsr_host_source_data_a.csv, which is the gene map of Figure 5a
# since the main figure was re-lettered; the table is fig5_lsr_host_table_pairs.csv there (same rows for the four pairs drawn here)
ap.add_argument("--fig5-table", default=f"{HERE}/figures/paper_final_v2/fig5_lsr_host/source_data/fig5_lsr_host_table_pairs.csv")
ap.add_argument("--repo-copy", default="")
a = ap.parse_args()
NAME = "fig5_supp2_host_pair_gene_maps"
D = a.fig_dir
SD = f"{D}/source_data_supp2"
os.makedirs(SD, exist_ok=True)

import paper_fonts as PF  # noqa: E402
PF.use_paper_font()
INK, MUTED, TRNA_C = "#222222", "#666666", "#117733"
LSR_ORANGE = GMC.LSR[1]
W = 183.0
FL = 4000
GH = 1.3
FS = FSL = FSE = PF.TEXT_PT
SC_MM_PER_KB = 1.5826
LX = 0.5
# FIVE PANELS since 2026-12-15 (shuai: "第五对也应该画上去"): both pairs of the Syntrophorhabdus element, b = L4 (Katanobacteria, in the assembly) and
# c = L4N (Nomurabacteria wwtp_slu1_192_C, the built insertion allele = the panel b of 2026-12-12 / 2026-12-15 a); d = L11, e = L12 (the former c, d).
# Rows (a, b), (c, d), (e); the colour key stands right of e. Each panel follows the orientation of its CPR block (b: the Syntrophorhabdus
# track is reverse complemented, c: forward).
PANELS = [("a", "L2"), ("b", "L4"), ("c", "L4N"), ("d", "L11"), ("e", "L12")]   # until 2026-12-09 five with L7: ("c", "L7") is Figure 5d now
ROWS = [["a", "b"], ["c", "d", "e"]]      # TWO ROWS since 2026-12-15 (shuai: "改变下layout，右边空白多"): each row is justified (below), the key is a strip under the rows
F5_ROW = {"L4N": "L4"}      # pair id of the data step -> row of the Figure 5 table: L4N is the Nomurabacteria pair, the representative sequence of table row L4
SCALE_REF = "L7"                                           # the pair whose block (90.6 kb) fixed the one scale when it was a panel here; kept so the four panels are drawn as before
FLIP = set()                                               # panels whose upper track is drawn reverse complemented (none)
BAND_FC, BAND_AL = "#4D4D4D", 0.18
SPREAD_GAP = 3.6                                          # mm between slanted names (text height 1.9 mm at 45 degrees)
MAX_SHIFT = (12.0, 12.0, 12.0)                                # largest sideways move of a name (priority level 0, 1, 2), mm
PRIORITY = {GMC.LSR[0], "conjugation", "defense / restriction-modification", "regulation", "other recombinase / transposase / IS",
            "replication / repair / nucleic-acid enzyme", "metal / stress / metabolism (host-benefit cargo)"}
TRI_H, TRI_W = 1.2, 1.4                                    # breakpoint triangle, mm


def tsv(p):
    return list(csv.DictReader(open(p)))


for f in ("tracks", "genes", "pieces", "unaligned"):
    shutil.copy(f"{a.data}/{f}.csv", f"{SD}/{f}.csv")
shutil.copy(a.fig5_table, f"{SD}/{os.path.basename(a.fig5_table)}")
TR, GE, PI, UN = (tsv(f"{a.data}/{f}.csv") for f in ("tracks", "genes", "pieces", "unaligned"))
F5 = {r["pair_id"]: r for r in tsv(a.fig5_table)}
# pairs drawn with ONE band over the whole block and ONE identity (shuai 2026-12-15, panel b: "标识整体的identity吧，不要分block了"): the collinear
# alignment pieces of the pair become one piece from the first to the last aligned base, identity = matches / alignment columns summed over
# the pieces (the number of the panel header and of Table 1). The stretch between the pieces that does not align lies under the band and
# gets no mark and no text; it stays in the source data (feature "unaligned stretch (under the band, not marked)").
ONE_BAND = {"L4", "L4N"}
for pid_ in ONE_BAND:
    ps_ = sorted((p_ for p_ in PI if p_["pair"] == pid_), key=lambda p_: int(p_["cpr_blk_start"]))
    assert len(ps_) > 1 and len({p_["strand"] for p_ in ps_}) == 1 and ps_[0]["strand"] == "+", pid_
    assert [int(p_["host_blk_start"]) for p_ in ps_] == sorted(int(p_["host_blk_start"]) for p_ in ps_), (pid_, "pieces not collinear")
    one_ = dict(ps_[0])
    for k_ in ("cpr_blk_end", "host_blk_end", "cpr_win_end", "host_win_end"):
        one_[k_] = ps_[-1][k_]
    one_["piece"] = "+".join(p_["piece"] for p_ in ps_)
    one_["mlen"], one_["blen"] = str(sum(int(p_["mlen"]) for p_ in ps_)), str(sum(int(p_["blen"]) for p_ in ps_))
    one_["identity"] = f"{int(one_['mlen']) / int(one_['blen']):.5f}"
    one_["cpr_len"] = str(int(one_["cpr_blk_end"]) - int(one_["cpr_blk_start"]) + 1)
    one_["host_len"] = str(int(one_["host_blk_end"]) - int(one_["host_blk_start"]) + 1)
    PI = [p_ for p_ in PI if p_["pair"] != pid_] + [one_]
# A panel whose drawn CPR sequence is ANOTHER sequence of the pair than the one the Figure 5 table row stands for (shuai 2026-12-15, panel b: the
# Katanobacteria contig wwtp_slu1_18528_L in place of Nomurabacteria wwtp_slu1_192_C, the table's representative of pair L4). The table is not
# edited (it belongs to the main figure). For such a panel the header takes the ggKbase group of the DRAWN sequence, and the block length
# and the identity of the DRAWN pair, from its alignment pieces (ONE_BAND: the whole block, matches / alignment columns); the checks of
# the table row on the CPR name and on the block length are replaced by the one on the sequence. Source data: header line, columns
# header_from_drawn_pair and fig5_*.
DRAWN_OTHER_SEQ = {"L4": "wwtp_slu1_18528_L"}
# CPR names = the ggKbase group of the CPR sequence (shuai 2026-12-08), as in the Figure 5 table since that day. Since 2026-12-18 (shuai: the
# ggKbase group is the CPR lineage name of every figure and result) read through bench/cpr_names.py, the one reader of the two tables shuai
# gave: the release table (219 circular genomes) and the pair table (the 8 linear contigs of the pairs); both are copied to the source data.
for GG_ in cpr_names.TABLES:
    shutil.copy(GG_, f"{SD}/{os.path.basename(GG_)}")
GROUP_SEQ = {s_: cpr_names.fine(s_) for s_ in cpr_names.load()}      # Figure 5 keeps the finer names of the pair table (shuai 2026-12-18), not the broad group
CUR_ = os.path.join(HERE, "fig5_curated_cpr_genomes.tsv")      # a sequence that replaces a contig (curated genome, contig extended with reads): the group of its contig
shutil.copy(CUR_, f"{SD}/fig5_curated_cpr_genomes.tsv")
for c_ in csv.DictReader(open(CUR_), delimiter="\t"):
    GROUP_SEQ.setdefault(c_["curated_sequence"], GROUP_SEQ[c_["contig"]])

CLS_COL = {GMC.LSR[0]: GMC.LSR[1], "other annotated": GMC.OTHER[1], "unknown": GMC.HYP[1], "flanking gene": GMC.HOST[1], **GMC.CCOL}
# Names and classes of the element genes as Figure 5 writes them (its panel c is the same 27.1 kb element as panel a here: Shedu,
# relaxase, N6 / N4 MTase, radical SAM ...). Key = the gene's first Pfam family (column label of genes.csv); value = (name drawn,
# class or None = the class of genes.csv). The class changes are the ones Figure 5 makes (CLS_A of bench/plot_fig5_lsr_host.py: relaxase =
# conjugation, MTase and the defence systems = defense), plus the CBASS (SAVED, HORMA) and Dnd (DNA phosphorothioation) proteins of the
# 90.6 kb element. A family not listed is written with its Pfam name, underscores as spaces. genes.csv itself is not changed: the
# columns pfam_label and class_from_pfam_rule of the source data keep what it held.
# 2026-12-09 (shuai: "double check the aminotransferase"): the two Pfam-named genes of the dnd cluster of the 90.6 kb element carry their gene
# names. Aminotran_5 (414 aa, divergent from dndBCDE) = DndA, the cysteine desulfurase: it has the PLP-lysine motif SGHK (238-241) and the
# catalytic-cysteine loop SNGSACTS (360-367) of IscS / NifS, so it is no aminotransferase. AAA_23 (658 aa, between dndC and dndE) = DndD.
# Both families occur only there in the five pairs.
# SHORT NAMES since 2026-12-09 (shuai: "看怎么规划下基因名字，节约空间", then "补充图也用同一套短名"): the names of Figure 5 (bench/plot_fig5_lsr_host.py
# holds a copy of this table; change both): no name longer than 13 characters. N6 / N4 MTase -> N6/N4 MTase, glycosyltransferase -> GT4
# (family 4 glycosyltransferase), tyrosine recombinase -> YR, sigma-54 activator / sigma-70 -> the Greek letter with the number, tRNA synthetase
# (Pfam tRNA-synt_2d, the PheRS alpha subunit core) -> PheRS, response regulator (the receiver domain) -> REC domain.
DEFN, CONJ = "defense / restriction-modification", "conjugation"
HAND = {"SduA_N": ("Shedu", DEFN), "N6_N4_Mtase": ("N6/N4 MTase", DEFN), "SAVED": ("SAVED", DEFN), "bacHORMA_1": ("HORMA", DEFN), "SMODS": ("SMODS", None),
        "DndB": ("DndB", DEFN), "DndE": ("DndE", DEFN), "PAPS_reduct": ("DndC", DEFN), "Replic_Relax": ("relaxase", CONJ), "TrwB_AAD_bind": ("TrwB", None),
        "Fer4_12": ("radical SAM", None), "Radical_SAM": ("radical SAM", None), "ABC_tran": ("ABC ATPase", None), "ABC2_membrane_2": ("ABC permease", None),
        "DUF87": ("DUF87 ATPase", None), "Glyco_transf_4": ("GT4", None), "Peptidase_M78": ("M78 peptidase", None),
        "Phage_integrase": ("YR", None), "Phage_int_SAM_1": ("YR", None), "Sigma54_activat": ("\u03c354 activator", None),
        "Sigma70_r4": ("\u03c370", None), "Sigma70_r4_2": ("\u03c370", None), "UvrD-helicase": ("UvrD helicase", None), "HATPase_c_3": ("HATPase", None),
        "ParBc": ("ParB", None), "AAA_31": ("ParA", None), "TetR_N": ("TetR", None), "MarR_2": ("MarR", None), "SHOCT_2": ("SHOCT", None), "FAD_binding_4": ("FAD-binding", None), "AAA_23": ("DndD", DEFN),
        "AAA": ("AAA ATPase", None), "TPR_16": ("TPR", None), "Patatin": ("patatin", None), "Aminotran_5": ("DndA", DEFN),
        "tRNA-synt_2d": ("PheRS", None), "Endonuclease_NS": ("endonuclease", None), "Response_reg": ("REC domain", None)}
for g_ in GE:
    g_["pfam_label"], g_["class_from_pfam_rule"] = g_["label"], g_["class"]
    if g_["feature"] != "CDS" or g_["inside_block"] != "yes" or g_["class"] == GMC.LSR[0] or not g_["label"]:
        continue
    nm_, cl_ = HAND.get(g_["label"], (None, None))
    if nm_ is None:
        nm_ = "HTH" if re.fullmatch(r"HTH_\d+", g_["label"]) else g_["label"].replace("_", " ")
    g_["label"], g_["class"] = nm_, cl_ or g_["class"]
# the measuring figure (text widths) before the real page exists
mfig = plt.figure(figsize=(W / 25.4, 50 / 25.4))
max_ = mfig.add_axes([0, 0, 1, 1])
max_.set_xlim(0, W)
max_.set_ylim(50, 0)
MREND = mfig.canvas.get_renderer()


def twidth(s, fs, **kw):
    t = max_.text(0, 0, s, fontsize=fs, **kw)
    w = t.get_window_extent(MREND)
    t.remove()
    return (max_.transData.inverted().transform((w.x1, 0))[0] - max_.transData.inverted().transform((w.x0, 0))[0])


def latin(s):
    return bool(re.fullmatch(r"[A-Z][a-z]+ [a-z]+", s)) and not s.split()[1].startswith("sp")


# pair id -> what follows the ggKbase group in the CPR name of a panel (header and lower track). shuai 2026-12-12: "a 标记好是 Saccharibacteria (sp. 2)":
# the CPR of panel a (pair L2, GTDB genus CAZWBG01) is the second Saccharibacteria species of the text; the one of Figure 5a (pair L1; Figure 5b until the panels a and b of Figure 5 were swapped on 2026-12-12,
# DAISWL01) is sp. 1 (16S rRNA genes 88.5 % identical)
CPR_NAME_SUFFIX = {"L2": " (sp. 2)"}


def track_lines(t, pn):
    if t["track"] == "upper":
        f5_ = F5[F5_ROW.get(t["pair"], t["pair"])]                                  # the name as the Figure 5 table writes it
        lines = [[(f5_["nonCPR_arc_label"], "italic" if f5_["nonCPR_arc_italic"] == "TRUE" else "normal")], [(re.sub(r"_[A-Z]$", "", t["phylum"]), "grey")]]
        if pn in FLIP:
            lines.append([("reverse strand", "grey")])
    else:
        lines = [[(GROUP_SEQ[t["sequence"]] + CPR_NAME_SUFFIX.get(t["pair"], ""), "normal")], [("CPR", "grey")]]
        if t["note"].startswith("insertion allele built"):          # the track is a built insertion allele (note of tracks.csv), not an assembled sequence
            lines.append([("insertion allele", "grey")])
    return lines


def line_w(line):
    return sum(twidth(s_, FSE if st_ == "grey" else FS, fontstyle="italic" if st_ == "italic" else "normal") for s_, st_ in line)


def tidy(lbl):
    return lbl if len(lbl) <= 24 else lbl[:23] + "."


def band_text(p):
    """(kb text, identity text) of a piece: length = the piece on the non-CPR sequence (as the block length of the Figure 5 table),
    identity = matches / alignment columns from the counts; a piece with a difference is never written as 100.00"""
    kb_ = f"{int(p['host_len']) / 1000:.1f} kb"
    id_ = f"{int(p['mlen']) / int(p['blen']) * 100:.2f}"
    id_ = "> 99.99" if (id_ == "100.00" and int(p["mlen"]) < int(p["blen"])) else id_
    return kb_, id_


# ------------------------------------------------------------------------------------------------ panel specs
SPEC = {}
for pn, pid in PANELS:
    t = {x["track"]: x for x in TR if x["pair"] == pid}
    up, lo = t["upper"], t["lower"]
    f5 = F5[F5_ROW.get(pid, pid)]
    # header = the row of the Figure 5 table: both names as in the table, shared block (kb), identity (%)
    assert f5["nonCPR_arc_label"] in (up["species"], up["genus"]), (pid, f5["nonCPR_arc_label"])
    pcs = [p for p in PI if p["pair"] == pid]
    drawn_other = pid in DRAWN_OTHER_SEQ
    if drawn_other:
        assert lo["sequence"] == DRAWN_OTHER_SEQ[pid] and len(pcs) == 1 and pid in ONE_BAND, (pid, lo["sequence"])
        grp = GROUP_SEQ[lo["sequence"]]
        assert grp != f5["cpr_ggkbase_group"] or f5["cpr_arc_label"] != lo["genus"], (pid, "the table's representative is drawn: drop the override")
        hdr_kb, hdr_id = band_text(pcs[0])
        hdr_block = f"{hdr_kb}, {hdr_id} %"
    else:
        assert f5["cpr_arc_label"] == lo["genus"], (pid, f5["cpr_arc_label"], lo["genus"])
        assert abs(int(f5["max_block_length"]) - max(int(up["block_length"]), int(lo["block_length"]))) <= 50, (pid, f5["max_block_length"])
        hdr_block = f"{int(f5['max_block_length']) / 1000:.1f} kb, {float(f5['max_identity']) * 100:.2f} %"
        grp = f5["cpr_ggkbase_group"]
        assert grp == GROUP_SEQ[lo["sequence"]], (pid, grp, lo["sequence"])   # the sequence drawn is of the group the table row names
    hdr_runs = [(grp + CPR_NAME_SUFFIX.get(pid, ""), "normal"), (" / ", "normal"),
                (f5["nonCPR_arc_label"], "italic" if f5["nonCPR_arc_italic"] == "TRUE" else "normal"),
                ]       # no "· length, identity" since 2026-12-15 (two-row layout): the band label of the panel carries them; hdr_block stays in the source data (header_block)
    gen = {k: [g for g in GE if g["pair"] == pid and g["track"] == k and g["drawn"] == "1"] for k in ("upper", "lower")}
    tc = max(line_w(l) for k_, tt in (("u", up), ("l", lo)) for l in track_lines(tt, pn)) + 1.5
    SPEC[pn] = dict(hdr_block=hdr_block, pn=pn, pid=pid, up=up, lo=lo, pcs=pcs, gen=gen, hdr=hdr_runs, f5=f5, tc=tc, drawn_other=drawn_other, flip=pn in FLIP,
                    blen=max(int(up["block_length"]), int(lo["block_length"])))
# the one scale: unchanged from the five-panel version, where the panel of pair SCALE_REF took the page width
_rt = {x["track"]: x for x in TR if x["pair"] == SCALE_REF}
_rtc = max(line_w(l) for tt in (_rt["upper"], _rt["lower"]) for l in track_lines(tt, "")) + 1.5
SC = SC_MM_PER_KB / 1000.0                                                                                                          # mm per bp (constant, see the docstring)
for sp in SPEC.values():
    sp["wtrack"] = (sp["blen"] + 2 * FL) * SC


def hdr_width(sp):
    return sum(twidth(s_, PF.TEXT_PT, fontstyle=st_) for s_, st_ in sp["hdr"])


def tfun(sp, k):
    """u (bp from the block start of the track, left edge of base b = b - 1) -> unmirrored / mirrored x offset (mm from sx0)"""
    t = sp[("up" if k == "upper" else "lo")]
    blen = int(t["block_length"])
    flip = sp["flip"] and k == "upper"
    return (lambda u: (blen - u) * SC) if flip else (lambda u: u * SC)


# ------------------------------------------------------------------------------------------------ horizontal geometry
GAPX = 6.0
def callout_lines(sp):
    """pieces whose text does not fit on the band are written on white right of the block, between the tracks (decided after the band test)"""
    return sp.get("callout", [])


# panels of a row follow each other; a callout (text right of the block) pushes the next panel
for row in ROWS:
    x = LX
    for pn in row:
        sp = SPEC[pn]
        sp["xo"] = x
        sp["sx0"] = x + sp["tc"] + FL * SC
        sp["xr_track"] = x + sp["tc"] + sp["wtrack"]
        sp["xr"] = sp["xr_track"]
        x = sp["xr"] + GAPX                                    # provisional; callouts widen this below
# band geometry (x of the polygons) needs only sx0 and the scale: decide per piece whether its text fits on the band
BAND_Y = {}                                                    # filled per row (heights known there)


def band_geom(sp, p):
    fu, fl_ = tfun(sp, "upper"), tfun(sp, "lower")
    sx0 = sp["sx0"]
    xu_s, xu_e = sx0 + fu(int(p["host_blk_start"]) - 1), sx0 + fu(int(p["host_blk_end"]))
    xl_s, xl_e = sx0 + fl_(int(p["cpr_blk_start"]) - 1), sx0 + fl_(int(p["cpr_blk_end"]))
    if p["strand"] == "-":
        xl_s, xl_e = xl_e, xl_s
    return xu_s, xu_e, xl_s, xl_e


def fits_on_band(sp, p, gap, short=False):
    """search a place for the text fully inside the band (one line, else two lines); returns (lines, xc, t) or None.
    short=True: the text without the word "identical" ("27.4 kb, > 99.99 %", the form of the panel header), one line"""
    xu_s, xu_e, xl_s, xl_e = band_geom(sp, p)
    kb_, id_ = band_text(p)
    one = [f"{kb_}, {id_} % identical"]
    two = [kb_, f"{id_} % identical"]
    hband = gap - 2 * (GH + 0.4)
    twisted = (xu_e - xu_s) * (xl_e - xl_s) < 0
    for lines, fs in ((([f"{kb_}, {id_} %"], PF.TEXT_PT),) if short else ((one, PF.TEXT_PT), (two, PF.TEXT_PT))):
        w = max(twidth(s_, fs, fontweight="bold") for s_ in lines) + 1.4
        h = (2.6 if len(lines) == 1 else 5.6) + 0.6
        if h > hband:
            continue
        ts = [i / 100 for i in range(10, 95, 2)]
        ts.sort(key=(lambda t: t) if twisted else (lambda t: abs(t - 0.5)))
        for t in ts:
            t1, t2 = t - h / 2 / hband, t + h / 2 / hband
            if t1 < 0 or t2 > 1:
                continue
            e = [((xu_s + (xl_s - xu_s) * tt), (xu_e + (xl_e - xu_e) * tt)) for tt in (t1, t2)]
            sg = [(b - a_) for a_, b in e]
            if sg[0] * sg[1] <= 0:
                continue
            lo_ = max(min(a_, b) for a_, b in e)
            hi_ = min(max(a_, b) for a_, b in e)
            if hi_ - lo_ >= w:
                return lines, (lo_ + hi_) / 2, t
    return None


def fits_on_white(sp, p, gap):
    """fallback: the text on WHITE at mid height between the tracks, clear of every band (bow ties leave a white strip where they cross);
    the place nearest to the band wins. Returns (lines, xc, t) or None"""
    hband = gap - 2 * (GH + 0.4)
    xu_s, xu_e, xl_s, xl_e = band_geom(sp, p)
    xcen = (xu_s + xu_e + xl_s + xl_e) / 4
    kb_, id_ = band_text(p)
    for lines, fs in (([f"{kb_}, {id_} % identical"], PF.TEXT_PT), ([kb_, f"{id_} % identical"], PF.TEXT_PT)):
        w = max(twidth(s_, fs, fontweight="bold") for s_ in lines) + 1.2
        h = (2.6 if len(lines) == 1 else 5.6) + 0.6
        for t in (0.5, 0.42, 0.58):
            t1, t2 = t - h / 2 / hband, t + h / 2 / hband
            if t1 < 0 or t2 > 1:
                continue
            blocked = []
            for q in sp["pcs"]:
                qa = band_geom(sp, q)
                for tt in [t1 + (t2 - t1) * i / 6 for i in range(7)]:
                    e1, e2 = qa[0] + (qa[2] - qa[0]) * tt, qa[1] + (qa[3] - qa[1]) * tt
                    blocked.append((min(e1, e2) - 0.6, max(e1, e2) + 0.6))
            x0_, x1_ = sp["sx0"] - FL * SC, sp["sx0"] + (sp["blen"] + FL) * SC
            for xc in sorted((x0_ + w / 2 + i * 0.5 for i in range(int((x1_ - x0_ - w) / 0.5) + 1)), key=lambda x: abs(x - xcen)):
                if all(xc + w / 2 <= lo_ or xc - w / 2 >= hi_ for lo_, hi_ in blocked):
                    return lines, xc, t
    return None


# vertical plan needs the gap per row; the band fit depends on the gap, so the gaps are fixed first (b: 3 callout lines, c: bow ties)
ROW_GAP = {0: 12.5, 1: 12.5}                           # gap between the two tracks, per row (as rows 1 and 3 of the five-panel version)
for ri, row in enumerate(ROWS):
    for pn in row:
        sp = SPEC[pn]
        sp["gap"] = ROW_GAP[ri]
        sp["place"] = {}
        for p in sp["pcs"]:
            sp["place"][p["piece"]] = fits_on_band(sp, p, sp["gap"])
            sp.setdefault("on_white", {})[p["piece"]] = False
        if sp["pid"] == "L7" and any(v is None for v in sp["place"].values()):
            # bow ties: a text that does not fit in its own band would have to go on the white strip between the two bands, where it
            # reads as belonging to either. All pieces of the panel then take the short form, each inside its own band.
            short_ = {p["piece"]: fits_on_band(sp, p, sp["gap"], short=True) for p in sp["pcs"]}
            if all(v is not None for v in short_.values()):
                sp["place"] = short_
        for p in sp["pcs"]:
            if sp["place"][p["piece"]] is None and len(sp["pcs"]) > 1 and sp["pid"] == "L7":      # last resort: the white strip between them
                sp["place"][p["piece"]] = fits_on_white(sp, p, sp["gap"])
                sp["on_white"][p["piece"]] = sp["place"][p["piece"]] is not None
        sp["callout"] = [(p, band_text(p)) for p in sp["pcs"] if sp["place"][p["piece"]] is None]
        # unaligned stretch (white gap between two collinear pieces) goes into the callout list of its panel
        sp["gaps_all"] = [u for u in UN if u["pair"] == sp["pid"] and u["kind"] == "between pieces" and u["host_len"] != ""]
        sp["gaps"] = [] if sp["pid"] in ONE_BAND else sp["gaps_all"]          # one band: the unaligned stretch is not called out
# panels with a callout: the text starts right of the block end and may reach beyond the panel; the next panel moves right
for row in ROWS:
    x = LX
    for pn in row:
        sp = SPEC[pn]
        sp["xo"] = x
        sp["sx0"] = x + sp["tc"] + FL * SC
        sp["xr_track"] = x + sp["tc"] + sp["wtrack"]
        sp["xr"] = sp["xr_track"]
        sp["call_lines"] = []
        if sp["callout"]:
            num = len(sp["pcs"]) > 1
            for i, (p, (kb_, id_)) in enumerate(sp["callout"]):
                sp["call_lines"].append(((f"{sp['pcs'].index(p) + 1}  " if num else "") + (f"{kb_}, {id_} % identical" if num else f"{kb_}\n{id_} % identical"), p))
            for u in sp["gaps"]:
                sp["call_lines"].append((f"white gap  {max(int(u['cpr_len']), int(u['host_len'])) / 1000:.1f} kb, not alignable", u))
            xb = sp["sx0"] + max(int(sp["up"]["block_length"]), int(sp["lo"]["block_length"])) * SC + 1.8
            # the name of an upper-track tRNA at the block end is written right of it, under the track (see "tRNA names" below): the callout starts right of that name
            for g_ in sp["gen"]["upper"]:
                if g_["feature"] == "tRNA":
                    s_, e_ = int(g_["blk_start"]), int(g_["blk_end"])
                    bl_ = int(sp["up"]["block_length"])
                    if min(abs(s_ - bl_), abs(e_ - bl_)) <= 150 and not min(abs(s_ - 1), abs(e_ - 1)) <= 150:
                        xt_ = sp["sx0"] + (s_ - 1 + e_) / 2 * SC
                        xb = max(xb, xt_ + 0.8 + twidth(g_["label"].split("(")[0], PF.TEXT_PT, fontweight="bold") + 1.5)
            sp["call_x"] = xb
            sp["xr"] = max(sp["xr"], xb + max(twidth(l_, PF.TEXT_PT, fontweight="bold") for t_, _ in sp["call_lines"] for l_ in t_.split("\n")) + 0.5)
        x = sp["xr"] + GAPX
# JUSTIFIED ROWS: the free width of a row is spread equally over the gaps between its panels, so that the right extent of the last panel
# (the right end of its track, callout text or header, whichever reaches farthest) is the right margin W - 0.5; the first panel stays at LX.
# The gap may fall below GAPX down to GAP_MIN; below that the row does not fit (nothing is shrunk: scale, fonts and header texts stay).
GAP_MIN = 3.9
ROW_GAPS_MM = {}
for ri_, row in enumerate(ROWS):
    for pn in row:
        SPEC[pn]["xext"] = max(SPEC[pn]["xr"], SPEC[pn]["xo"] + 5.0 + hdr_width(SPEC[pn]))
    if len(row) > 1:
        wid_ = [SPEC[pn]["xext"] - SPEC[pn]["xo"] for pn in row]
        gap_ = (W - 0.5 - LX - sum(wid_)) / (len(row) - 1)
        assert gap_ >= GAP_MIN, ("row does not fit", ri_, [round(w_, 1) for w_ in wid_], "over by", round((GAP_MIN - gap_) * (len(row) - 1), 2), "mm")
        ROW_GAPS_MM[ri_] = gap_
        cur_ = LX
        for pn, w_ in zip(row, wid_):
            sp = SPEC[pn]
            dx_ = cur_ - sp["xo"]
            for k_ in ("xo", "sx0", "xr_track", "xr", "xext") + (("call_x",) if "call_x" in sp else ()):
                sp[k_] += dx_
            cur_ += w_ + gap_
print("row gaps between panels (mm):", {k: round(v, 2) for k, v in ROW_GAPS_MM.items()})
for row in ROWS:
    for i_, pn in enumerate(row):
        lim_ = SPEC[row[i_ + 1]]["xo"] - 1.5 if i_ + 1 < len(row) else W - 0.5
        assert hdr_width(SPEC[pn]) + 5.0 + SPEC[pn]["xo"] <= lim_, ("header too wide", pn)
print([(pn_, p_["piece"]) for pn_, v_ in SPEC.items() for p_ in v_["pcs"] if v_["place"][p_["piece"]] is None]); print({k: (round(v["xo"], 1), round(v["xr_track"], 1), round(v["xr"], 1), round(v["tc"], 1), v["callout"] and len(v["callout"])) for k, v in SPEC.items()}, "SC", SC * 1000)
assert all(SPEC[row[-1]]["xext"] <= W - 0.5 + 1e-6 for row in ROWS)


# ------------------------------------------------------------------------------------------------ slanted names
H_TXT = FSL * 0.3528


HMAX = {"a": 24.0, "b": 24.0, "c": 24.0, "d": 22.0, "e": 24.0}      # height of the name band: lower-priority names that would make it taller are dropped


def pick_names(sp, lo_x, hi_x, tri_x):
    """names of the upper track: priority classes first, 'other annotated' where they fit; each name keeps its place within MAX_SHIFT of
    its gene, names never overlap and stay inside [lo_x, hi_x]. Returns the placed names (xl = x of the name start)."""
    up, fu = sp["up"], tfun(sp, "upper")
    b0, lo_b, hi_b = int(up["win_block_start"]), int(up["win_draw_lo"]), int(up["win_draw_hi"])
    cand = []
    for g in sp["gen"]["upper"]:
        if g["feature"] == "CDS" and g["inside_block"] == "yes" and g["label"]:
            s, e = max(int(g["blk_start"]), lo_b - b0 + 1), min(int(g["blk_end"]), hi_b - b0 + 1)
            xm = sp["sx0"] + (fu(s - 1) + fu(e)) / 2
            lv = 0 if g["class"] == GMC.LSR[0] else (1 if g["class"] in PRIORITY else 2)
            lab = tidy(g["label"])
            bold = lv == 0
            w = twidth(lab, FSL, fontweight="bold" if bold else "normal")
            raise_ = 0.0
            if lv >= 1 and (w + H_TXT) * 0.7071 > HMAX[sp["pn"]] + (4.0 if lv == 1 else 0.0):
                continue
            cand.append(dict(g=g, x=xm, lab=lab, bold=bold, lv=lv, w=w, raise_=raise_, aa=int(g["aa"] or 0)))

    def place(keep):
        keep = sorted(keep, key=lambda c: c["x"])
        if not keep:
            return keep, True
        xs = GMC.spread([c["x"] for c in keep], SPREAD_GAP)
        def clear(x):                                              # a name does not start over a breakpoint triangle of the upper track
            for xt in tri_x:
                if xt - 1.3 <= x <= xt + 0.8:
                    return xt + 0.9
            return x
        for i, c in enumerate(keep):
            c["xl"] = clear(max(xs[i], lo_x + 0.4, (keep[i - 1]["xl"] + SPREAD_GAP) if i else -1e9))
        for i in range(len(keep) - 1, -1, -1):
            c = keep[i]
            lim = hi_x - (c["w"] + H_TXT) * 0.7071
            if i + 1 < len(keep):
                lim = min(lim, keep[i + 1]["xl"] - SPREAD_GAP)
            c["xl"] = min(c["xl"], lim)
        ok = all(c["xl"] >= lo_x + 0.4 - 1e-6 for c in keep) and all(keep[i]["xl"] - keep[i - 1]["xl"] >= SPREAD_GAP - 1e-6 for i in range(1, len(keep)))
        ok = ok and all(abs(c["xl"] - c["x"]) <= MAX_SHIFT[c["lv"]] for c in keep) and all(not any(xt - 1.3 <= c["xl"] <= xt + 0.8 for xt in tri_x) for c in keep)
        return keep, ok
    keep = []
    for lv in (0, 1, 2):
        for c in sorted((c for c in cand if c["lv"] == lv), key=lambda c: -c["aa"]):
            trial, ok = place(keep + [c])
            if ok:
                keep = trial
            else:
                c["dropped"] = True
                keep, _ = place(keep)
    keep, ok = place(keep)
    assert ok, sp["pn"]
    return keep, [c for c in cand if c.get("dropped")]


# u of the indel boundaries of a track. The names of the upper track start 0.4 mm above the top of a dashed line (the height the
# triangles had is kept free), so a name need not keep clear of one: tri_up_x, the x a name had to avoid, is empty
def indel_u(t):
    """u (bp from the block start of the track) of the two indel boundaries of a track, () where the track has no indel evidence"""
    if t.get("win_indel_start", "") == "":
        return ()
    b0 = int(t["win_block_start"])
    return (int(t["win_indel_start"]) - b0, int(t["win_indel_end"]) - b0 + 1)


for sp in SPEC.values():
    sp["tri_up_x"] = []
# right limit of the names of a panel: the next panel of the row, or the page (d: the key at its right)
KEYW = 52.0
for row in ROWS:
    for i, pn in enumerate(row):
        sp = SPEC[pn]
        if i + 1 < len(row):
            sp["name_hi"] = SPEC[row[i + 1]]["xo"] - 1.5
        else:
            sp["name_hi"] = W - 0.5
        sp["names"], sp["dropped"] = pick_names(sp, sp["xo"] + 0.5, sp["name_hi"], sp["tri_up_x"])
        sp["glab"] = max([(c["w"] + H_TXT) * 0.7071 + c["raise_"] for c in sp["names"]] + [3.0]) + 2.6 + (TRI_H - 0.2)

# ------------------------------------------------------------------------------------------------ vertical geometry
HDR_H = 5.4                                                     # letter + header line
BELOW = 8.8
for ri, row in enumerate(ROWS):
    glab = max(SPEC[pn]["glab"] for pn in row)
    for pn in row:
        SPEC[pn]["row_glab"] = glab
TOP = 0.8
ROWTOP, y = {}, TOP
for ri, row in enumerate(ROWS):
    ROWTOP[ri] = y
    y += HDR_H + SPEC[row[0]]["row_glab"] + ROW_GAP[ri] + BELOW
# key = a horizontal strip under the last row, left-aligned: 2 rows x 5 columns, filled row by row (row pitch 3.9 mm)
KX0, KNCOL = LX, 5
KY = y + 1.5
H = KY + 3.9 + 1.8 + 0.8
plt.close(mfig)
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")
REND = fig.canvas.get_renderer()


def runs(x, y, line, fs, va="center"):
    for s, st in line:
        kw = dict(fontstyle="italic" if st == "italic" else "normal", color=MUTED if st == "grey" else INK)
        size = FSE if st == "grey" else fs
        ax.text(x, y, s, fontsize=size, ha="left", va=va, **kw)
        x += twidth(s, size, **kw)


def arrow(x0, x1, y, strand, color):
    hl = min(1.1, 0.6 * (x1 - x0))
    pts = ([(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if strand == "+" else
           [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)])
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec="black", lw=0.35, zorder=3))


def indel_line(x, y):
    """dashed vertical line across the track at an indel boundary (same reach as the contig-end bar)"""
    ax.plot([x, x], [y - 2.6, y + 2.6], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt", zorder=8)


SRC = {pn: [] for pn, _ in PANELS}
used_classes = set()
ORIENT = lambda sp, k: ("mirrored: reverse complement of the CPR-block orientation" if (sp["flip"] and k == "upper") else "as the CPR block")   # noqa: E731
for ri, row in enumerate(ROWS):
    ytop = ROWTOP[ri]
    yu = ytop + HDR_H + SPEC[row[0]]["row_glab"]
    yl = yu + ROW_GAP[ri]
    for pn in row:
        sp = SPEC[pn]
        pid, sx0, xo = sp["pid"], sp["sx0"], sp["xo"]
        S = SRC[pn]
        ax.text(xo, ytop + 4.2, pn, fontsize=PF.LETTER_PT, fontweight="bold", ha="left", va="baseline")
        hx = xo + 5.0
        for s_, st_ in sp["hdr"]:
            ax.text(hx, ytop + 4.2, s_, fontsize=PF.TEXT_PT, ha="left", va="baseline", color=INK, fontstyle=st_)
            hx += twidth(s_, PF.TEXT_PT, fontstyle=st_)
        S.append(dict(pair=pid, feature="header line", track="", sequence="", label="".join(s_ for s_, _ in sp["hdr"]), label_drawn=1, x_mm=round(xo + 5.0, 3), x_end_mm=round(hx, 3),
                      source_table=os.path.basename(a.fig5_table), fig5_pair_id=sp["f5"]["pair_id"], fig5_max_block_length=sp["f5"]["max_block_length"], fig5_max_identity=sp["f5"]["max_identity"], header_block=sp["hdr_block"],
                      **(dict(header_from_drawn_pair=1, note=(f"the drawn CPR sequence {sp['lo']['sequence']} is not the representative of the table row (CPR {sp['f5']['cpr_arc_label']}, {sp['f5']['cpr_ggkbase_group']}): "
                            "the header group is the ggKbase group of the drawn sequence, block length and identity are those of its alignment pieces; the fig5_* columns are the table row, not the header")) if sp["drawn_other"] else {})))

        def base(t, **kw):
            return dict(pair=pid, track=t["track"], sequence=t["sequence"], orientation_drawn=ORIENT(sp, t["track"]), **kw)
        # ---- bands (one per alignment piece), the one grey; texts on the band where they fit
        for i, p in enumerate(sp["pcs"]):
            xu_s, xu_e, xl_s, xl_e = band_geom(sp, p)
            pts = [(xu_s, yu + GH + 0.4), (xu_e, yu + GH + 0.4), (xl_e, yl - GH - 0.4), (xl_s, yl - GH - 0.4)]
            ax.add_patch(Polygon(pts, closed=True, fc=BAND_FC, alpha=BAND_AL, ec="none", zorder=1))
            twisted = (xu_e - xu_s) * (xl_e - xl_s) < 0
            kb_, id_ = band_text(p)
            pl = sp["place"][p["piece"]]
            if pl is not None:
                lines, xc, t_ = pl
                hband = (yl - GH - 0.4) - (yu + GH + 0.4)
                yt = (yu + GH + 0.4) + t_ * hband
                for j, s_ in enumerate(lines):
                    ax.text(xc, yt + (j - (len(lines) - 1) / 2) * 3.0, s_, ha="center", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK, zorder=2)
                label, where = " | ".join(lines), ("on white between the bands" if sp["on_white"].get(p["piece"]) else "on the band")
            else:
                if len(sp["pcs"]) > 1:                          # the number of the piece, on the band (it fits: a digit)
                    xm = (min(xu_s, xu_e) + max(xu_s, xu_e) + min(xl_s, xl_e) + max(xl_s, xl_e)) / 4
                    ax.text(xm, (yu + yl) / 2, str(i + 1), ha="center", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK, zorder=2)
                label, where = f"{kb_}, {id_} % identical", "on white right of the block" + (f" (piece number {i + 1} on the band)" if len(sp["pcs"]) > 1 else "")
            S.append(dict(pair=pid, feature="band (alignment piece)", track="between", sequence="", piece=p["piece"], start=f"CPR {p['cpr_blk_start']}-{p['cpr_blk_end']}",
                          end=f"non-CPR {p['host_blk_start']}-{p['host_blk_end']}", strand=p["strand"], label=label, label_drawn=1, text_placed=where,
                          band_twisted=int(twisted), x_mm=round(min(xu_s, xu_e, xl_s, xl_e), 3), x_end_mm=round(max(xu_s, xu_e, xl_s, xl_e), 3),
                          x_upper_from_mm=round(xu_s, 3), x_upper_to_mm=round(xu_e, 3), x_lower_from_mm=round(xl_s, 3), x_lower_to_mm=round(xl_e, 3),
                          aligned_bp=p["blen"], identity=p["identity"], mlen=p["mlen"], host_len=p["host_len"],
                          note=("one band over the whole block: the alignment pieces " + p["piece"] + " joined; identity = matches / alignment columns summed over the pieces"
                                if pid in ONE_BAND else "")))
        # ---- callout on white, right of the block, between the tracks
        if sp["call_lines"]:
            allines = [(l_, txt) for txt, _ in sp["call_lines"] for l_ in txt.split("\n")]
            n = len(allines)
            for j, (l_, txt) in enumerate(allines):
                yc = (yu + yl) / 2 + (j - (n - 1) / 2) * 3.0
                ax.text(sp["call_x"], yc, l_, ha="left", va="center", fontsize=PF.TEXT_PT, fontweight="bold", color=INK)
                S.append(dict(pair=pid, feature="callout text", track="between", sequence="", label=l_, label_drawn=1, x_mm=round(sp["call_x"], 3),
                              x_end_mm=round(sp["call_x"] + twidth(l_, PF.TEXT_PT, fontweight="bold"), 3), y_mm=round(yc, 3)))
        for u in sp["gaps_all"]:
            marked = pid not in ONE_BAND
            S.append(dict(pair=pid, feature="unaligned stretch (white)" if marked else "unaligned stretch (under the band, not marked)", track="between", sequence="",
                          start=f"CPR {u['cpr_start']}-{u['cpr_end']}", end=f"non-CPR {u['host_start']}-{u['host_end']}",
                          label=f"{max(int(u['cpr_len']), int(u['host_len'])) / 1000:.1f} kb, not alignable", label_drawn=int(marked), cpr_len=u["cpr_len"], host_len=u["host_len"], edlib_identity=u["edlib_identity"]))
        # ---- tracks
        for k, t in (("upper", sp["up"]), ("lower", sp["lo"])):
            y = yu if k == "upper" else yl
            fm = tfun(sp, k)
            flip = sp["flip"] and k == "upper"
            b0 = int(t["win_block_start"])
            lo_b, hi_b = int(t["win_draw_lo"]) - b0 + 1, int(t["win_draw_hi"]) - b0 + 1
            xa_, xb_ = sorted((sx0 + fm(lo_b - 1), sx0 + fm(hi_b)))
            ax.plot([xa_, xb_], [y, y], color="#777777", lw=0.6, zorder=2)
            lines = track_lines(t, pn)
            nl = len(lines)
            for i, line in enumerate(lines):
                runs(xo, y + (i - (nl - 1) / 2) * 3.0, line, FS)
            assert xo + max(line_w(l) for l in lines) <= xo + sp["tc"], (pn, k)
            blen_t = int(t["block_length"])
            for g in sp["gen"][k]:
                s, e = int(g["blk_start"]), int(g["blk_end"])
                s2, e2 = max(s, lo_b), min(e, hi_b)
                x0, x1 = sorted((sx0 + fm(s2 - 1), sx0 + fm(e2)))
                strand = g["strand"] if not flip else ("-" if g["strand"] == "+" else "+")
                if g["feature"] == "tRNA":
                    ax.add_patch(Rectangle((x0, y - 2.0), max(x1 - x0, 0.55), 4.0, fc=TRNA_C, ec="none", zorder=6))
                    near_start = min(abs(s - 1), abs(e - 1)) <= 150
                    near_end = min(abs(s - blen_t), abs(e - blen_t)) <= 150
                    S.append(base(t, feature="tRNA", start=g["contig_start"], end=g["contig_end"], strand=strand, cls="tRNA", label=g["label"], label_drawn=int(near_start or near_end),
                                  x_mm=round(x0, 3), x_end_mm=round(x1, 3), blk_start=s, blk_end=e))
                    if near_start or near_end:
                        sp.setdefault("tl", []).append(((x0 + x1) / 2, g["label"].split("(")[0], k, near_start != flip))
                    continue
                cls = g["class"]
                used_classes.add(cls)
                arrow(x0, x1, y, strand, CLS_COL[cls])
                nm = any(c["g"] is g for c in sp["names"]) if k == "upper" else False
                S.append(base(t, feature="gene" if g["inside_block"] == "yes" else "flank gene", start=g["contig_start"], end=g["contig_end"], strand=strand, strand_in_CPR_orientation=g["strand"],
                              cls=cls, label=g["label"], pfam=g["pfam"], pfam_label=g.get("pfam_label", ""), class_from_pfam_rule=g.get("class_from_pfam_rule", ""), aa=g["aa"], label_drawn=int(nm),
                              x_mm=round(x0, 3), x_end_mm=round(x1, 3), blk_start=s, blk_end=e))
            S.append(base(t, feature="element block", start=t["block_contig"].split(":")[1].split("-")[0], end=t["block_contig"].split(":")[1].split("-")[1], label=t["note"], label_drawn=0,
                          x_mm=round(min(sx0 + fm(0), sx0 + fm(blen_t)), 3), x_end_mm=round(max(sx0 + fm(0), sx0 + fm(blen_t)), 3)))
            if t.get("element_contig"):
                e0_, e1_ = int(t["win_element_start"]) - b0, int(t["win_element_end"]) - b0 + 1
                S.append(base(t, feature="element", start=t["element_contig"].split(":")[1].split("-")[0], end=t["element_contig"].split(":")[1].split("-")[1],
                              label="the element (the interval the empty-site reads of the sample lack), longer than the block", label_drawn=0,
                              x_mm=round(min(sx0 + fm(e0_), sx0 + fm(e1_)), 3), x_end_mm=round(max(sx0 + fm(e0_), sx0 + fm(e1_)), 3)))
            for flag, side in ((int(t["contig_end_left"]), "left"), (int(t["contig_end_right"]), "right")):
                if flag:
                    dside = side if not flip else ("right" if side == "left" else "left")
                    xe = xa_ if dside == "left" else xb_
                    ax.plot([xe, xe], [y - 2.6, y + 2.6], color=INK, lw=0.9, solid_capstyle="butt", zorder=6)
                    ax.text(xe + (1.0 if dside == "left" else -1.0), y + 3.6, "contig end", ha="left" if dside == "left" else "right", va="top", fontsize=PF.TEXT_PT, color=MUTED)
                    S.append(base(t, feature="contig end", label=f"contig end ({side})", label_drawn=1, x_mm=round(xe, 3), x_end_mm=round(xe, 3),
                                  bp_flank_drawn=int(t["draw_left_bp"] if side == "left" else t["draw_right_bp"])))
            # indel boundaries of this track: a dashed line at each end of the interval the reads without the element lack
            for side_, u_ in zip(("first", "second"), indel_u(t)):
                xb = sx0 + fm(u_)
                indel_line(xb, y)
                S.append(base(t, feature="indel boundary", label=f"{side_} boundary of the indel (window order)", label_drawn=1, x_mm=round(xb, 3), x_end_mm=round(xb, 3),
                              position=t["indel_contig"], blk_start=u_, note=t["indel_evidence"], source=t["indel_source"]))
        # ---- slanted names over the upper track (with a thin leader when a name moved sideways)
        for c in sp["names"]:
            yb = yu - GH - 0.1 - TRI_H - 0.4 - c["raise_"]          # above the breakpoint triangles (their top is GH + 0.1 + TRI_H over the track line)
            tx = ax.text(c["xl"] - 0.4, yb, c["lab"], rotation=45, rotation_mode="anchor", ha="left", va="bottom", fontsize=FSL,
                         color=LSR_ORANGE if c["bold"] else INK, fontweight="bold" if c["bold"] else "normal")
            bb = tx.get_window_extent(REND)
            (bx1, by_top), (bx0, _) = ax.transData.inverted().transform((bb.x1, bb.y1)), ax.transData.inverted().transform((bb.x0, bb.y0))
            assert by_top >= ytop + HDR_H - 0.2 and bx1 <= sp["name_hi"] + 0.3 and bx0 >= sp["xo"] - 0.2, (pid, c["lab"], by_top, ytop, bx1, sp["name_hi"], bx0)
            if abs(c["xl"] - c["x"]) > 1.5 or c["raise_"] > 0:
                ax.plot([c["x"], c["xl"] - 0.2], [yu - GH - 0.15, yb + 0.1], color=MUTED, lw=0.25, zorder=2)
            S.append(dict(pair=pid, feature="gene name", track="upper", sequence=sp["up"]["sequence"], orientation_drawn=ORIENT(sp, "upper"), start=c["g"]["contig_start"], end=c["g"]["contig_end"],
                          cls=c["g"]["class"], label=c["lab"], label_drawn=1, x_mm=round(c["xl"], 3), x_end_mm=round(c["x"], 3)))
        # ---- tRNA names (green, once per track and name) under the track: on the side away from the band / the triangle
        seen = set()
        for xm, txt, k, at_left in sorted(sp.get("tl", [])):
            if (txt, k) in seen:
                continue
            seen.add((txt, k))
            y = yu if k == "upper" else yl
            if k == "upper":
                ax.text(xm - 0.8 if at_left else xm + 0.8, y + 3.4, txt, ha="right" if at_left else "left", va="top", fontsize=PF.TEXT_PT, color=TRNA_C, fontweight="bold")
            else:
                ax.text(xm, y + 3.4, txt, ha="center", va="top", fontsize=PF.TEXT_PT, color=TRNA_C, fontweight="bold")

# ------------------------------------------------------------------------------------------------ key (free space right of panel d)
ORDER = [GMC.LSR[0], "conjugation", "defense / restriction-modification", "regulation", "other recombinase / transposase / IS", "replication / repair / nucleic-acid enzyme",
         "metal / stress / metabolism (host-benefit cargo)", "other annotated", "unknown", "flanking gene"]
KNAME = {GMC.LSR[0]: "LSR", "defense / restriction-modification": "defense", "other recombinase / transposase / IS": "recombinase / IS",
         "replication / repair / nucleic-acid enzyme": "replication / repair", "metal / stress / metabolism (host-benefit cargo)": "metal / stress", "flanking gene": "flanking gene"}
keys = [(KNAME.get(c, c), CLS_COL[c]) for c in ORDER if c in used_classes] + [("tRNA", TRNA_C), ("indel boundary", "dash")]
assert len(keys) <= 2 * KNCOL, keys
# column width = the wider of its two names plus a gutter
colws = [5.0 + max(twidth(l_, FSL) for n_, _ in keys[c::KNCOL] for l_ in n_.split("\n")) + 6.0 for c in range(KNCOL)]
colx = [KX0 + sum(colws[:c]) for c in range(KNCOL)]
for i, (n_, c_) in enumerate(keys):
    colw = colws[i % KNCOL]
    xx, yy = colx[i % KNCOL], KY + (i // KNCOL) * 3.9
    if n_ == "tRNA":
        ax.add_patch(Rectangle((xx + 1.5, yy - 1.8), 0.7, 3.6, fc=c_, ec="none"))
    elif c_ == "dash":
        ax.plot([xx + 1.85, xx + 1.85], [yy - 1.8, yy + 1.8], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt")
    else:
        ax.add_patch(Rectangle((xx, yy - 1.1), 3.6, 2.2, fc=c_, ec="black", lw=0.35))
    ax.text(xx + 5.0, yy, n_, fontsize=FSL, ha="left", va="center", linespacing=1.05)
    assert xx + 5.0 + max(twidth(l_, FSL) for l_ in n_.split("\n")) <= xx + colw + 0.5 and xx + colw <= W, (n_, colw)
# no scale bar (shuai 2026-12-09: "图里都去掉这些scale bar，不必要"): every band carries its length in kb; the one scale of the page is the
# column mm_per_kb of the source data (a row "scale (not drawn)" in the last panel's table)
assert KY + 3.9 + 1.8 <= H and colx[-1] + colws[-1] - 6.0 <= W
for pn in ("e",):
    SRC[pn].append(dict(pair="", feature="scale (not drawn)", label="one scale for all panels", label_drawn=0, mm_per_kb=round(SC * 1000, 4)))

PF.assert_text_sizes(fig)
fig.savefig(f"{D}/{NAME}.pdf")
subprocess.run(["pdftoppm", "-r", "600", "-png", "-singlefile", f"{D}/{NAME}.pdf", f"{D}/{NAME}"], check=True)
for pn, _ in PANELS:
    cols = list(dict.fromkeys(c for r in SRC[pn] for c in r))
    with open(f"{D}/{NAME}_source_data_{pn}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(SRC[pn])
print(f"page {W:.0f} x {H:.1f} mm; one scale {SC * 1000:.3f} mm/kb")
for pn, _ in PANELS:
    sp, r = SPEC[pn], SRC[pn]
    print(pn, sp["pid"], f"names {len(sp['names'])} (dropped {len(sp['dropped'])});", "bands:", "; ".join(f"{x['label']} [{x['text_placed']}]" for x in r if x["feature"].startswith("band")),
          f"; indel boundaries {sum(1 for x in r if x['feature'] == 'indel boundary')}")
if a.repo_copy:
    os.makedirs(a.repo_copy, exist_ok=True)
    for f in (f"{NAME}.pdf", f"{NAME}.png"):
        shutil.copy(f"{D}/{f}", f"{a.repo_copy}/{f}")
