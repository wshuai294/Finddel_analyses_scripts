#!/usr/bin/env python
"""Figure 5 (paper_final_v2): an LSR element shared by a CPR genome and a non-CPR organism marks the CPR's host. Four panels, ONE text size.
  a  the seven CPR / non-CPR pairs as a table; the last column "gene map" names the panel (b, c, d) that draws the element of the row.
  b  the 10 kb element R21093 (type I restriction-modification, GmrSD-like type IV restriction, XRE regulator) in a Yanofskybacteria genome
     (CPR) and an Acidimicrobiia contig.
  c  the 27.1 kb element of Microthrix parvicella (Actinomycetota) and a Saccharibacteria genome (CPR), the former panel d of
     bench/plot_fig_cpr_lsr_profile.py.
  d  the 90.6 kb element of an Uhrbacteria (CPR) genome (since 2026-12-10 the curated genome madison_191009a_CAIXDN01_H2) and a Myxococcota genome (genus JAFLCL01), pair L7 of the hand-over
     folder; it was panel c of the supplementary figure bench/plot_fig5_supp2_host_pair_gene_maps.py (same tables, same names, same
     band texts). Two alignment pieces, both + strand, in swapped order: neither track is flipped and the two grey bands cross.
History: until 2026-12-09 the figure had a ring or table a, gene maps b and c each joined to its table row by an elbow arrow, text of 5.4 to
6 pt. Shuai's request of 2026-12-09: larger text, ONE size, much less white space, the 90.6 kb element as panel d. The arrows replaced by
the column "gene map", the legacy ring mode (--panel-a ring, the pypdf merge, the ring geometry) and the links CSV are gone: the ring and the
arrows are in git at commit 9390688.
Text: every text is TEXT_PT = 7.0 pt; only the panel letters are 9 pt bold (asserted before saving: the set of font sizes of all Text objects
is exactly {7.0, 9.0}). Bold / italic / colour as before: header bold, band text bold, LSR name orange bold, tRNA name green bold, second
track-name line grey, genus / species italic. No two texts overlap and none leaves the page (asserted from the text boxes; the slanted
names are tested as rotated rectangles).
Panel a: the pairs with in_figure = yes in bench/fig5_pairs_indel_status.tsv (--indel-status; shuai 2026-12-06: only pairs with an indel
    signal), one row per pair, from the tables of bench/plot_cpr_host_pairs_ring.R (run for its tables only). Columns: CPR (the ggKbase group
    of the CPR sequence, bench/cpr_ggkbase_groups.tsv), non-CPR (lineage, written in every row), phylum (grey in earlier versions, now the
    ink of the table), identity (%), shared block (kb), habitat, gene map. A dagger marks a linear CPR contig (the only mark since 2026-12-09; earlier text here about "one junction tested" is the version before) (explained under
    the table; no mark = circular CPR genome). A diamond after the phylum = the experimentally known CPR / host table (--known-hosts, 33
    pairs from the literature) holds a host of that phylum: filled = for a CPR organism of the row's own class, open = only for another class.
    The row of a gene map is found by the names of its two tracks (CPR label, non-CPR label), never by a typed row number; its shared block
    length must equal the element length (asserted; d within 50 bp).
Gene maps b, c: upper track = the non-CPR organism, lower = the CPR genome, a grey band between the two element copies with its length and
    identity, slanted names over the upper track for the element genes of the classes in LABEL_CLASSES (every element gene with a name carries
    it; a name from a foldseek structure match has an asterisk), the tRNA the element sits next to in green with its name (once per panel).
    b and c share ONE scale (mm per kb, no bar drawn) and one row; flank FL_BC bp each side. Where two neighbouring names would touch (45 degrees, 7 pt:
    3.6 mm between anchors) they are spread sideways and joined to their gene by a thin leader line.
Gene map d: its OWN scale (no bar drawn; the 90.6 kb element over the page width, flank 4 kb). Names by priority (LSR always, then conjugation, defense,
    regulation, recombinase / IS, replication / repair, then other annotated), the name table HAND of the supplement script, a name that does
    not fit without making the name band taller than HMAX_D, or not within MAX_SHIFT of its gene, is dropped (label_drawn = 0 in the source data).
    Band texts: inside the band where they fit, else on white between the bands (as in the supplement).
ONE colour key (the classes of bench/cpr_gene_map_common.py that occur in b, c, d; the two recombinase classes first, as in the other gene maps) in a flowing
    line at the bottom. NO scale bars (shuai 2026-12-09; the band texts give the lengths): b and c share one scale, d has its own; the two
    scales (mm per kb, printed on the screen) are rows of fig5_lsr_host_source_data_key_and_scales.csv. Coordinates in the tables are 1-based closed; the R21093 tables use element-relative columns
    el_start / el_end, d the block-relative blk_start / blk_end. Little text by design: habitat, place, date, read counts and differences are in the
    source data and in the folder README.
Source data: <fig dir>/fig5_lsr_host_source_data_{a,a_blocks,a_sequences,a_known_hosts,b,c,d}.csv (one row per drawn feature; a has the column
    gene_map_panel), <fig dir>/source_data/ holds a copy of every table read (d: the L7 rows of tracks, genes, pieces).
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig5_lsr_host.py [--fig-dir DIR] [--sup DIR] [--r21093 DIR] [--supp2-data DIR]
       [--foldseek TSV] [--share DIR] [--rscript PATH] [--flank-bc BP] [--repo-copy DIR]   (writes fig5_lsr_host.pdf, .png at 600 dpi, the source data)
"""
import argparse
import csv
import math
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
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/fig5_lsr_host_2026-12-09_four_panels")
ap.add_argument("--sup", default=f"{HERE}/figures/paper_final_v2/fig5_lsr_host/source_data/Fig3_supp2_supp3_shared_lsr_elements")
ap.add_argument("--r21093", default=f"{F}/bench/figures/R21093_gene_map")
ap.add_argument("--supp2-data", default=f"{F}/bench/figures/fig5_L7_curated_gene_map_2026-12-10",
                help="panel d: tables of the supplement data step (tracks, genes, pieces; pair L7). Since 2026-12-10 the run with --only L7 --curated: the CPR track is the "
                     "curated genome madison_191009a_CAIXDN01_H2 (shuai: '在 H2 上重画 Figure 5c'); before: .../fig5_supp2_host_pair_gene_maps_2026-12-08 (the contig)")
ap.add_argument("--foldseek", default=f"{F}/shared_element_foldseek/2026-11-19/shared_element_foldseek.tsv")
ap.add_argument("--share", default=f"{F}/share/cpr_host_pairs_2026-11-27", help="panel a: the hand-over folder of the nine pairs")
ap.add_argument("--rscript", default="/home/shuaiw/miniconda3/envs/r_env/bin/Rscript", help="panel a is drawn from the tables of bench/plot_cpr_host_pairs_ring.R")
ap.add_argument("--indel-status", default=f"{HERE}/fig5_pairs_indel_status.tsv", help="panel a: indel evidence per pair and side, and which pairs are drawn")
ap.add_argument("--known-hosts", default=f"{F}/known_cpr_hosts/2026-11-21/manifest.tsv", help="panel a: the experimentally known CPR / host pairs (literature)")
ap.add_argument("--ggkbase", default=f"{HERE}/cpr_ggkbase_groups.tsv", help="the name of every CPR sequence of the pairs: its ggKbase group (shuai 2026-12-08)")
ap.add_argument("--flank-bc", type=int, default=3000, help="bp of flank shown each side in panels b and c")
ap.add_argument("--repo-copy", default="")
ap.add_argument("--contig-evidence", default=f"{HERE}/fig5_cpr_contig_indel_evidence.tsv",
                help="shuai 2026-12-10: indel evidence of the CPR side per CPR contig (yes / no), for the table with one row per contig")
ap.add_argument("--dnd-hits", default=f"{F}/dnd_screen/2026-12-12/dnd_gene_hits.tsv",
                help="shuai 2026-12-12: the Dnd genes of the 90.6 kb element are named from the Dnd profile screen (bench/dnd_screen.py), not from Pfam families")
ap.add_argument("--dnd-annot", default=f"{F}/batch/runs/2026-11-13_3323e5a/sludge_madison/madison_210120a_177_C/annot/sv_genes.tsv",
                help="the annotation of the 90.6 kb element (record findel_DEL_40): the product that names the phosphorothioation-associated methyltransferase")
ap.add_argument("--fold-names", default=f"{HERE}/fig5c_fold_names.tsv",
                help="shuai 2026-12-15: three genes of the 90.6 kb element without a Pfam family, named from homologues and the predicted structure (hand table, "
                     "one row per gene with its evidence; results in the folder its column 'results' names)")
ap.add_argument("--curated", default=f"{HERE}/fig5_curated_cpr_genomes.tsv",
                help="shuai 2026-12-10: the row of a pair whose CPR contig was curated into a genome names the curated genome in the table of the paper")
ap.add_argument("--no-table", action="store_true",
                help="shuai 2026-12-10: the table of the pairs is a table of the paper, not a panel. The figure holds the three gene maps (letters a, b, c), "
                     "the table is written beside it as Table_cpr_host_pairs.tsv / .md (one CPR contig per row, the column 'indel evidence') and "
                     "every sequence of the pairs as Table_supp_cpr_host_pair_sequences.tsv / .md")
a = ap.parse_args()
NAME = "fig5_lsr_host"
D = a.fig_dir
SD = f"{D}/source_data"
os.makedirs(SD, exist_ok=True)

NT = a.no_table
# internal panel name (b = R21093, 10 kb; c = the 27 kb element; d = the 90.6 kb element) -> the letter on the page. shuai 2026-12-12 ("调换a b顺序"): the
# 27 kb element stands first, R21093 second; the internal names stay
LET = {"c": "a", "b": "b", "d": "c"} if NT else {"c": "b", "b": "c", "d": "d"}
TEXT_PT = 7.0                                          # THE text size of the figure (pt); only the panel letters differ
LETTER_PT = 9.0
# Font of the paper figures (shuai 2026-12-09: one text size, 7 pt, and one font family in all main figures): Arial, as Figure 2. matplotlib does not
# always index the system's Arial, so its files are added by hand (as bench/plot_rice_sacchari_indels.py does); without them the script stops, it does
# not fall back to another family.
import glob  # noqa: E402
import matplotlib.font_manager as fm  # noqa: E402
ARIAL = sorted(glob.glob("/usr/share/fonts/truetype/msttcorefonts/Arial*.ttf"))
assert ARIAL, "Arial not found under /usr/share/fonts/truetype/msttcorefonts"
for f_ in ARIAL:
    fm.fontManager.addfont(f_)
plt.rcParams.update({"font.family": "Arial", "font.size": TEXT_PT, "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, TRNA_C = "#222222", "#666666", "#117733"
LSR_ORANGE = GMC.LSR[1]
W = 183.0                                              # page width, mm
LX = 0.5                                               # left edge of the panel letters and of the track names
FL_BC = a.flank_bc                                     # bp of flank shown each side, panels b and c
FL_D = 4000                                            # panel d
GH = 1.3                                               # half height of a gene arrow, mm
HT = TEXT_PT * 0.3528                                  # text height (mm): the point size
C45 = math.sqrt(0.5)
SPREAD_GAP = 3.6                                       # mm between the anchors of slanted names (45 degrees, 7 pt: text 2.5 mm high / sin 45)
# Angle of the slanted gene names (degrees). a, b: 45. c (internal d): 60 (shuai 2026-12-15, on the map with 42 names: "从图上似乎很难看出哪个是哪个").
# Mechanism: a name at 45 degrees takes SPREAD_GAP = 3.6 mm of the track, 42 names take 151 mm = the whole element (152.8 mm), so a name could not
# stand over its gene (median distance 7.0 mm, largest 17.2 mm, 27 of 42 beyond 5 mm). At 60 degrees a name takes 2.94 mm (text height / sin 60).
ANG_BC, ANG_D = 45.0, 60.0


def name_gap(ang):
    return SPREAD_GAP * math.sin(math.radians(45.0)) / math.sin(math.radians(ang))
RISE = 2.2                                             # baseline of the slanted names above the top of the gene arrows (room for the leaders), mm
GAP_BC, GAP_D = 9.5, 13.5                              # distance between the two tracks, mm (b, c: the band text of b has two lines; d: two crossing bands)
HMAX_D = 30.0                                          # tallest name band of panel d (names that would make it taller are dropped), mm
MAX_SHIFT_D = (22.0, 22.0, 22.0)                          # largest sideways move of a name of panel d (priority level 0, 1, 2), mm
MAX_SHIFT_BC = 14.0                                    # b, c: every name is drawn
ROW_P = 4.6                                            # table row pitch, mm

# Facts of the samples that are in no table (source: the SRA run pages / BioProjects; docs/DATASETS.md): habitat, place, year.
DATASET = {"sludge_1": dict(run="SRR24881069", project="PRJNA981667", lines=("anammox granular sludge", "Chongqing, China, 2022")),
           "bnr_1": dict(run="SRR30545106", project="PRJNA1156690", lines=("biological nutrient removal", "pilot plant, Virginia, USA, 2024")),
           # the 27 kb element: two time points of one plant (docs/DATASETS.md, sludge_madison: "Madison WWTP activated sludge RS_2020-07-02_SampleA", "RS_2019-10-09_SampleA")
           "madison_200702a": dict(run="SRR26424693", project="", lines=("activated sludge", "Madison, USA, 2020-07")),
           "madison_191009a": dict(run="SRR26424858", project="", lines=("activated sludge", "Madison, USA, 2019-10"))}
# The class colours of this figure are those of the other gene maps (bench/cpr_gene_map_common.py), the class "other recombinase / IS" (#E69F00) apart
# from the LSR (#D55E00), and the key names both (shuai 2026-12-12, late: "这个图还是跟其他看齐，改一下 other recombinase/IS的颜色吧，即和LSR颜色不同";
# for a few hours of that day the class had the colour of the LSR and the key entry "recombinase").
REC = "other recombinase / transposase / IS"
CCOL = GMC.CCOL
assert REC in CCOL and CCOL[REC] != GMC.LSR[1]
DEF = ("defense / restriction-modification", CCOL["defense / restriction-modification"])
CLS_A = {"LSR": GMC.LSR, "relaxase": ("conjugation", CCOL["conjugation"]), "MTase": DEF, "REase": DEF, "defence": DEF,
         "HTH": ("regulation", CCOL["regulation"])}        # genes.tsv class -> class of the gene-map palette (as the old panel d)
CLS_B = {"LSR": GMC.LSR, "R-M": DEF, "type IV": DEF, "regulator": ("regulation", CCOL["regulation"]), "hypothetical": GMC.HYP, "host": GMC.HOST}
NAME_A = {"glycosyltransferase GT4": "glycosyltransferase", "Shedu (SduA)": "Shedu", "N6/N4 MTase": "N6 / N4 MTase"}   # shorter forms of the table labels
NAME_B = {"restriction endonuclease": "REase"}
# shuai 2026-12-12 ("sacchari 加上 sp1"): the Saccharibacteria genome of the 27 kb element is species 1 of the two that carry it (DAISWL01; species 2,
# CAZWBG01, is panel a of Figure 5 supplement 2, written "Saccharibacteria (sp. 2)" there). Only the name drawn at the track; the tables keep the group.
CPR_NAME_SUFFIX = {"madison_191009a_106_C": " (sp. 1)"}
LABEL_CLASSES = (GMC.LSR[0], "conjugation", DEF[0], GMC.OTHER[0], "regulation")   # element genes of these classes get their name in panels b, c
NAMES_B = ["REase", "HsdS / HsdM", "HsdR", "GmrSD-like", "XRE regulator", "LSR"]                     # every name drawn in the earlier figure (asserted)
NAMES_C = ["Shedu", "HTH", "radical SAM", "Zn protease*", "ABC ATPase", "DUF87 ATPase", "relaxase", "N6/N4 MTase", "ArdA", "GT4", "HTH",
           "M78 peptidase", "LSR"]
# Short names of the figure (shuai 2026-12-09: "plan the gene names so they save space"): the name DRAWN only; the source data keep the full name
# in the column label and the drawn one in label_figure. YR = tyrosine recombinase (two genes of panel d, same priority as the LSR); GT4 = glycosyl
# transferase family 4; MopE = copper-binding MopE; PheRS = the tRNA synthetase of panel d (Pfam tRNA-synt_2d, phenylalanyl-tRNA synthetase
# class); REC domain = response regulator receiver domain. No drawn name is longer than MAX_NAME characters.
FIGN = {"tyrosine recombinase": "YR", "Zn metalloprotease*": "Zn protease*", "glycosyltransferase": "GT4", "N6 / N4 MTase": "N6/N4 MTase", "Cu-binding MopE": "MopE",
        "sigma-54 activator": "\u03c354 activator", "tRNA synthetase": "PheRS", "response regulator": "REC domain"}
MAX_NAME = 13
KCLS = {GMC.HYP[0]: "unknown", GMC.HOST[0]: "flanking gene", GMC.OTHER[0]: "other annotated"}   # class names of the key
CLS_COL = {GMC.LSR[0]: GMC.LSR[1], "other annotated": GMC.OTHER[1], "unknown": GMC.HYP[1], "flanking gene": GMC.HOST[1], **CCOL}


def tsv(path, delim="\t"):
    return list(csv.DictReader(open(path), delimiter=delim))


def copy_in(p):
    shutil.copy(p, f"{SD}/{os.path.basename(p)}")


def write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)


# ------------------------------------------------------------------------------------------------ read the tables
for f in ("tracks.tsv", "genes.tsv", "trna.tsv", "element_identity.tsv"):
    copy_in(f"{a.sup}/{f}")
# TA / GA / NA / IA (and CLS_A, NAME_A, spec_27kb): the 27 kb element; "a" is its panel letter in the tables of the earlier figure (CLS_B, NAME_B, spec_r21093: R21093)
# The CPR names of the figure (shuai 2026-12-08): the ggKbase group of each CPR sequence. Since 2026-12-18 (shuai: the ggKbase group is the
# CPR lineage name of every figure and result) the names are read through bench/cpr_names.py, the one reader of the two tables shuai gave:
# the release table (the 219 circular CPR genomes) and the pair table --ggkbase (the pairs' linkage and their 8 linear contigs); the reader
# asserts that the sequences in both agree.
assert os.path.samefile(a.ggkbase, cpr_names.PAIR_TABLE), "bench/cpr_names.py reads another pair table"
copy_in(a.ggkbase)
copy_in(cpr_names.RELEASE_TABLE)
GROUP_SEQ = {s_: cpr_names.fine(s_) for s_ in cpr_names.load()}      # Figure 5 keeps the finer names of the pair table (shuai 2026-12-18), not the broad group
# a curated genome has the group of the contig it was curated from (bench/fig5_curated_cpr_genomes.tsv; panel d is drawn on it, and the table names it)
copy_in(a.curated)
CUR = {c["pair_id"]: c for c in tsv(a.curated)}
for c in CUR.values():
    assert c["curated_sequence"] not in GROUP_SEQ
    GROUP_SEQ[c["curated_sequence"]] = GROUP_SEQ[c["contig"]]
GROUP_PAIR = {}
for r in tsv(a.ggkbase):
    GROUP_PAIR.setdefault(r["linkage"], {})[r["CPR_sequences"]] = r["ggkbase_group"]
TA = [r for r in tsv(f"{a.sup}/tracks.tsv") if r["panel"] == "a"]
GA = [r for r in tsv(f"{a.sup}/genes.tsv") if r["panel"] == "a"]
NA = [r for r in tsv(f"{a.sup}/trna.tsv") if r["panel"] == "a"]
IA = [r for r in tsv(f"{a.sup}/element_identity.tsv") if r["panel"] == "a"]
FSD = {}
if os.path.exists(a.foldseek):
    copy_in(a.foldseek)
    for r in tsv(a.foldseek):
        FSD[(r["genome_id"], int(r["start"]), int(r["end"]))] = r
else:
    print(f"WARNING: {a.foldseek} not found: genes named by a structure match stay unnamed")
for f in ("genes", "tracks", "identity"):
    copy_in(f"{a.r21093}/R21093_gene_map_{f}.csv")
GB = tsv(f"{a.r21093}/R21093_gene_map_genes.csv", ",")
TB = {r["track"]: r for r in tsv(f"{a.r21093}/R21093_gene_map_tracks.csv", ",")}
IB = {r["metric"]: r["value"] for r in tsv(f"{a.r21093}/R21093_gene_map_identity.csv", ",")}
assert len(TA) == 2
# panel d: the L7 rows of the three tables of the supplement data step
L7 = {}
for f in ("tracks", "genes", "pieces"):
    rows = [r for r in tsv(f"{a.supp2_data}/{f}.csv", ",") if r["pair"] == "L7"]
    L7[f] = rows
    write_csv(f"{SD}/fig5_supp2_L7_{f}.csv", rows)


def a_class(r, named):
    if r["inside_element"] != "yes":
        return GMC.HOST
    if r["class"] in CLS_A:
        return CLS_A[r["class"]]
    pf = r["pfam_families"].lower()
    for n, rx in GMC.FALLBACK:
        if pf and re.search(rx, pf):
            return n, CCOL[n]
    return GMC.OTHER if (pf or named) else GMC.HYP


# ------------------------------------------------------------------------------------------------ the gene-map specs
def spec_27kb():
    ida = [r for r in IA if r["other"] == TA[1]["genome_id"]][0]
    tr = []
    for j, t in enumerate(TA):
        g = t["genome_id"]
        e0, e1 = int(t["element_start_in_window"]), int(t["element_end_in_window"])
        assert e1 - e0 + 1 == int(t["element_bp"])
        genes = []
        for r in GA:
            if r["genome_id"] != g:
                continue
            s, e = int(r["start"]), int(r["end"])
            fs = FSD.get((g, s, e))
            fsn = fs["short_name"] if fs is not None else ""
            cl, col = a_class(r, bool(r["label"]) or bool(fsn))
            name = NAME_A.get(r["label"], r["label"]) if r["label"] else (fsn + "*" if fsn else "")
            genes.append(dict(start=s, end=e, strand=r["strand"], cls=cl, color=col, label=name, element=r["inside_element"] == "yes", kind="CDS",
                              source="genes.tsv" + (" + foldseek" if (not r["label"] and fsn) else "")))
        trn = [dict(start=int(r["start"]), end=int(r["end"]), strand=r["strand"], label=r["trna"]) for r in NA if r["genome_id"] == g]
        m = re.match(r"junction-spanning reads, left / right: (\d+) / (\d+)", t["read_evidence"])
        assert m, t["read_evidence"]
        if t["species"] and t["phylum"] != "Patescibacteriota":
            lines = [[(t["species"], "italic")], [(t["phylum"], "grey")]]
        else:
            lines = [[(GROUP_SEQ[g] + CPR_NAME_SUFFIX.get(g, ""), "normal")], [("CPR", "grey")]]
        ds = DATASET[t["sample"]]
        tr.append(dict(genome=g, sample=t["sample"], organism=t["species"] or t["genus"], e0=e0, ebp=int(t["element_bp"]), genes=genes, trnas=trn,
                       lines=lines,
                       reads=dict(junction_left=int(m.group(1)), junction_right=int(m.group(2))), dataset=f"{ds['lines'][0]}, {ds['lines'][1]} ({ds['run']})"))
    idt = f"{float(ida['identity_percent']):.2f}"
    band = f"{int(ida['aligned_columns']) / 1000:.1f} kb, {idt} % identical"
    ident = dict(identity_percent=ida["identity_percent"], differences=ida["differences"], aligned_columns=ida["aligned_columns"])
    pair = (TA[1]["genus"], TA[0]["species"])                          # (CPR label, non-CPR label) of this element's pair in the table
    return dict(tr=tr, band=band, ident=ident, pair=pair, trna_source="trna.tsv")


def spec_r21093():
    tr = []
    for key, up in (("partner", True), ("cpr_a2", False)):
        t = TB[key]
        ebp = int(t["element_length"])
        genes, trn = [], []
        for r in GB:
            if r["track"] != key:
                continue
            s, e = int(r["el_start"]), int(r["el_end"])
            if r["feature"] == "tRNA":
                trn.append(dict(start=s, end=e, strand=r["strand"], label=r["label"]))
                continue
            cl, col = CLS_B[r["class"]]
            genes.append(dict(start=s, end=e, strand=r["strand"], cls=cl, color=col, label=NAME_B.get(r["label"], r["label"]) if r["kind"] == "element" else "", element=r["kind"] == "element",
                              kind="CDS", source="R21093_gene_map_genes.csv"))
        ds = DATASET[t["sample"]]
        lin = dict(x.split("__") for x in t["gtdb_lineage"].split(";"))
        if up:
            lines = [[(lin["g"], "italic")], [(lin["p"], "grey")]]
            rd = dict(junction_left=int(t["reads_junction_J1"]), junction_right=int(t["reads_junction_J2"]), through_copy=int(t["reads_through_copy"]),
                      empty_site=int(t["reads_empty_site"]))
        else:
            lines = [[(GROUP_SEQ[t["genome"]], "normal")], [("CPR", "grey")]]
            rd = dict(insertion_allele_reads=int(t["reads_with_element"]), empty_site=int(t["reads_empty_site"]))
        tr.append(dict(genome=t["genome"], sample=t["sample"], organism=t["organism"], e0=1, ebp=ebp, genes=genes, trnas=trn, lines=lines, reads=rd,
                       dataset=f"{ds['lines'][0]}, {ds['lines'][1]} ({ds['run']}, {ds['project']})"))
    idt = f"{float(IB['identity_pct']):.2f}".rstrip("0").rstrip(".")
    band = f"{int(IB['aligned_columns']) / 1000:.1f} kb, {idt} % identical"   # aligned columns; the copies are 10,023 and 10,020 bp
    ident = dict(identity_percent=IB["identity_pct"], differences=IB["differences"], aligned_columns=IB["aligned_columns"], matches=IB["matches"], differences_fixed=IB["differences_fixed"])
    lin_of = {k: dict(x.split("__") for x in TB[k]["gtdb_lineage"].split(";")) for k in ("partner", "cpr_a2")}
    pair = (lin_of["cpr_a2"]["f"], lin_of["partner"]["g"])
    return dict(tr=tr, band=band, ident=ident, pair=pair, trna_source="R21093_gene_map_genes.csv")


# panel d: names exactly as the supplement writes them (its HAND table: Pfam family -> name, class)
DEFN, CONJ = "defense / restriction-modification", "conjugation"
HAND = {"SduA_N": ("Shedu", DEFN), "N6_N4_Mtase": ("N6 / N4 MTase", DEFN), "SAVED": ("SAVED", DEFN), "bacHORMA_1": ("HORMA", DEFN), "SMODS": ("SMODS", None),
        "DndB": ("DGQHR domain", "other annotated"), "Replic_Relax": ("relaxase", CONJ), "TrwB_AAD_bind": ("TrwB", None),
        "Fer4_12": ("radical SAM", None), "Radical_SAM": ("radical SAM", None), "ABC_tran": ("ABC ATPase", None), "ABC2_membrane_2": ("ABC permease", None),
        "DUF87": ("DUF87 ATPase", None), "Glyco_transf_4": ("glycosyltransferase", None), "Peptidase_M78": ("M78 peptidase", None),
        "Phage_integrase": ("tyrosine recombinase", None), "Phage_int_SAM_1": ("tyrosine recombinase", None), "Sigma54_activat": ("sigma-54 activator", None),
        "Sigma70_r4": ("sigma-70", None), "Sigma70_r4_2": ("sigma-70", None), "UvrD-helicase": ("UvrD helicase", None), "HATPase_c_3": ("HATPase", None),
        "ParBc": ("ParB", None), "AAA_31": ("ParA", None), "TetR_N": ("TetR", None), "MarR_2": ("MarR", None), "SHOCT_2": ("SHOCT", None), "FAD_binding_4": ("FAD-binding", None),
        "AAA": ("AAA ATPase", None), "TPR_16": ("TPR", None), "Patatin": ("patatin", None),
        "tRNA-synt_2d": ("tRNA synthetase", None), "Endonuclease_NS": ("endonuclease", None), "Response_reg": ("response regulator", None)}
# The Dnd genes of panel d (shuai 2026-12-12: "改下c的基因注释。dnd那里，还有PT MTase"). Mechanism of the wrong names: a Pfam family is not a Dnd gene. The family
# DndB (PF14072, the DGQHR domain) is in the 300 aa DndB of the operon AND in the 664 aa DGQHR domain protein before it, which was drawn as a second
# DndB; DndA / DndC / DndD were named from the general families Aminotran_5 / PAPS_reduct / AAA_23; and the methyltransferase behind the operon has no
# Pfam family, so it had no name. Now: Dnd names = the hits of the Dnd profile screen on this element (--dnd-hits, record DND_RECORD, score >=
# DND_MIN_SCORE: the rule of the Dnd gene map, bench/dnd_gene_maps_data.py), "PT MTase" = the product DND_MT of the element's annotation (--dnd-annot);
# the Pfam family DndB alone is written "DGQHR domain" (class: other annotated). A gene is matched by strand and 3' end (block coordinates of the
# upper track = coordinates of the record); the gene of the CPR track that the aligned piece puts at the same place gets the same name and class.
DND_RECORD, DND_SV, DND_MIN_SCORE = "madison_210120a_177_C|findel_DEL_40", "findel_DEL_40", 100.0
DND_BLOCK_START = "madison_210120a_177_C:4528605"      # first base of the record findel_DEL_40 (4,528,605-4,619,227) = first base of the shared block
DND_MT = "DNA phosphorothioation-associated putative methyltransferase"
DND_END_TOL = 10                                       # bp between the 3' ends of the two copies of a gene (the pieces hold a few 1-bp indels)
PRIORITY = {GMC.LSR[0], "conjugation", "defense / restriction-modification", "regulation", "other recombinase / transposase / IS",
            "replication / repair / nucleic-acid enzyme", "metal / stress / metabolism (host-benefit cargo)"}


def tidy(lbl):
    return lbl if len(lbl) <= 24 else lbl[:23] + "."


def spec_d():
    tr = {x["track"]: x for x in L7["tracks"]}
    up, lo = tr["upper"], tr["lower"]
    ge = L7["genes"]
    for g_ in ge:
        g_["pfam_label"], g_["class_from_pfam_rule"] = g_["label"], g_["class"]
        if g_["feature"] != "CDS" or g_["inside_block"] != "yes" or g_["class"] == GMC.LSR[0] or not g_["label"]:
            continue
        nm_, cl_ = HAND.get(g_["label"], (None, None))
        if nm_ is None:
            nm_ = "HTH" if re.fullmatch(r"HTH_\d+", g_["label"]) else g_["label"].replace("_", " ")
        g_["label"], g_["class"] = nm_, cl_ or g_["class"]
        g_["name_source"] = "Pfam family"
    pcs = L7["pieces"]
    assert up["block_contig"].split("-")[0] == DND_BLOCK_START, up["block_contig"]      # block coordinate of the upper track = coordinate of the record
    end3 = lambda s_, e_, st_: int(e_) if st_ == "+" else int(s_)     # noqa: E731
    dnd = {}
    copy_in(a.dnd_hits)
    for h in tsv(a.dnd_hits):
        if h["record_uid"] == DND_RECORD and h["class"] == "in_element" and float(h["score"]) >= DND_MIN_SCORE:
            dnd[(h["strand"], end3(h["start"], h["end"], h["strand"]))] = (h["gene"], f"Dnd profile screen: {h['gene']}, score {h['score']}, profile coverage {h['profile_cov']}")
    assert sorted(v[0] for v in dnd.values()) == ["DndA", "DndB", "DndC", "DndD", "DndE"], dnd
    mt = [r for r in tsv(a.dnd_annot) if r["sv_id"] == DND_SV and r["product"] == DND_MT]
    assert len(mt) == 1, len(mt)
    dnd[(mt[0]["strand"], end3(mt[0]["start"], mt[0]["end"], mt[0]["strand"]))] = ("PT MTase", f"annotation product: {DND_MT}")
    cds = {k: [g_ for g_ in ge if g_["track"] == k and g_["feature"] == "CDS" and g_["inside_block"] == "yes"] for k in ("upper", "lower")}
    for (st_, e3), (nm_, why) in sorted(dnd.items(), key=lambda kv: kv[0][1]):
        u_ = [g_ for g_ in cds["upper"] if g_["strand"] == st_ and end3(g_["blk_start"], g_["blk_end"], st_) == e3]
        assert len(u_) == 1, (nm_, st_, e3, len(u_))
        pc = [p_ for p_ in pcs if int(p_["host_blk_start"]) <= int(u_[0]["blk_start"]) and int(u_[0]["blk_end"]) <= int(p_["host_blk_end"])]
        assert len(pc) == 1, (nm_, len(pc))
        off = int(pc[0]["host_blk_start"]) - int(pc[0]["cpr_blk_start"])
        l_ = [g_ for g_ in cds["lower"] if g_["strand"] == st_ and abs(end3(g_["blk_start"], g_["blk_end"], st_) - (e3 - off)) <= DND_END_TOL]
        assert len(l_) == 1, (nm_, st_, e3 - off, len(l_))
        u_[0].update(label=nm_, name_source=why)
        l_[0].update(label=nm_, name_source=f"the gene at the same place of the aligned piece as {nm_} of the non-CPR track ({why})")
        u_[0]["class"] = l_[0]["class"] = DEFN
    for k in ("upper", "lower"):
        got = sorted(g_["label"] for g_ in cds[k] if g_["label"].startswith("Dnd") or g_["label"] == "PT MTase")
        assert got == ["DndA", "DndB", "DndC", "DndD", "DndE", "PT MTase"], (k, got)
    # Three genes beside the dnd cluster that Pfam 36 (--cut_ga) leaves without a family (shuai 2026-12-15: "检查这三个白色的", then "按这些结果改 Figure 5c").
    # Their names come from --fold-names: remote homologues (hhblits UniRef30, diamond UniRef50), the record's annotation, and foldseek on a ColabFold
    # model; a name that rests on the structure match carries the asterisk of the legend. A gene is found as the Dnd genes are (strand and 3' end, the
    # CPR gene at the same place of the aligned piece). One gene model changes: pyrodigal (meta, on the window) called 90 aa at 59,418-59,690 on the
    # non-CPR track, the 3' part of the 187 aa ORF 59,127-59,690 that the record's annotation holds, that the homologues cover from residue 1 and that
    # pyrodigal itself called on the CPR track; the non-CPR gene is drawn with the 5' end of the annotation (column model_start5).
    copy_in(a.fold_names)
    assert up["strand_vs_CPR_block"] == "+", up["strand_vs_CPR_block"]      # a 5' end moves in block, window and contig coordinates alike
    glen = lambda g_: int(g_["blk_end"]) - int(g_["blk_start"]) + 1     # noqa: E731
    for r_ in tsv(a.fold_names):
        assert r_["record"] == DND_RECORD and r_["cls"] in CLS_COL, r_
        st_, e3, nm_ = r_["strand"], int(r_["end3"]), r_["name"]
        u_ = [g_ for g_ in cds["upper"] if g_["strand"] == st_ and end3(g_["blk_start"], g_["blk_end"], st_) == e3]
        assert len(u_) == 1 and not u_[0]["label"], (nm_, len(u_))
        pc = [p_ for p_ in pcs if int(p_["host_blk_start"]) <= int(u_[0]["blk_start"]) and int(u_[0]["blk_end"]) <= int(p_["host_blk_end"])]
        assert len(pc) == 1, (nm_, len(pc))
        off = int(pc[0]["host_blk_start"]) - int(pc[0]["cpr_blk_start"])
        l_ = [g_ for g_ in cds["lower"] if g_["strand"] == st_ and abs(end3(g_["blk_start"], g_["blk_end"], st_) - (e3 - off)) <= DND_END_TOL]
        assert len(l_) == 1 and not l_[0]["label"], (nm_, len(l_))
        why = r_["evidence"]
        if r_["model_start5"]:
            n_ = abs(e3 - int(r_["model_start5"])) + 1
            d_ = n_ - glen(u_[0])
            assert n_ % 3 == 0 and d_ > 0 and glen(l_[0]) == n_, (nm_, n_, glen(u_[0]), glen(l_[0]))     # the CPR track holds the long ORF already
            was = f"{u_[0]['contig_start']}-{u_[0]['contig_end']}, {u_[0]['aa']} aa"
            for c_ in ("contig", "win", "blk"):
                k_ = f"{c_}_start" if st_ == "+" else f"{c_}_end"
                u_[0][k_] = str(int(u_[0][k_]) + (-d_ if st_ == "+" else d_))
            u_[0]["basis"] = f"gene model of the record's annotation (5' end {r_['model_start5']} of the record); pyrodigal: {was}"
            why += f"; gene model: the ORF of the record's annotation, {n_ // 3 - 1} aa (pyrodigal on this track: {was})"
            u_[0]["aa"] = str(n_ // 3 - 1)
        assert u_[0]["aa"] == l_[0]["aa"] == r_["aa"], (nm_, u_[0]["aa"], l_[0]["aa"])
        u_[0].update(label=nm_, name_source=why)
        l_[0].update(label=nm_, name_source=f"the gene at the same place of the aligned piece as {nm_} of the non-CPR track ({why})")
        u_[0]["class"] = l_[0]["class"] = r_["cls"]
    gen = {k: [g for g in ge if g["track"] == k and g["drawn"] == "1"] for k in ("upper", "lower")}
    assert len(pcs) == 2 and all(p["strand"] == "+" for p in pcs)
    assert [(p["cpr_blk_start"], p["cpr_blk_end"], p["host_blk_start"], p["host_blk_end"]) for p in pcs] == [("1", "63235", "27389", "90627"), ("63232", "90627", "1", "27397")]
    return dict(up=up, lo=lo, gen=gen, pcs=pcs, blen=max(int(up["block_length"]), int(lo["block_length"])), pair=(lo["genus"], up["species"] or up["genus"]))


SB, SCC, SDD = spec_r21093(), spec_27kb(), spec_d()
SB["pn"], SCC["pn"] = "b", "c"
SP = [SCC, SB]                                         # left to right on the page (shuai 2026-12-12: the 27 kb element first)

# ------------------------------------------------------------------------------------------------ the page: provisional height, 1 data unit = 1 mm
H_PROV = 220.0
fig = plt.figure(figsize=(W / 25.4, H_PROV / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H_PROV, 0)
ax.axis("off")
REND = fig.canvas.get_renderer()
MM = 25.4 / fig.dpi                                     # mm per pixel
TXT = []                                                # every text drawn: (Text, kind) for the final overlap test


def put(x, y, s, size=TEXT_PT, **kw):
    t = ax.text(x, y, s, fontsize=size, **kw)
    TXT.append(t)
    return t


def twidth(s, fs=TEXT_PT, **kw):
    t = ax.text(0, 0, s, fontsize=fs, **kw)
    w = t.get_window_extent(REND)
    t.remove()
    return (w.x1 - w.x0) * MM


def runs(x, y, line):
    for s, st in line:
        kw = dict(fontstyle="italic" if st == "italic" else "normal", color=MUTED if st == "grey" else INK)
        put(x, y, s, ha="left", va="center", **kw)
        x += twidth(s, **kw)


def line_w(line):
    return sum(twidth(s_, fontstyle="italic" if st_ == "italic" else "normal") for s_, st_ in line)


def arrow(x0, x1, y, strand, color):
    hl = min(1.1, 0.6 * (x1 - x0))
    pts = ([(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if strand == "+" else
           [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)])
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec="black", lw=0.35, zorder=3))


# ------------------------------------------------------------------------------------------------ panel a: the table
TOP = 0.8
copy_in(a.indel_status)
subprocess.run([a.rscript, f"{HERE}/plot_cpr_host_pairs_ring.R", "--share", a.share, "--out", f"{D}/ring_panel"], check=True, stdout=subprocess.DEVNULL)
RING = f"{D}/ring_panel"
RIB_ALL = tsv(f"{RING}/cpr_host_pairs_ring_source_data.csv", ",")
STATUS = {r["pair_id"]: r for r in tsv(a.indel_status)}
assert set(STATUS) == {r["pair_id"] for r in RIB_ALL}, sorted(STATUS)
for r in RIB_ALL:
    st = STATUS[r["pair_id"]]
    assert st["in_figure"] in ("yes", "no") and st["indel_signal"] in ("yes", "partial", "no") and not (st["in_figure"] == "no" and st["indel_signal"] == "yes"), st
    r.update(indel_cpr_side=st["cpr_side"], indel_cpr_side_evidence=st["cpr_side_evidence"], indel_nonCPR_side=st["nonCPR_side"],
             indel_nonCPR_side_evidence=st["nonCPR_side_evidence"], indel_signal=st["indel_signal"], in_figure=st["in_figure"], figure_note=st["note"],
             indel_evidence=st.get("indel_evidence", ""))
# the CPR name of a row = the ggKbase group of the CPR sequence of its most identical block
BLK_ = tsv(f"{RING}/cpr_host_pairs_ring_source_data_blocks.csv", ",")
for r in RIB_ALL:
    ids = sorted(r["cpr_sequence_ids"].split(","))
    assert ids == sorted(GROUP_PAIR[r["pair_id"]]), (r["pair_id"], ids, sorted(GROUP_PAIR[r["pair_id"]]))
    best = max((b for b in BLK_ if b["pair_id"] == r["pair_id"]), key=lambda b: float(b["identity"]))
    assert abs(float(best["identity"]) - float(r["max_identity"])) < 1e-9, r["pair_id"]
    r.update(cpr_ggkbase_group=GROUP_SEQ[best["cpr_sequence"]], cpr_ggkbase_group_sequence=best["cpr_sequence"],
             cpr_ggkbase_groups_all=" | ".join(f"{i}: {GROUP_SEQ[i]}" for i in ids))
# footnote mark after the CPR name: ONLY whether the CPR sequence of the row (cpr_ggkbase_group_sequence) is circular (shuai 2026-12-09: "只标注是否circular").
# dagger = linear contig, no mark = circular genome, from the type in the sequences table. Until that day two marks told the linear rows apart (dagger = CPR
# contig with one junction tested, double dagger = CPR genome in two contigs, pair L7); the evidence tier stays a column of the source data (evidence_tier).
SEQ_ALL = tsv(f"{RING}/cpr_host_pairs_ring_source_data_sequences.csv", ",")
SEQ_TYPE = {r["sequence_id"]: r["type"] for r in SEQ_ALL if r["side"] == "CPR"}
for r in RIB_ALL:
    r["cpr_sequence_type"] = SEQ_TYPE[r["cpr_ggkbase_group_sequence"]]
    assert r["cpr_sequence_type"] in ("linear_contig", "circular_genome"), (r["pair_id"], r["cpr_sequence_type"])
    r["footnote_mark"] = "\u2020" if r["cpr_sequence_type"] == "linear_contig" else ""
RIB = [r for r in RIB_ALL if r["in_figure"] == "yes"]
for r in RIB:
    assert (r["footnote_mark"] == "") == (r["cpr_sequence_type"] == "circular_genome"), (r["pair_id"], r["cpr_sequence_type"], r["footnote_mark"])
    assert (r["footnote_mark"] == "") or r["cpr_sequence_type"] == "linear_contig", r["pair_id"]
# the row of each gene map: by the names of its two tracks (never a typed row number)
GM = {}
for pn, sp in (("b", SB), ("c", SCC), ("d", SDD)):
    row = [r for r in RIB if (r["cpr_arc_label"], r["nonCPR_arc_label"]) == sp["pair"]]
    assert len(row) == 1, (pn, sp["pair"], len(row))
    row = row[0]
    elen = max(int(t["ebp"]) for t in sp["tr"]) if pn in "bc" else sp["blen"]
    assert abs(int(row["max_block_length"]) - elen) <= (10 if pn in "bc" else 50), (pn, row["max_block_length"], elen)
    GM[row["pair_id"]] = pn
    sp["row"] = row
assert sorted(GM.values()) == ["b", "c", "d"]
RIB_ALL_BY = {r["pair_id"]: r for r in RIB_ALL}
for r in RIB_ALL:                                                      # RIB holds the same dicts: the letter as it stands on the page
    r["gene_map_panel"] = LET.get(GM.get(r["pair_id"], ""), "")
copy_in(a.known_hosts)
HOST_PHYLUM = {"Actinomycetota": "Actinomycetota", "Pseudomonadota": "Pseudomonadota", "Euryarchaeota (Halobacteriota)": "Halobacteriota",
               "Ciliophora (Eukaryota)": "Ciliophora"}
KNOWN, KH = {}, {}
for r in tsv(a.known_hosts):
    KH.setdefault(r["pair_id"], {})[r["role"]] = r
for pid, d in sorted(KH.items()):
    cls, phy = d["cpr"]["cpr_class_or_host_phylum"].split(" (")[0], HOST_PHYLUM[d["host"]["cpr_class_or_host_phylum"]]
    KNOWN.setdefault((cls, phy), []).append(d)
KNOWN_GENERA = {d["host"]["organism"].split()[0] for d in KH.values()}


def draw_table(ytop, draw=True):
    """The table with its footnotes from y = ytop; returns the y of the bottom of the last footnote line. draw=False (--no-table): nothing is drawn,
    the marks of the known hosts are still worked out and written (KNOWN_ROWS)."""
    global KNOWN_ROWS
    tput, tplot, tpatch = (put, ax.plot, ax.add_patch) if draw else ((lambda *x_, **k_: None),) * 3
    COLS = ("CPR", "non-CPR", "phylum", "identity (%)", "shared block (kb)", "habitat", "gene map")
    PAD = 1.0
    MARK_TEXT = {"\u2020": "linear CPR contig"}
    it = lambda r, side: "italic" if r[f"{side}_arc_italic"] == "TRUE" else "normal"   # noqa: E731
    ident = lambda r: f"{float(r['max_identity']) * 100:.2f}"                          # noqa: E731
    block = lambda r: f"{int(r['max_block_length']) / 1000:.1f}"                       # noqa: E731
    DAG = 0.3 + twidth("†")
    wcell = {"CPR": max(twidth(r["cpr_ggkbase_group"]) + (DAG if r["footnote_mark"] else 0) for r in RIB),
             "non-CPR": max(twidth(r["nonCPR_arc_label"], fontstyle=it(r, "nonCPR")) for r in RIB),
             "phylum": max(twidth(r["label_row2_nonCPR"]) for r in RIB) + 3.0,         # 3 mm: the known-host diamond
             "identity (%)": max(twidth(ident(r)) for r in RIB), "shared block (kb)": max(twidth(block(r)) for r in RIB),
             "habitat": max(twidth(r["cpr_arc_environment"]) for r in RIB), "gene map": twidth("b", fontweight="bold")}
    wcol = {c: max(wcell[c], twidth(c, fontweight="bold")) for c in COLS}
    X0, X1 = 4.0, W - 0.5                                            # the letter a at the left
    GAP = (X1 - X0 - 2 * PAD - sum(wcol.values())) / (len(COLS) - 1)
    assert GAP >= 2.2, GAP
    GAP = min(GAP, 6.0)
    total = sum(wcol.values()) + GAP * (len(COLS) - 1) + 2 * PAD
    X1 = X0 + total
    XL, x = {}, X0 + PAD
    for c in COLS:
        XL[c] = x
        x += wcol[c] + GAP
    NUM = ("identity (%)", "shared block (kb)")
    XNR = {c: XL[c] + wcol[c] / 2 + wcell[c] / 2 for c in NUM}
    yh = ytop + 3.0
    ys0 = ytop + 6.0 + ROW_P / 2
    ys = [ys0 + ROW_P * i for i in range(len(RIB))]
    for c in COLS:
        cx = XL[c] + wcol[c] / 2 if (c in NUM or c == "gene map") else XL[c]
        tput(cx, yh, c, ha="center" if (c in NUM or c == "gene map") else "left", va="center", fontweight="bold", color=INK)
    for yy_, lw in ((ytop, 0.8), (ys[0] - ROW_P / 2, 0.5), (ys[-1] + ROW_P / 2, 0.8)):
        tplot([X0, X1], [yy_, yy_], color=INK, lw=lw, solid_capstyle="butt", zorder=3)
    for i, y in enumerate(ys):
        if i % 2 == 0:
            tpatch(Rectangle((X0, y - ROW_P / 2), X1 - X0, ROW_P, fc="#EFEFEF", ec="none", zorder=0))
    for r, y in zip(RIB, ys):
        tput(XL["CPR"], y, r["cpr_ggkbase_group"], ha="left", va="center", color=INK)
        if r["footnote_mark"]:
            tput(XL["CPR"] + twidth(r["cpr_ggkbase_group"]) + 0.3, y - 0.5, r["footnote_mark"], ha="left", va="center", color=INK)
        tput(XNR["identity (%)"], y, ident(r), ha="right", va="center", color=INK)
        tput(XNR["shared block (kb)"], y, block(r), ha="right", va="center", color=INK)
        assert r["cpr_arc_environment"] == r["nonCPR_arc_environment"], r["pair_id"]
        tput(XL["habitat"], y, r["cpr_arc_environment"], ha="left", va="center", color=INK)
        if r["gene_map_panel"]:
            tput(XL["gene map"] + wcol["gene map"] / 2, y, r["gene_map_panel"], ha="center", va="center", fontweight="bold", color=INK)
        tput(XL["non-CPR"], y, r["nonCPR_arc_label"], ha="left", va="center", color=INK, fontstyle=it(r, "nonCPR"))
        tput(XL["phylum"], y, r["label_row2_nonCPR"], ha="left", va="center", color=INK)
    keys = list(dict.fromkeys(r["nonCPR_arc_key"] for r in RIB))
    known_rows = []
    for key in keys:
        idx = [i for i, r in enumerate(RIB) if r["nonCPR_arc_key"] == key]
        assert idx == list(range(idx[0], idx[-1] + 1)), key
        r = RIB[idx[0]]
        phy = r["label_row2_nonCPR"]
        assert r["nonCPR_arc_label"].split()[0] not in KNOWN_GENERA, r["nonCPR_arc_label"]
        marks = set()
        for i in idx:
            same = KNOWN.get((RIB[i]["cpr_class"], phy), [])
            other = [d for (c_, p_), v in KNOWN.items() if p_ == phy and c_ != RIB[i]["cpr_class"] for d in v]
            m = "same CPR class" if same else ("another CPR class" if other else "none")
            marks.add(m)
            sup = same or other
            known_rows.append(dict(pair_id=RIB[i]["pair_id"], cpr_arc_label=RIB[i]["cpr_arc_label"], cpr_class=RIB[i]["cpr_class"], nonCPR_arc_label=RIB[i]["nonCPR_arc_label"],
                                   nonCPR_phylum=phy, known_host_in_phylum=m, mark_drawn={"same CPR class": "filled diamond", "another CPR class": "open diamond", "none": ""}[m],
                                   n_known_pairs=len(sup), known_cpr_classes=" | ".join(sorted({d["cpr"]["cpr_class_or_host_phylum"] for d in sup})),
                                   known_hosts=" | ".join(sorted({d["host"]["organism"] for d in sup})), known_pair_ids=" ".join(d["cpr"]["pair_id"] for d in sup),
                                   references=" | ".join(sorted({d["cpr"]["reference"] for d in sup}))))
        assert len(marks) == 1, (key, marks)
        m = marks.pop()
        if m != "none":
            for i in idx:
                tplot([XL["phylum"] + twidth(phy) + 1.7], [ys[i]], marker="D", ms=2.3, mfc="#3A3A3A" if m == "same CPR class" else "white", mec="#3A3A3A", mew=0.6)
    # footnotes: the three items flow along lines of the page width
    items = []
    for mark in ("\u2020",):
        if any(r["footnote_mark"] == mark for r in RIB):
            items.append(("mark", mark, MARK_TEXT[mark]))
    items.append(("plain", "", "other rows: circular CPR genome"))
    items.append(("dia", "#3A3A3A", "phylum with known hosts of the same CPR class"))
    items.append(("dia", "white", "of another CPR class"))
    yl_ = ys[-1] + ROW_P / 2 + 3.2
    x = X0 + PAD
    nlines = 1
    for kind, sym, txt in items:
        wi = 3.0 + twidth(txt)
        if (x + wi > X1 - PAD and x > X0 + PAD) or (kind == "dia" and sym == "#3A3A3A"):   # the two diamond items always start a new line together
            x, yl_, nlines = X0 + PAD, yl_ + 3.4, nlines + 1
        if kind == "mark":
            tput(x, yl_ - 0.5, sym, ha="left", va="center", color=INK)
        elif kind == "plain":
            x -= 3.0
        else:
            tplot([x + 1.0], [yl_], marker="D", ms=2.3, mfc=sym, mec="#3A3A3A", mew=0.6)
        tput(x + 3.0, yl_, txt, ha="left", va="center", color=INK)
        x += wi + 5.0
    KNOWN_ROWS = known_rows
    with open(f"{D}/{NAME}_{'table_pairs' if NT else 'source_data_a'}_known_hosts.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(known_rows[0]))
        w.writeheader()
        w.writerows(sorted(known_rows, key=lambda d: [r["pair_id"] for r in RIB].index(d["pair_id"])))
    return yl_ + 2.0, nlines


if NT:                                                                 # no table on the page: the gene maps start at the top
    draw_table(TOP + 0.6, draw=False)
    Y_A_END, N_FOOT = TOP - 0.4, 0
else:
    put(LX, TOP + 0.1, "a", LETTER_PT, fontweight="bold", ha="left", va="top")
    Y_A_END, N_FOOT = draw_table(TOP + 0.6)


# ------------------------------------------------------------------------------------------------ name placement (slanted names, 45 degrees)
def spread_x(xs, gap):
    return GMC.spread(xs, gap)


def place_names(cands, lo_x, hi_x, shifts, hmax=None, must_all=False, ang=ANG_BC):
    """cands: dicts with x (anchor of the gene), w (text width, mm), lv (priority level 0 / 1 / 2), aa. Chooses the names to draw and their
    anchor xl: at least name_gap(ang) apart, within shifts[lv] of the gene, the rotated box inside [lo_x, hi_x]. Priority levels in order, larger
    proteins first within a level. Returns (kept, dropped); with must_all nothing may be dropped (assert). ang: the angle of the names (degrees)."""
    SPREAD_GAP = name_gap(ang)                                          # noqa: N806  the pitch of the names at this angle (3.6 mm at 45 degrees)
    sin_, cos_ = math.sin(math.radians(ang)), math.cos(math.radians(ang))
    right = lambda c: cos_ * c["w"]                                     # noqa: E731  how far the rotated text reaches right of its anchor
    left = sin_ * HT
    for c in cands:
        c["ext"] = sin_ * c["w"] + cos_ * HT                              # height of the rotated text
    pool = [c for c in cands if hmax is None or c["lv"] == 0 or c["ext"] <= hmax]
    dropped = [c for c in cands if c not in pool]

    def place(keep):
        keep = sorted(keep, key=lambda c: c["x"])
        if not keep:
            return keep, True
        xs = spread_x([c["x"] for c in keep], SPREAD_GAP)
        for i, c in enumerate(keep):
            c["xl"] = max(xs[i], lo_x + left + 0.2, (keep[i - 1]["xl"] + SPREAD_GAP) if i else -1e9)
        for i in range(len(keep) - 1, -1, -1):
            c = keep[i]
            lim = hi_x - right(c)
            if i + 1 < len(keep):
                lim = min(lim, keep[i + 1]["xl"] - SPREAD_GAP)
            c["xl"] = min(c["xl"], lim)
        ok = all(c["xl"] >= lo_x + left + 0.2 - 1e-6 for c in keep) and all(keep[i]["xl"] - keep[i - 1]["xl"] >= SPREAD_GAP - 1e-6 for i in range(1, len(keep)))
        ok = ok and all(abs(c["xl"] - c["x"]) <= shifts[c["lv"]] for c in keep)
        return keep, ok
    keep = []
    for lv in (0, 1, 2):
        for c in sorted((c for c in pool if c["lv"] == lv), key=lambda c: -c["aa"]):
            trial, ok = place(keep + [c])
            if ok:
                keep = trial
            else:
                dropped.append(c)
                keep, _ = place(keep)
    keep, ok = place(keep)
    assert ok
    if must_all:
        assert not dropped, [c["lab"] for c in dropped]
    return keep, dropped


# ------------------------------------------------------------------------------------------------ geometry of b / c (one scale) and d (own scale)
def tc_of(sp):
    return max(line_w(l) for t in sp["tr"] for l in t["lines"]) + 1.5


for sp in SP:
    sp["tc"] = tc_of(sp)
    sp["eb"] = max(t["ebp"] for t in sp["tr"])
GAPX = 8.0                                             # white between the two panels (shuai 2026-12-12: "把ab分割明显点，现在看起来连在一起了"; it was 2.5 mm)
P1, P2 = SP
SC_BC = (W - 0.5 - LX - P1["tc"] - P2["tc"] - GAPX) / (P1["eb"] + P2["eb"] + 4 * FL_BC)          # mm per bp
P1["xo"] = LX
P1["sx0"] = P1["xo"] + P1["tc"] + FL_BC * SC_BC
P1["xr"] = P1["sx0"] + (P1["eb"] + FL_BC) * SC_BC
P2["xo"] = P1["xr"] + GAPX
P2["sx0"] = P2["xo"] + P2["tc"] + FL_BC * SC_BC
P2["xr"] = P2["sx0"] + (P2["eb"] + FL_BC) * SC_BC
assert abs(P2["xr"] - (W - 0.5)) < 1e-6, P2["xr"]
P1["hi"], P2["hi"] = P1["xr"] + GAPX - 5.0, W - 0.5    # a slanted name of the left panel ends at least 5 mm before the right panel
P1["lo"], P2["lo"] = P1["xo"] + P1["tc"], P2["xo"] + P2["tc"]


def names_bc(sp):
    """candidate names of the upper track of panel b / c: every element gene of a LABEL_CLASSES class with a name"""
    t = sp["tr"][0]
    lo, hi = t["e0"] - FL_BC, t["e0"] + t["ebp"] - 1 + FL_BC
    cands = []
    for g in t["genes"]:
        s, e = g["start"], g["end"]
        if (s + e) / 2 < lo or (s + e) / 2 > hi:
            continue
        lab = g["label"] if (g["element"] and g["cls"] in LABEL_CLASSES) else ""
        if lab:
            x0, x1 = sp["sx0"] + (max(s, lo) - 1 - t["e0"]) * SC_BC, sp["sx0"] + (min(e, hi) - t["e0"]) * SC_BC
            lsr = g["cls"] == GMC.LSR[0]
            lab = FIGN.get(lab, lab)
            cands.append(dict(g=g, x=(x0 + x1) / 2, lab=lab, bold=lsr, lv=0, aa=int(g["end"]) - int(g["start"]), w=twidth(lab, fontweight="bold" if lsr else "normal")))
    return cands


for sp in SP:
    sp["names"], _ = place_names(names_bc(sp), sp["lo"], sp["hi"], (MAX_SHIFT_BC,) * 3, must_all=True)
assert sorted(c["lab"] for c in SB["names"]) == sorted(NAMES_B), [c["lab"] for c in SB["names"]]
assert sorted(c["lab"] for c in SCC["names"]) == sorted(NAMES_C), [c["lab"] for c in SCC["names"]]
GLAB_BC = max(c["ext"] for sp in SP for c in sp["names"]) + RISE + GH + 0.4          # height of the name band of the b / c row

# ------------------------------------------------------------------------------------------------ vertical plan
Y_BC = Y_A_END + 1.0                                                  # top of the b / c row
YU_BC = Y_BC + GLAB_BC
YL_BC = YU_BC + GAP_BC
Y_D = YL_BC + 7.2                                                     # top of panel d (tRNA name under the lower track of b / c: 2.4 + 2.5 + margin)

# panel d geometry
SDD["tr_lines"] = [[(SDD["row"]["nonCPR_arc_label"], "italic" if SDD["row"]["nonCPR_arc_italic"] == "TRUE" else "normal")],
                   [(re.sub(r"_[A-Z]$", "", SDD["up"]["phylum"]), "grey")]], [[(GROUP_SEQ[SDD["lo"]["sequence"]], "normal")], [("CPR", "grey")]]
assert SDD["row"]["cpr_ggkbase_group"] == GROUP_SEQ[SDD["lo"]["sequence"]]
SDD["tc"] = max(line_w(l) for ls in SDD["tr_lines"] for l in ls) + 1.5
SC_D = (W - 0.5 - LX - SDD["tc"]) / (SDD["blen"] + 2 * FL_D)
SDD["xo"] = LX
SDD["sx0"] = SDD["xo"] + SDD["tc"] + FL_D * SC_D
SDD["xlim_hi"] = W - 0.5
SDD["xlim_lo"] = SDD["xo"] + SDD["tc"]


def d_x(k, u):
    """x (mm) of the block position u (bp from the block start, left edge of base b = b - 1)"""
    return SDD["sx0"] + u * SC_D


def d_names():
    up = SDD["up"]
    b0, lo_b, hi_b = int(up["win_block_start"]), int(up["win_draw_lo"]), int(up["win_draw_hi"])
    cands = []
    for g in SDD["gen"]["upper"]:
        if g["feature"] == "CDS" and g["inside_block"] == "yes" and g["label"]:
            s, e = max(int(g["blk_start"]), lo_b - b0 + 1), min(int(g["blk_end"]), hi_b - b0 + 1)
            xm = (d_x("u", s - 1) + d_x("u", e)) / 2
            is_lsr, is_yr = g["class"] == GMC.LSR[0], g["label"] == "tyrosine recombinase"
            lv = 0 if (is_lsr or is_yr) else (1 if g["class"] in PRIORITY else 2)      # the LSR and the YR are never dropped
            lab = FIGN.get(g["label"], tidy(g["label"]))
            # shuai 2026-12-12 ("把YR也用颜色标记，像LSR那样，就用它基因的颜色"): the name of a YR gene is bold and in the colour of its gene arrow, as the LSR's
            bold = is_lsr or is_yr
            cands.append(dict(g=g, x=xm, lab=lab, bold=bold, color=LSR_ORANGE if is_lsr else (CLS_COL[g["class"]] if is_yr else INK), lv=lv,
                              aa=(10000 if is_lsr else int(g["aa"] or 0)), w=twidth(lab, fontweight="bold" if bold else "normal")))
    return cands


SDD["names"], SDD["dropped"] = place_names(d_names(), SDD["xlim_lo"], SDD["xlim_hi"], MAX_SHIFT_D, hmax=HMAX_D - RISE - GH - 0.4, ang=ANG_D)
assert max(len(c["lab"]) for sp_ in (SB, SCC, SDD) for c in sp_["names"]) <= MAX_NAME, [c["lab"] for sp_ in (SB, SCC, SDD) for c in sp_["names"] if len(c["lab"]) > MAX_NAME]
assert sum(c["lab"] == "YR" for c in SDD["names"]) == 2 and not any(c["lab"] in ("LSR", "YR") for c in SDD["dropped"]), "both YR genes and the LSR genes are drawn"
GLAB_D = max(c["ext"] for c in SDD["names"]) + RISE + GH + 0.4
assert GLAB_D <= HMAX_D + 1e-6, GLAB_D
YU_D = Y_D + 1.0 + GLAB_D
YL_D = YU_D + GAP_D


# ------------------------------------------------------------------------------------------------ bands and their texts
BAND_FC, BAND_AL = "#4D4D4D", 0.18


def band_text(p):
    kb_ = f"{int(p['host_len']) / 1000:.1f} kb"
    id_ = f"{int(p['mlen']) / int(p['blen']) * 100:.2f}"
    id_ = "> 99.99" if (id_ == "100.00" and int(p["mlen"]) < int(p["blen"])) else id_
    return kb_, id_


def d_band_geom(p):
    return (d_x("u", int(p["host_blk_start"]) - 1), d_x("u", int(p["host_blk_end"])), d_x("l", int(p["cpr_blk_start"]) - 1), d_x("l", int(p["cpr_blk_end"])))


def d_place_text(p, others, yu, yl):
    """a place for the band text of piece p: (lines, xc, t, where). Order: inside its own band and clear of the other band, inside its own band,
    on white between the bands. One line, else two (kb / identity)."""
    xu_s, xu_e, xl_s, xl_e = d_band_geom(p)
    kb_, id_ = band_text(p)
    hband = (yl - GH - 0.4) - (yu + GH + 0.4)
    forms = [([f"{kb_}, {id_} % identical"], 1), ([kb_, f"{id_} % identical"], 2)]

    def edges(q, t):
        a_, b_, c_, d_ = d_band_geom(q)
        e1, e2 = a_ + (c_ - a_) * t, b_ + (d_ - b_) * t
        return min(e1, e2), max(e1, e2)

    for want in ("own and clear", "own", "white"):
        for lines, nl in forms:
            w = max(twidth(s_, fontweight="bold") for s_ in lines) + 1.4
            h = (HT * 1.1 if nl == 1 else 3.0 + HT * 1.1) + 0.5
            if h > hband:
                continue
            for t in sorted((i / 100 for i in range(6, 95, 2)), key=lambda t: abs(t - 0.5)):
                t1, t2 = t - h / 2 / hband, t + h / 2 / hband
                if t1 < 0 or t2 > 1:
                    continue
                ts = [t1 + (t2 - t1) * i / 4 for i in range(5)]
                own_lo = max(edges(p, tt)[0] for tt in ts)
                own_hi = min(edges(p, tt)[1] for tt in ts)
                if want == "white" and (yu + GH + 0.4 + t1 * hband < yu + 3.3 or yu + GH + 0.4 + t2 * hband > yl - 3.3):
                    continue                                              # the track names (two lines) are at the left of the tracks: stay between them
                if want != "white":
                    if own_hi - own_lo < w:
                        continue
                    cand_x = [(own_lo + own_hi) / 2]
                    if want == "own and clear":
                        blocked = [(min(edges(q, tt)[0] for tt in ts) - 0.4, max(edges(q, tt)[1] for tt in ts) + 0.4) for q in others]
                        cand_x = [x for x in (own_lo + w / 2 + i * 0.5 for i in range(int((own_hi - own_lo - w) / 0.5) + 1))
                                  if all(x + w / 2 <= b0 or x - w / 2 >= b1 for b0, b1 in blocked)]
                        cand_x.sort(key=lambda x: abs(x - (own_lo + own_hi) / 2))
                    if cand_x:
                        return lines, cand_x[0], t, f"on the band{' (clear of the other band)' if want == 'own and clear' else ''}"
                else:
                    allp = [p] + others
                    blocked = [(min(edges(q, tt)[0] for tt in ts) - 0.6, max(edges(q, tt)[1] for tt in ts) + 0.6) for q in allp]
                    xmid = (xu_s + xu_e + xl_s + xl_e) / 4
                    x0_, x1_ = SDD["xo"], SDD["sx0"] + (SDD["blen"] + FL_D) * SC_D
                    for xc in sorted((x0_ + w / 2 + i * 0.5 for i in range(int((x1_ - x0_ - w) / 0.5) + 1)), key=lambda x: abs(x - xmid)):
                        if all(xc + w / 2 <= b0 or xc - w / 2 >= b1 for b0, b1 in blocked):
                            return lines, xc, t, "on white between the bands"
    raise AssertionError(("no place for the band text", p["piece"]))


# ------------------------------------------------------------------------------------------------ indel boundaries
# shuai 2026-12-12 ("类似的，在这里加上虚线", as in Figure 5 supplement 2): a dashed line at each end of the element on every sequence that has indel evidence
# (reads or a Finddel record without the element), nothing on a sequence known only with the element. The sides are those of the column "indel
# evidence" of the table of the paper: the non-CPR side from the pair's row of --indel-status, the CPR side from the row of the drawn CPR sequence in
# --contig-evidence (a curated genome: the row of the contig it was curated from).
copy_in(a.contig_evidence)
CEV = {(e["pair_id"], e["cpr_sequence"]): e for e in tsv(a.contig_evidence)}


def indel_sides(sp, cpr_sequence):
    """{'upper': evidence text or '', 'lower': ...} of a gene map (upper = the non-CPR track, lower = the CPR track)"""
    row = sp["row"]
    pid = row["pair_id"]
    assert row["indel_evidence"] in ("CPR", "non-CPR", "both", "none"), (pid, row["indel_evidence"])
    cseq = CUR[pid]["contig"] if (pid in CUR and CUR[pid]["curated_sequence"] == cpr_sequence) else cpr_sequence
    ev = CEV[(pid, cseq)]
    assert (ev["cpr_side_indel"] == "yes") <= (row["indel_evidence"] in ("CPR", "both")), (pid, cseq)
    return dict(upper=row["indel_nonCPR_side_evidence"] if row["indel_evidence"] in ("non-CPR", "both") else "",
                lower=ev["evidence"] if ev["cpr_side_indel"] == "yes" else "")


def indel_line(x, y):
    ax.plot([x, x], [y - 2.6, y + 2.6], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt", zorder=8)


def module_line(x, y):
    """panel d: the boundary between the two pieces of the element on a track, called blocks in the figure and its legend (shuai 2026-12-12: "call it
    block instead of module"). shuai 2026-12-12: "很难看出两个module的边界", then "不要加边线了。
    我觉得可以在基因里面加一条线，分割两个module": a solid line across the gene row (the indel boundaries are dashed); the two bands have one grey and cross,
    so the place where one piece ends and the other starts could not be seen on either track."""
    ax.plot([x, x], [y - 2.6, y + 2.6], color=INK, lw=0.7, solid_capstyle="butt", zorder=8)


# ------------------------------------------------------------------------------------------------ draw b and c
src = {"b": [], "c": [], "d": []}
used = set()
for sp in SP:
    pn = sp["pn"]
    put(sp["xo"], Y_BC + 0.1, LET[pn], LETTER_PT, fontweight="bold", ha="left", va="top")
    yu, yl = YU_BC, YL_BC
    t0, t1 = sp["tr"]
    sx0 = sp["sx0"]
    ax.add_patch(Polygon([(sx0, yu + GH + 0.4), (sx0 + t0["ebp"] * SC_BC, yu + GH + 0.4), (sx0 + t1["ebp"] * SC_BC, yl - GH - 0.4), (sx0, yl - GH - 0.4)],
                         fc=BAND_FC, alpha=BAND_AL, ec="none", zorder=1))
    xc = sx0 + min(t0["ebp"], t1["ebp"]) * SC_BC / 2
    wband = min(t0["ebp"], t1["ebp"]) * SC_BC
    one = sp["band"]
    kb_, rest = one.split(", ", 1)
    if twidth(one, fontweight="bold") + 1.4 <= wband:
        lines = [one]
    else:
        lines = [kb_, rest]
        assert max(twidth(s_, fontweight="bold") for s_ in lines) + 1.4 <= wband, (pn, "band text wider than its band")
    n = len(lines)
    assert 3.0 * n <= GAP_BC - 2 * (GH + 0.4), (pn, n)
    sp["band_lines"] = lines
    for i, s in enumerate(lines):
        put(xc, (yu + yl) / 2 + (i - (n - 1) / 2) * 3.0, s, ha="center", va="center", fontweight="bold", color=INK, zorder=2)
    sp["drawn_x"] = {}
    sp["indel"] = indel_sides(sp, t1["genome"])
    for j, t in enumerate(sp["tr"]):
        y = yu if j == 0 else yl
        e0, e1 = t["e0"], t["e0"] + t["ebp"] - 1
        lo, hi = e0 - FL_BC, e1 + FL_BC
        sx = lambda bp, e0=e0: sx0 + (bp - e0) * SC_BC                  # noqa: E731  boundary coordinate: the left edge of base bp is bp - 1
        ax.plot([sx(lo - 1), sx(hi)], [y, y], color="#777777", lw=0.6, zorder=2)
        nl = len(t["lines"])
        for i, line in enumerate(t["lines"]):
            runs(sp["xo"], y + (i - (nl - 1) / 2) * 3.0, line)
        for g in t["genes"]:
            s, e = g["start"], g["end"]
            if (s + e) / 2 < lo or (s + e) / 2 > hi:
                continue
            x0, x1 = sx(max(s, lo) - 1), sx(min(e, hi))
            arrow(x0, x1, y, g["strand"], g["color"])
            used.add(KCLS.get(g["cls"], g["cls"]))
            lab = g["label"] if (g["element"] and g["cls"] in LABEL_CLASSES) else ""
            nm = [c for c in sp["names"] if c["g"] is g] if j == 0 else []
            src[pn].append(dict(track="upper" if j == 0 else "lower", organism=t["organism"], sample=t["sample"], genome=t["genome"], kind="gene" if g["element"] else "flank gene",
                                start=s, end=e, strand=g["strand"], cls=g["cls"], label=g["label"], label_drawn=int(bool(lab) and j == 0 and bool(nm)), label_figure=nm[0]["lab"] if nm else "", x_mm=round(x0, 3),
                                x_end_mm=round(x1, 3), x_name_mm=round(nm[0]["xl"], 3) if nm else "", source=g["source"]))
        tl = []
        for r in t["trnas"]:
            s, e = r["start"], r["end"]
            if e < lo or s > hi:
                continue
            xa, xb = sx(s - 1), sx(e)
            ax.add_patch(Rectangle((xa, y - 2.0), max(xb - xa, 0.55), 4.0, fc=TRNA_C, ec="none", zorder=6))
            near = min(abs(s - e1), abs(e - e1)) <= 150 and j == 1           # named once per panel, at the lower (CPR) track
            src[pn].append(dict(track="upper" if j == 0 else "lower", organism=t["organism"], sample=t["sample"], genome=t["genome"], kind="tRNA", start=s, end=e, strand=r["strand"],
                                cls="tRNA", label=r["label"], label_drawn=int(near), x_mm=round(xa, 3), x_end_mm=round(xb, 3), x_name_mm="", source=sp["trna_source"]))
            if near:
                tl.append(((xa + xb) / 2, r["label"].split("(")[0]))
        for xm, txt in sorted(tl):
            put(xm, y + 2.4, txt, ha="center", va="top", color=TRNA_C, fontweight="bold")
        src[pn].append(dict(track="upper" if j == 0 else "lower", organism=t["organism"], sample=t["sample"], genome=t["genome"], kind="element block (grey band)", start=e0, end=e1,
                            strand="", cls="", label=sp["band"], label_drawn=1, x_mm=round(sx(e0 - 1), 3), x_end_mm=round(sx(e1), 3), x_name_mm="", source="identity table"))
        why = sp["indel"]["upper" if j == 0 else "lower"]
        if why:
            for xb in (sx(e0 - 1), sx(e1)):
                indel_line(xb, y)
        src[pn].append(dict(track="upper" if j == 0 else "lower", organism=t["organism"], sample=t["sample"], genome=t["genome"], kind="indel boundaries (dashed lines)", start=e0, end=e1,
                            strand="", cls="", label=why or "no indel evidence: no line", label_drawn=int(bool(why)), x_mm=round(sx(e0 - 1), 3), x_end_mm=round(sx(e1), 3), x_name_mm="",
                            source="fig5_pairs_indel_status.tsv" if j == 0 else "fig5_cpr_contig_indel_evidence.tsv"))
    # slanted names over the upper track, a leader where the name moved
    for c in sp["names"]:
        yb = yu - GH - RISE
        c["t"] = put(c["xl"] - 0.4, yb, c["lab"], rotation=ANG_BC, rotation_mode="anchor", ha="left", va="bottom", color=LSR_ORANGE if c["bold"] else INK,
            fontweight="bold" if c["bold"] else "normal")
        if abs(c["xl"] - c["x"]) > 1.2:
            ax.plot([c["x"], c["xl"] - 0.4], [yu - GH - 0.15, yb], color=MUTED, lw=0.3, zorder=2)
    for r in src[pn]:
        r.update({f"identity_{kk}": vv for kk, vv in sp["ident"].items()})
        tt = [t for t in sp["tr"] if t["sample"] == r["sample"] and t["genome"] == r["genome"]][0]
        r.update({f"reads_{kk}": vv for kk, vv in tt["reads"].items()})
        r["dataset"] = tt["dataset"]

# ------------------------------------------------------------------------------------------------ draw d
sp = SDD
put(LX, Y_D + 0.1, LET["d"], LETTER_PT, fontweight="bold", ha="left", va="top")
yu, yl = YU_D, YL_D
pcs = sp["pcs"]
for i, p in enumerate(pcs):
    xu_s, xu_e, xl_s, xl_e = d_band_geom(p)
    ax.add_patch(Polygon([(xu_s, yu + GH + 0.4), (xu_e, yu + GH + 0.4), (xl_e, yl - GH - 0.4), (xl_s, yl - GH - 0.4)], closed=True, fc=BAND_FC, alpha=BAND_AL, ec="none", zorder=1))
for i, p in enumerate(pcs):
    lines, xcen, t_, where = d_place_text(p, [q for q in pcs if q is not p], yu, yl)
    p["place"] = (lines, xcen, t_, where)
    hband = (yl - GH - 0.4) - (yu + GH + 0.4)
    yt = (yu + GH + 0.4) + t_ * hband
    for j, s_ in enumerate(lines):
        put(xcen, yt + (j - (len(lines) - 1) / 2) * 3.0, s_, ha="center", va="center", fontweight="bold", color=INK, zorder=2)
    xu_s, xu_e, xl_s, xl_e = d_band_geom(p)
    src["d"].append(dict(feature="band (alignment piece)", track="between", piece=p["piece"], start=f"CPR {p['cpr_blk_start']}-{p['cpr_blk_end']}", end=f"non-CPR {p['host_blk_start']}-{p['host_blk_end']}",
                         strand=p["strand"], label=" | ".join(lines), label_drawn=1, text_placed=where, aligned_bp=p["blen"], identity=p["identity"], mlen=p["mlen"], host_len=p["host_len"],
                         x_mm=round(min(xu_s, xu_e, xl_s, xl_e), 3), x_end_mm=round(max(xu_s, xu_e, xl_s, xl_e), 3), x_upper_from_mm=round(xu_s, 3), x_upper_to_mm=round(xu_e, 3),
                         x_lower_from_mm=round(xl_s, 3), x_lower_to_mm=round(xl_e, 3)))
d_tl = []
sp["indel"] = indel_sides(sp, sp["lo"]["sequence"])
for k, t, lines in (("upper", sp["up"], sp["tr_lines"][0]), ("lower", sp["lo"], sp["tr_lines"][1])):
    y = yu if k == "upper" else yl
    b0 = int(t["win_block_start"])
    lo_b, hi_b = int(t["win_draw_lo"]) - b0 + 1, int(t["win_draw_hi"]) - b0 + 1
    ax.plot([d_x(k, lo_b - 1), d_x(k, hi_b)], [y, y], color="#777777", lw=0.6, zorder=2)
    nl = len(lines)
    for i, line in enumerate(lines):
        runs(sp["xo"], y + (i - (nl - 1) / 2) * 3.0, line)
    blen_t = int(t["block_length"])
    for g in sp["gen"][k]:
        s, e = int(g["blk_start"]), int(g["blk_end"])
        s2, e2 = max(s, lo_b), min(e, hi_b)
        x0, x1 = d_x(k, s2 - 1), d_x(k, e2)
        if g["feature"] == "tRNA":
            ax.add_patch(Rectangle((x0, y - 2.0), max(x1 - x0, 0.55), 4.0, fc=TRNA_C, ec="none", zorder=6))
            near = min(abs(s - 1), abs(e - 1)) <= 150 or min(abs(s - blen_t), abs(e - blen_t)) <= 150
            named = near and k == "lower"                                    # named once, at the lower (CPR) track
            src["d"].append(dict(track=k, sequence=t["sequence"], feature="tRNA", start=g["contig_start"], end=g["contig_end"], strand=g["strand"], cls="tRNA", label=g["label"],
                                 label_drawn=int(named), x_mm=round(x0, 3), x_end_mm=round(x1, 3), blk_start=s, blk_end=e))
            if named:
                d_tl.append(((x0 + x1) / 2, g["label"].split("(")[0]))
            continue
        cls = g["class"]
        used.add(cls)
        arrow(x0, x1, y, g["strand"], CLS_COL[cls])
        nm = [c for c in sp["names"] if c["g"] is g] if k == "upper" else []
        src["d"].append(dict(track=k, sequence=t["sequence"], feature="gene" if g["inside_block"] == "yes" else "flank gene", start=g["contig_start"], end=g["contig_end"], strand=g["strand"],
                             cls=cls, label=g["label"], name_source=g.get("name_source", ""), pfam=g["pfam"], pfam_label=g["pfam_label"], class_from_pfam_rule=g["class_from_pfam_rule"], aa=g["aa"], label_drawn=int(bool(nm)), label_figure=nm[0]["lab"] if nm else "",
                             label_color=nm[0]["color"] if nm else "", label_bold=int(nm[0]["bold"]) if nm else "",
                             x_mm=round(x0, 3), x_end_mm=round(x1, 3), x_name_mm=round(nm[0]["xl"], 3) if nm else "", blk_start=s, blk_end=e))
    src["d"].append(dict(track=k, sequence=t["sequence"], feature="element block", start=t["block_contig"].split(":")[1].split("-")[0], end=t["block_contig"].split(":")[1].split("-")[1],
                         label=t["note"], label_drawn=0, x_mm=round(d_x(k, 0), 3), x_end_mm=round(d_x(k, blen_t), 3)))
    if sp["indel"][k]:
        for xb in (d_x(k, 0), d_x(k, blen_t)):
            indel_line(xb, y)
    # the boundary between the two pieces on this track: where one piece ends and the other starts (they overlap by a few bases: the middle)
    col = "host" if k == "upper" else "cpr"
    first, second = sorted(pcs, key=lambda p_: int(p_[f"{col}_blk_start"]))
    u_end, u_start = int(first[f"{col}_blk_end"]), int(second[f"{col}_blk_start"]) - 1
    assert abs(u_end - u_start) <= 20, (k, u_end, u_start)
    xm_ = (d_x(k, u_end) + d_x(k, u_start)) / 2
    module_line(xm_, y)
    src["d"].append(dict(track=k, sequence=t["sequence"], feature="block boundary (solid line)", start=f"piece {first['piece']} ends at block position {u_end}",
                         end=f"piece {second['piece']} starts at block position {u_start + 1}", label="boundary between the two blocks of the element", label_drawn=1,
                         x_mm=round(xm_, 3), x_end_mm=round(xm_, 3)))
    src["d"].append(dict(track=k, sequence=t["sequence"], feature="indel boundaries (dashed lines)", start=t["block_contig"].split(":")[1].split("-")[0], end=t["block_contig"].split(":")[1].split("-")[1],
                         label=sp["indel"][k] or "no indel evidence: no line", label_drawn=int(bool(sp["indel"][k])), x_mm=round(d_x(k, 0), 3), x_end_mm=round(d_x(k, blen_t), 3)))
for xm, txt in sorted(d_tl):
    put(xm, yl + 2.4, txt, ha="center", va="top", color=TRNA_C, fontweight="bold")
for c in sp["names"]:
    yb = yu - GH - RISE
    c["t"] = put(c["xl"] - 0.4, yb, c["lab"], rotation=ANG_D, rotation_mode="anchor", ha="left", va="bottom", color=c["color"], fontweight="bold" if c["bold"] else "normal")
    # every name of this panel has its leader, also a name that stands over its gene (a, b: only a name that moved more than 1.2 mm): in a run of
    # named genes 0.7 to 1.6 mm wide a name without a line is read with the neighbouring gene (shuai 2026-12-15)
    ax.plot([c["x"], c["xl"] - 0.4], [yu - GH - 0.15, yb], color=MUTED, lw=0.3, zorder=2)
# ids of the dropped names stay in the rows of their genes with label_drawn = 0
for r in src["d"]:
    r.update(pair="L7", fig5_pair_id=sp["row"]["pair_id"], fig5_max_block_length=sp["row"]["max_block_length"], fig5_max_identity=sp["row"]["max_identity"])

# ------------------------------------------------------------------------------------------------ the key and the two scale bars (one flowing block at the bottom)
# the two recombinase entries first and with the names of the other gene maps (bench/plot_fig_cpr_lsr_profile.py, bench/plot_ychf_lsr_element_gene_map.py):
# "large serine recombinase", "other recombinase / IS" (in this figure the genes of the second class are the two tyrosine recombinases of panel c)
ORDER = [GMC.LSR[0], REC, "conjugation", "defense / restriction-modification", "regulation", "replication / repair / nucleic-acid enzyme",
         "metal / stress / metabolism (host-benefit cargo)", "other annotated", "unknown", "flanking gene"]
KNAME = {GMC.LSR[0]: "large serine recombinase", REC: "other recombinase / IS", "defense / restriction-modification": "defense",
         "replication / repair / nucleic-acid enzyme": "replication / repair", "metal / stress / metabolism (host-benefit cargo)": "metal / stress"}
assert {GMC.LSR[0], REC} <= used and used - set(ORDER) == set(), used - set(ORDER)
entries = [("swatch", KNAME.get(c, c), CLS_COL[c]) for c in ORDER if c in used] + [("dash", "indel boundary", ""), ("line", "block boundary", "")]
Y_KEY = YL_D + 6.6
x, y_k = LX, Y_KEY
KEYROWS = []
for kind, txt, v in entries:
    wi = (3.6 if kind == "swatch" else 1.0) + 1.4 + twidth(txt)
    if (x + wi > W - 0.5 or len(KEYROWS) == (len(entries) + 1) // 2) and x > LX:     # two balanced lines
        x, y_k = LX, y_k + 3.6
    if kind in ("dash", "line"):
        ax.plot([x + 0.5, x + 0.5], [y_k - 1.6, y_k + 1.6], color=INK, lw=0.7, **(dict(dashes=(1.6, 1.2), dash_capstyle="butt") if kind == "dash" else dict(solid_capstyle="butt")))
        put(x + 2.4, y_k, txt, ha="left", va="center")
    else:
        ax.add_patch(Rectangle((x, y_k - 1.2), 3.6, 2.4, fc=v, ec="black", lw=0.35))
        put(x + 5.0, y_k, txt, ha="left", va="center")
    KEYROWS.append(dict(entry=txt, kind={"swatch": "colour", "dash": "dashed line", "line": "solid line"}[kind], color=v, x_mm=round(x, 3), y_mm=round(y_k, 3)))
    x += wi + 3.4
KEYROWS += [dict(entry=f"scale of panels {' and '.join(sorted((LET['b'], LET['c'])))} (not drawn)", kind="scale", mm_per_kb=round(SC_BC * 1000, 4), flank_bp=FL_BC),
            dict(entry=f"scale of panel {LET['d']} (not drawn)", kind="scale", mm_per_kb=round(SC_D * 1000, 4), flank_bp=FL_D)]
H = y_k + 1.8

# ------------------------------------------------------------------------------------------------ finish the page, checks
fig.set_size_inches(W / 25.4, H / 25.4)
ax.set_ylim(H, 0)
fig.canvas.draw()
REND = fig.canvas.get_renderer()
MM = 25.4 / fig.dpi
sizes = {round(t.get_fontsize(), 2) for t in ax.texts}
assert sizes == {TEXT_PT, LETTER_PT}, sizes
assert sorted(t.get_fontsize() for t in ax.texts if t.get_fontsize() == LETTER_PT) == [LETTER_PT] * (3 if NT else 4), "the panel letters"
assert {t.get_text() for t in ax.texts if t.get_fontsize() == LETTER_PT} == set("abc" if NT else "abcd")


def poly_of(t):
    """the text box as a convex polygon in page mm (rotated texts as rotated rectangles)"""
    bb = t.get_window_extent(REND)
    inv = ax.transData.inverted()
    if abs(t.get_rotation()) < 1:
        (x0, y1), (x1, y0) = inv.transform((bb.x0, bb.y0)), inv.transform((bb.x1, bb.y1))
        return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    t2 = ax.text(0, 0, t.get_text(), fontsize=t.get_fontsize(), fontweight=t.get_fontweight())
    b2 = t2.get_window_extent(REND)
    t2.remove()
    w, h = (b2.x1 - b2.x0) * MM, (b2.y1 - b2.y0) * MM
    px, py = t.get_position()
    sin_, cos_ = math.sin(math.radians(t.get_rotation())), math.cos(math.radians(t.get_rotation()))
    u, v = (cos_, -sin_), (-sin_, -cos_)                                # along the text and across it (y of the page runs down)
    return [(px, py), (px + w * u[0], py + w * u[1]), (px + w * u[0] + h * v[0], py + w * u[1] + h * v[1]), (px + h * v[0], py + h * v[1])]


def sat_depth(p, q):
    """smallest overlap along the edge normals of two convex polygons (<= 0: separated)"""
    best = 1e9
    for poly in (p, q):
        for i in range(len(poly)):
            ex, ey = poly[(i + 1) % len(poly)][0] - poly[i][0], poly[(i + 1) % len(poly)][1] - poly[i][1]
            n = math.hypot(ex, ey)
            nx, ny = -ey / n, ex / n
            pa = [x * nx + y * ny for x, y in p]
            qa = [x * nx + y * ny for x, y in q]
            best = min(best, min(max(pa), max(qa)) - max(min(pa), min(qa)))
    return best


polys = [(t, poly_of(t)) for t in ax.texts if t.get_text().strip()]
bad = []
for i in range(len(polys)):
    for j in range(i + 1, len(polys)):
        d_ = sat_depth(polys[i][1], polys[j][1])
        if d_ > 0.12:                                                      # 0.12 mm: the line-box padding of the text boxes
            bad.append((polys[i][0].get_text(), polys[j][0].get_text(), round(d_, 2)))
assert not bad, ("overlapping texts", bad)
for t, pl in polys:
    xs, ys = [p[0] for p in pl], [p[1] for p in pl]
    assert min(xs) >= -0.05 and max(xs) <= W + 0.05 and min(ys) >= -0.05 and max(ys) <= H + 0.05, ("text off the page", t.get_text(), min(xs), max(xs), min(ys), max(ys))
# the names of b / c stay inside their own panel columns
for sp_ in SP:
    for c in sp_["names"]:
        pl = poly_of(c["t"])
        assert max(p[0] for p in pl) <= sp_["hi"] + 0.2 and min(p[0] for p in pl) >= sp_["lo"] - 0.2, ("name leaves its panel", c["lab"])
fig.savefig(f"{D}/{NAME}.pdf")
subprocess.run(["pdftoppm", "-r", "600", "-png", "-singlefile", f"{D}/{NAME}.pdf", f"{D}/{NAME}"], check=True)

# ------------------------------------------------------------------------------------------------ source data
keep = {r["pair_id"] for r in RIB}
keep_nc = {r["nonCPR_arc_key"] for r in RIB}
seqs = SEQ_ALL
TAB = "table_pairs" if NT else "source_data_a"                          # the rows of the table: a panel's source data, or the table's own files
# the non-CPR name of the table of the paper (shuai 2026-12-10: "host名字也update一下", with a list that gives the species): the GTDB species of the non-CPR
# sequences of the pair, the genus where GTDB names no species. The gene maps keep the label of the arc (the three drawn pairs have the same name either way).
for r in RIB_ALL:
    tx = {tuple(q["taxonomy"].split(";")[-2:]) for q in seqs if q["side"] == "non-CPR" and q["arc"] == r["nonCPR_arc_key"]}
    assert len(tx) == 1, (r["pair_id"], tx)
    g_, s_ = tx.pop()
    assert g_.startswith("g__") and s_.startswith("s__") and len(g_) > 3, (r["pair_id"], g_, s_)
    r["nonCPR_table_name"] = s_[3:] or g_[3:]
    assert r["nonCPR_table_name"].split()[0] == r["nonCPR_arc_label"].split()[0] or r["in_figure"] == "no", (r["pair_id"], r["nonCPR_table_name"], r["nonCPR_arc_label"])
# the tables of the paper: shuai 2026-12-10 asked for every pair, also those without indel evidence, marked None (nine pairs); shuai 2026-12-22 (his
# hand-edited table) took the two pairs without evidence (L6, L10) out again: TP = the pairs with indel evidence = the pairs of the figure (in_figure yes),
# in both modes; a pair whose CPR sequences belong to several ggKbase groups becomes one table pair per group (eight table pairs from seven pairs)
TP = [r for r in RIB_ALL if r["indel_evidence"] != "none"] if NT else RIB
assert {r["pair_id"] for r in TP} == {r["pair_id"] for r in RIB_ALL if r["in_figure"] == "yes"}
keep_t, keep_nc_t = {r["pair_id"] for r in TP}, {r["nonCPR_arc_key"] for r in TP}
write_csv(f"{D}/{NAME}_{TAB}.csv", TP)
write_csv(f"{D}/{NAME}_{TAB}_blocks.csv", [r for r in BLK_ if r["pair_id"] in keep_t])
write_csv(f"{D}/{NAME}_{TAB}_sequences.csv", [r for r in seqs if r["arc"] in (keep_t if r["side"] == "CPR" else keep_nc_t)])
# the table of the paper (shuai 2026-12-10: "Figure 5a 的表作为一个table，不放在figure了。表里加一列CPR的contig名字", and the column indel evidence:
# "有 reads支持也算，一条也算 ... CPR, non-CPR, both"; the evidence per side is in bench/fig5_pairs_indel_status.tsv and
# ladder/reports/fig5_pairs_indel_evidence_2026-12-10.md)
def known_mark(r):
    """known CPR hosts in the phylum of the pair's predicted host: of the same CPR class, of another, none (the rule of draw_table)"""
    phy = r["label_row2_nonCPR"]
    return ("same CPR class" if KNOWN.get((r["cpr_class"], phy)) else
            "another CPR class" if any(p_ == phy and c_ != r["cpr_class"] for (c_, p_) in KNOWN) else "none")


KM = {r["pair_id"]: known_mark(r) for r in RIB_ALL}
assert all(KM[k["pair_id"]] == k["known_host_in_phylum"] for k in KNOWN_ROWS)
# the phylum of the predicted host as "GTDB name/as published name" (shuai 2026-12-10: "host 名字用这个  For predicted host taxon, both gtdb and as published
# names are listed", with the list: Actinomycetota/Actinobacteria, Desulfobacterota, Ignavibacteria, Myxococcota/Myxococcus, Omnitrophota/Omnitrophica,
# Bacillota/Firmicutes, Methanosarcina flavescens (Archaea)). The strings are shuai's; a phylum that is not in the list stops the script.
PHYLUM_TEXT = {"Actinomycetota": "Actinomycetota/Actinobacteria", "Desulfobacterota": "Desulfobacterota", "Myxococcota": "Myxococcota/Myxococcus",
               "Bacillota": "Bacillota/Firmicutes", "Halobacteriota": "Halobacteriota (Archaea)", "Bacteroidota": "Bacteroidota/Ignavibacteria",
               "Omnitrophota": "Omnitrophota/Omnitrophica"}
HOST = "predicted host taxon"                                           # shuai 2026-12-10: "列名改成 predicted host taxon" (was "non-CPR")
# the CPR sequence of a row is the curated genome where the contig was curated (shuai 2026-12-10: "Uhrbacteria (probable) 这一列 CPR 用 curated 的版本"):
# madison_191009a_1315_L -> madison_191009a_CAIXDN01_H2 (CUR, read above). The gene map of the pair is drawn on the same genome.
assert SDD["lo"]["sequence"] == CUR[SDD["row"]["pair_id"]]["curated_sequence"], SDD["lo"]["sequence"]
# The two tables (shuai 2026-12-10: "表格按照这个格式，一个正文表格，一个附件表格。正文表格CPR contig 名字简洁点。加上 identity, shared block，还有indel
# evidence", then "按照表格的标准，每个contig是一个row，即使没有indel evidence的也可以放上。标记None"; the format is shuai's list: pair number, CPR contig, CPR
# group, predicted host taxon = name and phylum in one cell). The table of the text: one row per CPR CONTIG of the pairs with indel evidence (seven pairs, eight table pairs; shuai 2026-12-22), with a short contig name;
# "known CPR hosts in the phylum" and "habitat" are columns of the supplementary table, which has the full names and every sequence.
# indel evidence of a row: CPR = this contig (bench/fig5_cpr_contig_indel_evidence.tsv), host = the predicted host of the pair (the pair's indel_evidence in
# bench/fig5_pairs_indel_status.tsv: non-CPR or both), or both; no row is None (those pairs are out of the tables since 2026-12-22).
TCOLS = ("pair", "CPR contig", "CPR", HOST, "identity (%)", "shared block (kb)", "Indel evidence")      # shuai 2026-12-22: capital I of the header


def md_name(name, italic=True):
    """A taxon name in markdown: italic, except a GTDB placeholder epithet (sp002067585)."""
    w = name.split()
    k = next((i for i, x in enumerate(w) if re.fullmatch(r"sp\d+", x)), len(w))
    return " ".join(([f"*{' '.join(w[:k])}*"] if k and italic else w[:k]) + w[k:])


def short_name(seq):
    """The contig name of the table of the text: the sequence id without the date code of a Madison sample (madison_191009a_106_C -> madison_106_C);
    a curated genome has the name of bench/fig5_curated_cpr_genomes.tsv, which ends in _C as every circular sequence (shuai 2026-12-10: "有_C")."""
    cur = {c["curated_sequence"]: c["table_name"] for c in CUR.values()}
    return cur.get(seq) or re.sub(r"^(madison)_\d{6}[a-z]_", r"\1_", seq)


# a mark at the upper right of the predicted host (shuai 2026-12-10: "把 known CPR hosts，如果known加在host的右上角的星号"): asterisk = the phylum has
# experimentally shown hosts of CPR bacteria, of the same class or of another (one mark for both, shuai: "统一成星号"; which of the two is a column of
# the supplementary table)
# shuai 2026-12-22 (his hand-edited table): the mark only where the phylum has experimentally shown hosts of the SAME CPR class (was: of the same or of
# another class, one mark for both, 2026-12-10)
KMARK = {"same CPR class": "*", "another CPR class": "", "none": ""}
# the species label of the CPR column, where shuai wrote one (2026-12-22): sp. 1 and sp. 2 mark different species of one lineage (the Saccharibacteria of
# pairs 1 and 2, DAISWL01 and CAZWBG01; the two Nomurabacteria of pair 5). The GTDB genus in parentheses (2026-12-11) is no longer written in the column;
# the supplementary table keeps the GTDB taxonomy. Separate from CPR_NAME_SUFFIX, which is the name drawn in the figure.
CPR_TABLE_SP = {"madison_191009a_106_C": " (sp. 1)", "madison_210120a_413_C": " (sp. 2)", "madison_210127a_74_C": " (sp. 2)",
                "wwtp_slu1_192_C": " (sp. 1)", "wwtp_slu2_4679_C": " (sp. 1)"}
# the shared block (kb) shuai wrote by hand (2026-12-22), over the computed one: the length of the element, not the aligned length of the insertion allele
# (wwtp_slu1_192_C, computed 9.2), and a lower bound where the contig ends inside the element (pig_1_16239_L)
BLOCK_HAND = {"wwtp_slu1_192_C": "9.6", "pig_1_16239_L": "\u22652.9"}
SHORT, TROWS, TGROUPS, NPAIR = {}, [], {}, 0
for r in TP:
    ids = sorted(r["cpr_sequence_ids"].split(","))
    # one table pair per ggKbase group of the pair's CPR sequences, in the order of the first sequence (sorted ids) of each group (shuai 2026-12-22: L4 =
    # Katanobacteria + Nomurabacteria -> table pairs 4 and 5)
    grp_order = list(dict.fromkeys(GROUP_SEQ[i] for i in ids))
    TGROUPS[r["pair_id"]] = [(NPAIR + k, g_, [i for i in ids if GROUP_SEQ[i] == g_]) for k, g_ in enumerate(grp_order, 1)]
    NPAIR += len(grp_order)
    r["table_pair_number"] = ", ".join(str(n) for n, _, _ in TGROUPS[r["pair_id"]])
    assert r["indel_evidence"] in ("CPR", "non-CPR", "both"), (r["pair_id"], r["indel_evidence"])     # no pair without evidence (shuai 2026-12-22)
    host_ev = r["indel_evidence"] in ("non-CPR", "both")
    cpr_ev = {i: CEV[(r["pair_id"], i)]["cpr_side_indel"] for i in ids}
    assert set(cpr_ev.values()) <= {"yes", "no"}, (r["pair_id"], cpr_ev)
    assert (r["indel_evidence"] in ("CPR", "both")) == ("yes" in cpr_ev.values()), (r["pair_id"], r["indel_evidence"], cpr_ev)
    c = CUR.get(r["pair_id"])
    tno = {i: n for n, _, gi in TGROUPS[r["pair_id"]] for i in gi}
    for i in ids:
        seq = c["curated_sequence"] if c and c["contig"] == i else i           # the curated genome stands for its contig
        bb = [b for b in BLK_ if b["pair_id"] == r["pair_id"] and b["cpr_sequence"] == i]
        SHORT[(r["pair_id"], seq)] = short_name(seq)
        TROWS.append({"pair": str(tno[i]), "CPR contig": SHORT[(r["pair_id"], seq)], "CPR": GROUP_SEQ[i] + CPR_TABLE_SP.get(i, ""), HOST: r["nonCPR_table_name"],
                      "_phylum": PHYLUM_TEXT[r["label_row2_nonCPR"]], "identity (%)": f"{max(float(b['identity']) for b in bb) * 100:.2f}",
                      "shared block (kb)": BLOCK_HAND.get(i) or f"{max(int(b['block_length']) for b in bb) / 1000:.1f}",
                      "Indel evidence": {(True, True): "both", (True, False): "CPR", (False, True): "host", (False, False): "None"}[(cpr_ev[i] == "yes", host_ev)],
                      "_italic": r["nonCPR_arc_italic"] == "TRUE", "_mark": KMARK[KM[r["pair_id"]]],
                      # a dagger at the contig whose element lies at the contig end with one junction read (shuai 2026-12-10: "那把这个 dagger mark加到pig那里";
                      # column one_junction_only of the contig evidence table: pig_1_16239_L, the one such contig left after the curation and the extension)
                      "_dagger": "\u2020" if CEV[(r["pair_id"], i)]["one_junction_only"] == "yes" else ""})
    r["cpr_table_sequence"] = c["curated_sequence"] if c else r["cpr_ggkbase_group_sequence"]
assert all(t["Indel evidence"] != "None" for t in TROWS)
assert len({t["CPR contig"] for t in TROWS}) == len(TROWS) and all(re.search(r"_[CL]$", t["CPR contig"]) for t in TROWS)
write_csv(f"{D}/{NAME}_{TAB}.csv", TP)                                   # again, with the pair number of the table
with open(f"{D}/Table_cpr_host_pairs.tsv", "w") as fh:
    fh.write("\t".join(TCOLS) + "\n" + "".join("\t".join((f"{t[c]}, {t['_phylum']}{t['_mark']}" if c == HOST else t[c] + t["_dagger"] if c == "CPR contig" else t[c]) for c in TCOLS) + "\n" for t in TROWS))
with open(f"{D}/Table_cpr_host_pairs.md", "w") as fh:
    fh.write("| " + " | ".join(TCOLS) + " |\n|" + "---|" * len(TCOLS) + "\n")
    for t in TROWS:
        fh.write("| " + " | ".join((f"{md_name(t[c], t['_italic'])}, {t['_phylum']}" + (f"<sup>{t['_mark'].replace('*', '&ast;')}</sup>" if t["_mark"] else "")
                                    if c == HOST else t[c] + (f"<sup>{t['_dagger']}</sup>" if t["_dagger"] else "") if c == "CPR contig" else f"**{t[c]}**" if c == "Indel evidence" and t[c] == "both" else t[c]) for c in TCOLS) + " |\n")
    # footer: shuai 2026-12-22, his hand-edited text (the CUR table notes stay as they were)
    fh.write("\nOne row per CPR sequence that carries the element (_C, circular; _L, linear; "
             + "; ".join(c["table_note"] for c in CUR.values() if c["pair_id"] in keep_t) + "; \u2020, the element is at the end of the contig, where reads confirm only one of its two junctions, "
             "so the shared block is at least as long as given); full names and the sequences of the predicted hosts in Supplementary Table X. CPR: the lineage; sp. 1 and sp. 2 "
             "mark different species of one lineage. For the predicted host taxon, both the GTDB and the as published names are listed; &ast;, the phylum includes experimentally "
             "shown hosts of CPR bacteria of the same class. Identity and shared block: of the most identical block of the sequence. Indel evidence: the side (host or both) on "
             "which the element is present in some reads and absent in others (a Finddel insertion or deletion that equals the element, or at least one read that joins the two "
             "flanks of the element).\n")

# the supplementary table: every CPR and predicted host sequence of the pairs, with the position of the shared block (from the blocks table: the span over
# the blocks of the pair on that sequence). A CPR sequence of another ggKbase group than its row keeps its own group here (wwtp_slu1_18528_L, Katanobacteria).
SCOLS = ("pair", "side", "sequence", "name in Table X", "taxon", "sample", "habitat", "sequence type", "length (bp)", "shared block start", "shared block end",
         "shared block in the assembled sequence", "known CPR hosts in the phylum of the predicted host", "GTDB taxonomy")
SQ = {(q["side"], q["sequence_id"]): q for q in seqs}
SROWS = []
for r, (tno_, _, gids) in [(r, g_) for r in TP for g_ in TGROUPS[r["pair_id"]]]:
    c = CUR.get(r["pair_id"])
    # the blocks of THIS table pair: the CPR sequences of its ggKbase group only (the predicted host of a split pair is listed under each of its table pairs,
    # with the span of the blocks of that group's sequences; shuai 2026-12-22)
    blk = [b for b in BLK_ if b["pair_id"] == r["pair_id"] and b["cpr_sequence"] in gids]
    com = {"pair": str(tno_), SCOLS[12]: KM[r["pair_id"]]}
    if c and c["contig"] in gids:                                                              # the curated genome: its own row, before the contig it was curated from
        q = SQ[("CPR", c["contig"])]
        SROWS.append({**com, "side": "CPR", "taxon": GROUP_SEQ[c["contig"]], "sequence": c["curated_sequence"], "name in Table X": SHORT[(r["pair_id"], c["curated_sequence"])],
                      "sample": q["sample"], "habitat": r["cpr_arc_environment"], "sequence type": c["type_text"],
                      "length (bp)": c["length"], "shared block start": c["block_start"], "shared block end": c["block_end"],
                      "shared block in the assembled sequence": "yes", "GTDB taxonomy": q["taxonomy"], "_italic": False})
    for side, ids in (("CPR", gids), ("predicted host", sorted(r["nonCPR_sequence_ids"].split(",")))):
        kq, kb = ("cpr_sequence", "cpr_block") if side == "CPR" else ("host_sequence", "host_block")
        for i in ids:
            q, bb = SQ[("CPR" if side == "CPR" else "non-CPR", i)], [b for b in blk if b[kq] == i]
            assert bb, (r["pair_id"], i)
            st, en = min(int(b[f"{kb}_start"]) for b in bb), max(int(b[f"{kb}_end"]) for b in bb)
            inasm = {b["cpr_block_in_assembly"] for b in bb} if side == "CPR" else {"yes"}
            assert len(inasm) == 1 and (inasm == {"no"}) == (st == en), (r["pair_id"], i, inasm, st, en)
            SROWS.append({**com, "side": side, "taxon": GROUP_SEQ[i] if side == "CPR" else r["nonCPR_table_name"], "sequence": i,
                          "_phylum": "" if side == "CPR" else PHYLUM_TEXT[r["label_row2_nonCPR"]],
                          "name in Table X": SHORT.get((r["pair_id"], i), "") if side == "CPR" else "", "sample": q["sample"],
                          "habitat": r["cpr_arc_environment" if side == "CPR" else "nonCPR_arc_environment"], "sequence type": q["type"].replace("_", " "),
                          "length (bp)": q["length"], "shared block start": str(st), "shared block end": str(en),
                          "shared block in the assembled sequence": "yes" if inasm == {"yes"} else "no (insertion site)", "GTDB taxonomy": q["taxonomy"],
                          "_italic": side != "CPR" and r["nonCPR_arc_italic"] == "TRUE"})
assert sum(bool(t["name in Table X"]) for t in SROWS) == len(TROWS) and len({(t["pair"], t["side"], t["sequence"]) for t in SROWS}) == len(SROWS)
tax_ = lambda t, md: (md_name(t["taxon"]) if md and t["_italic"] else t["taxon"]) + (f", {t['_phylum']}" if t.get("_phylum") else "")   # noqa: E731
with open(f"{D}/Table_supp_cpr_host_pair_sequences.tsv", "w") as fh:
    fh.write("\t".join(SCOLS) + "\n" + "".join("\t".join((tax_(t, False) if c == "taxon" else t[c]) for c in SCOLS) + "\n" for t in SROWS))
with open(f"{D}/Table_supp_cpr_host_pair_sequences.md", "w") as fh:
    fh.write("| " + " | ".join(SCOLS) + " |\n|" + "---|" * len(SCOLS) + "\n")
    for t in SROWS:
        fh.write("| " + " | ".join((tax_(t, True) if c == "taxon" else t[c]) for c in SCOLS) + " |\n")
print(f"table: {len(TROWS)} rows; supplementary table: {len(SROWS)} rows ({sum(t['side'] == 'CPR' for t in SROWS)} CPR, {sum(t['side'] != 'CPR' for t in SROWS)} predicted host)")
print("non-CPR names of all pairs:", "; ".join(f"{r['pair_id']} {r['nonCPR_table_name']}" for r in RIB_ALL))
write_csv(f"{D}/{NAME}_backup_all_pairs.csv", RIB_ALL)
write_csv(f"{D}/{NAME}_backup_all_pairs_blocks.csv", BLK_)
write_csv(f"{D}/{NAME}_backup_all_pairs_sequences.csv", seqs)
for pn in ("b", "c", "d"):
    rows = list(src[pn])
    if pn == "d":
        rows += [dict(pair="L7", feature="gene name not drawn", track="upper", sequence=SDD["up"]["sequence"], start=c["g"]["contig_start"], end=c["g"]["contig_end"], cls=c["g"]["class"],
                      label=c["lab"], label_drawn=0, text_placed=f"dropped: name height {c['ext']:.1f} mm over the limit" if c["ext"] > HMAX_D - RISE - GH - 0.4 else "dropped: no place within the shift limit")
                 for c in SDD["dropped"]]
    write_csv(f"{D}/{NAME}_source_data_{LET[pn]}.csv", rows)
write_csv(f"{D}/{NAME}_source_data_key_and_scales.csv", KEYROWS)

nm_d = sorted(SDD["names"], key=lambda c: c["x"])
print(f"page {W:.0f} x {H:.1f} mm; table + footnotes {Y_A_END:.1f} mm ({N_FOOT} footnote line(s)); b/c row {Y_BC:.1f}-{YL_BC + 7.2:.1f} mm; d {Y_D:.1f}-{YL_D + 7.2:.1f} mm; key to {H:.1f} mm")
print(f"scale b, c: {SC_BC * 1000:.3f} mm/kb (flank {FL_BC} bp each side); scale d: {SC_D * 1000:.3f} mm/kb (flank {FL_D} bp); name bands b/c {GLAB_BC:.1f} mm, d {GLAB_D:.1f} mm")
print("b names:", ", ".join(c["lab"] for c in SB["names"]))
print("c names:", ", ".join(c["lab"] for c in SCC["names"]))
print(f"d names drawn ({len(nm_d)}):", ", ".join(c["lab"] for c in nm_d))
print(f"d names dropped ({len(SDD['dropped'])}):", ", ".join(c["lab"] for c in sorted(SDD["dropped"], key=lambda c: c["x"])))
print("d band texts:", "; ".join(f"{p['piece']}: {' | '.join(p['place'][0])} [{p['place'][3]}]" for p in pcs))
print("gene map column:", ", ".join(f"{r['cpr_ggkbase_group']} / {r['nonCPR_arc_label']} -> {r['gene_map_panel']}" for r in RIB if r["gene_map_panel"]))
print("font sizes:", sorted(sizes), "; text boxes tested:", len(polys))
if a.repo_copy:
    os.makedirs(a.repo_copy, exist_ok=True)
    FL_ = ([f"{NAME}_source_data_{x}.csv" for x in ("a", "b", "c", "key_and_scales")] + [f"{NAME}_table_pairs{x}.csv" for x in ("", "_blocks", "_sequences", "_known_hosts")]
           + ["Table_cpr_host_pairs.tsv", "Table_cpr_host_pairs.md", "Table_supp_cpr_host_pair_sequences.tsv", "Table_supp_cpr_host_pair_sequences.md"]) if NT else [f"{NAME}_source_data_{x}.csv" for x in ("a", "a_blocks", "a_sequences", "a_known_hosts", "b", "c", "d", "key_and_scales")]
    for f in [f"{NAME}.pdf", f"{NAME}.png"] + FL_:
        shutil.copy(f"{D}/{f}", f"{a.repo_copy}/{f}")
    shutil.copytree(SD, f"{a.repo_copy}/source_data", dirs_exist_ok=True)
