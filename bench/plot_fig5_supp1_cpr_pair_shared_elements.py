#!/usr/bin/env python
"""Figure 5, supplement 1 (paper_final_v2): LSR elements shared by CPR genomes of different lineages, as sites on the genomes.

An overview (shuai 2026-12-06: "不用画这么具体，就画两个genome，然后把这些元件在genome上可视化一下"): each genome is one bar, all to ONE scale,
drawn open at position 1; a tick marks the site of each shared element, a line joins the sites of one element in two genomes. At
each tick the tRNA gene at the site (slanted above the first genome, beside the tick of a middle genome, under the last genome);
under the last genome also, per element, the aligned length and the nucleotide identity. A dashed line = related at the LSR end only.
 a  two genomes of different lineages from one wastewater treatment plant: a Nomurabacteria genome (genus UBA5272, wwtp_slu2_4679_C)
    and a Microgenomates genome (genus WARW01, wwtp_slu3_3359_C; lineage = ggKbase group since 2026-12-18, bench/cpr_names.py). Five elements (E1 to E5 of
    ladder/reports/lsr_pair_shared_elements_2026-11-16.md): E1, 4,595 bp, a Finddel insertion in both, and four found in the reads of
    both (E2 at E1's own site: one line, two rows of numbers; E3; E4, dashed; E5). Read from --sup (the tables of
    bench/plot_cpr_microthrix_element_synteny.py, now in the backup of 2026-12-04, and bench/lsr_pair_shared_elements.py):
    tracks.tsv / element_identity.tsv (panel b = E1), panel_c_tracks.tsv / panel_c_element_identity.tsv (E2 to E5).
 b  (shuai 2026-12-06: "把这个也画到补充图里") the one other LSR element of the release that Finddel records in CPR genomes of more
    than one genus: element cluster R22140 of Figure 2's events table (clusters at 0.95 identity / 0.80 coverage; among the 359 CPR
    LSR elements, 2 have records in two or more genera: R24830 = E1 of panel a, and this one). 3.25 kb at the 3' end of a tRNA-Leu
    gene in three Saccharimonadia genomes of three genera and two unrelated datasets (activated sludge of the Madison plant; effluent
    of the plant of PRJEB83306), an indel in each (two deletion records, one insertion record). Read: the three records of the
    release (--release: complete_indels_ge500bp.tsv for the sites, .fna for the sequences), the tRNA at the site from records.tsv of
    --sides; the pairwise identities are computed here (minimap2 -cx asm20 on the three record sequences: NM over the alignment
    block). The text under the last genome gives the element length and the lowest of the three pairwise identities.
Style since 2026-12-09: every text 7 pt, panel letters 9 pt bold, Arial (bench/paper_fonts.py; asserted before saving); the page was
re-laid out for it (spacing, bar distance, page height), the content is unchanged.
The gene maps of the five elements of panel a were this script's output until git 4baea8d.
Since 2026-12-14 (shuai: "Make the genome reverse then, so the shared elements are clear. in this figure, mark which one is indel, if it is
indel in one genome, use a dashed square to mark it"): (1) one genome of panel a is drawn reverse-complemented (--reverse, default the
upper one): the four sites lie in mirrored order on the two assemblies, so the lines crossed; both assemblies have dnaA on the + strand, a
circular genome has no orientation of its own and the two classes share no gene order, the choice is one of display only (the source data
keep the assembly coordinates and name the orientation drawn). (2) A dashed box around a tick = the element is an indel in that genome, i.e.
Finddel has a record of it there: panel a from INDEL_A (insertion records of the release VCFs of the two genomes, checked here against the
site; E3 in WARW01 is a LOWER_BOUND insertion, its size not bridged), panel b all three records. Not boxed in panel a: E3 in UBA5272 (the
assembled copy, no read without it), E2 / E5 (one junction read each side at most), E4 (one spanning read in UBA5272, below the support of
a record; the INS_42 at the WARW01 site is a relative, not this element) and the second allele INS_27_a1 at the E1 site of WARW01.
(3) Under the tRNA-Ser site only the numbers of E1 are written, "4.6 kb, 100 %" (NO_TEXT: E2's row "4.9 kb, 99.98 %" is not drawn; E2 stays in
the source data). From 2026-12-14 to 2026-12-21 it was the other way round (shuai then: "this one, just leave the 99.98% one"), so that the dashed
boxes of the site, which are E1's insertion records, stood over the numbers of E2, an allele with one junction read on each side and no record;
the Results then read "the 4.9 kb element occurs as an indel in both genomes". shuai 2026-12-21: "改成 4.6 kb, 100 %，图和图注都改". An element
without a single difference is written "100 %", not "100.00 %" (pct_text).
(4) E4 (the 1.8 kb block at tRNA-Asn, related at the LSR end only) is not drawn (DROP; shuai: "then remove the 1.8kb block"); no dashed line is
left, so its key entry is gone; E4 is not in source data a any more (its rows are in source_data/panel_c_tracks.tsv and _element_identity.tsv).
(5) Since 2026-12-28 (shuai, after the Results called one element "9.2 kb" in one sentence and "9.6 kb" in the next: "mark it is 9.6 kb and 9.2
alignment length"): under E3 the label is "9.6 kb (9.2 kb aligned), 95.76 %" (FULL_LEN, num_text): the element is 9,578 bp in UBA5272 and 9,626 bp in
WARW01, 9,170 columns of the two align, and panel c and the caption name it by its length, 9.6 kb. The other labels stay "aligned length, identity":
E1 has one number either way (4,595 bp, 4,591 aligned), and the 3.2 kb of E5 is the shared block of two elements of different length (5.4 and 4.7 kb).

--order sacchari_first (shuai 2026-12-21: "换一下 a b顺序"; the paper figure since then): the Saccharibacteria panel on top as a, the pair under it as b.
The text above and the comments below say "panel a" for the pair and "panel b" for the Saccharibacteria genomes, the letters of the default order.

--gene-maps (2026-12-21, shuai: "画，作为这张补充图的 c 面板"): a panel c under the last panel, the gene maps of the three elements that panels a and b box
as indels, one row each, ONE scale (bp per mm), each with 1 kb of flank on both sides (genes reaching out of the window are clipped), the element
boundaries as dashed lines, every row oriented with the LSR gene and the tRNA at the right: (1) the 3.2 kb element R22140 in the Saccharibacteria
genome madison_200702b_2901_C (record findel_DEL_14; genes = context_genes.tsv of --sides, relative to the element; the tRNA-Leu(GAG) at the site
from empty_trna.tsv, which holds the tRNA of the 600 bp window of the genome WITHOUT the element, junction at 300 | 301, so element position =
window position - 300; Pfam 36 of the element's proteins by hmmsearch --cut_ga, run here); (2) E1 and (3) E3 in the Nomurabacteria genome wwtp_slu2_4679_C
(the tables of --sup; E3 of the Microgenomates genome has split genes and is not drawn). Without the option the figure is unchanged, pixel for pixel.
Source data: <NAME>_source_data_c.csv (one row per drawn feature), source_data/panel_c_r22140_pfam.domtbl.

--key-in-panel (2026-12-21, shuai: "图里去掉scale anno，legend放在b的右边空白，compact"; with --gene-maps): the key leaves the foot of the page for the
blank at the right of the pair's first genome (two columns under the line entry, its last row level with that genome's bar), and the two scale
bars (100 kb of the genome panels, 1 kb of panel c) are not drawn: every genome bar carries its length, every gene map its element's length, and
source data c holds bp_per_mm. The page ends under the last gene map. The script asserts that the key touches no text, line or patch drawn
before it. Without the option the figure is unchanged, pixel for pixel.

Source data (beside the figure): <NAME>_source_data_a.csv and _b.csv (one row per element and genome: site, tRNA, lengths, identity,
read support, x of the tick), _b_pairwise_identity.csv; the rows read from the release tables are copied to source_data/.
Run: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig5_supp1_cpr_pair_shared_elements.py [--fig-dir DIR] [--sup DIR]
       [--release DIR] [--sides DIR] [--repo-copy DIR]
"""
import argparse
import csv
import itertools
import os
import shutil
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_gene_map_common as GMC  # noqa: E402
import cpr_names  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default=f"{F}/bench/figures/fig5_supp1_cpr_pair_shared_elements_2026-12-06_compact")
ap.add_argument("--sup", default=f"{HERE}/figures/paper_final_v2/fig5_lsr_host/source_data/Fig3_supp2_supp3_shared_lsr_elements")
ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-12-13")
ap.add_argument("--sides", default=f"{F}/release/indel_mobility_gene_2026-12-13_sides")
ap.add_argument("--reverse", choices=("upper", "lower", "none"), default="upper", help="the genome of panel a drawn reverse-complemented")
ap.add_argument("--minimap2", default="/home/shuaiw/miniconda3/envs/finddel/bin/minimap2")
ap.add_argument("--samtools", default="/home/shuaiw/miniconda3/envs/finddel/bin/samtools")
ap.add_argument("--repo-copy", default="", help="also copy the figure and its source data to this folder")
ap.add_argument("--order", choices=("pair_first", "sacchari_first"), default="pair_first",
                help="pair_first (the figure until 2026-12-21): a = the Nomurabacteria / Microgenomates pair, b = the three Saccharibacteria genomes. "
                     "sacchari_first (shuai 2026-12-21: '换一下 a b顺序'): a = the three Saccharibacteria genomes on top, b = the pair under them; every "
                     "output file that carries a panel letter follows (source_data_a / _b, panel_<letter>_..., records_panel_<letter>_...)")
ap.add_argument("--gene-maps", action="store_true", help="panel c: the gene maps of the three indel elements (R22140, E1, E3); see the docstring")
ap.add_argument("--key-in-panel", action="store_true",
                help="with --gene-maps: the key stands in the blank at the right of the pair's first genome, in two columns, the two scale bars "
                     "are not drawn and the page ends under the last gene map (shuai 2026-12-21); see the docstring")
ap.add_argument("--hmmsearch", default="/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmsearch")
ap.add_argument("--pfam", default="/shared/db/pfam/36/Pfam-A.hmm")
a = ap.parse_args()
assert a.gene_maps or not a.key_in_panel, "--key-in-panel needs --gene-maps"
LP, LS = ("a", "b") if a.order == "pair_first" else ("b", "a")                    # the letter of the pair's panel, of the Saccharibacteria panel
NAME = "fig5_supp1_cpr_pair_shared_elements"
D = a.fig_dir
SD = f"{D}/source_data"
os.makedirs(SD, exist_ok=True)
import paper_fonts as PF  # noqa: E402
PF.use_paper_font()
INK, MUTED, TRNA_C, ELC = "#222222", "#666666", "#117733", GMC.LSR[1]
GA, GB = "wwtp_slu2_4679_C", "wwtp_slu3_3359_C"                                  # panel a: upper genome, lower genome
FLIP = {"upper": {GA}, "lower": {GB}, "none": set()}[a.reverse]                   # genomes drawn reverse-complemented
INDEL_A = {("E1", GA): "findel_INS_11", ("E1", GB): "findel_INS_28_a2", ("E3", GB): "findel_INS_48"}   # panel a: the Finddel record of the element in the genome
NO_TEXT = {"E2"}                                                                  # shuai 2026-12-21: at the tRNA-Ser site only E1's numbers are written, the element of the boxes (docstring (3); E2 from 2026-12-14 on)


def pct_text(i):
    """the identity as it is written under a site: '100 %' for an element without a difference, two decimals otherwise"""
    return "100 %" if i["diff"] == 0 else f"{i['pct']:.2f} %"
FULL_LEN = {"E3"}                                                                 # shuai 2026-12-28: under E3 the element length is written before the aligned length (docstring (5))


def num_text(e):
    """the numbers of an element under its site: 'aligned length, identity'; for an element of FULL_LEN 'element length (aligned length aligned), identity'"""
    al = f"{IDN[e]['aligned'] / 1000:.1f} kb"
    if e not in FULL_LEN:
        return f"{al}, {pct_text(IDN[e])}"
    kb = {f"{E[e][g]['element_bp'] / 1000:.1f} kb" for g in (GA, GB)}
    assert len(kb) == 1 and kb != {al}, (e, kb, al)                              # ONE length for the two copies at this precision, and not the aligned length
    return f"{kb.pop()} ({al} aligned), {pct_text(IDN[e])}"
DROP = {"E4"}                                                                     # shuai 2026-12-14 ("then remove the 1.8kb block"): not drawn (only 1.8 kb at the LSR end is shared, at 92.75 %: the LSR gene and one small ORF)
LSR_END_ONLY = {"E4"}                                                            # related at the LSR end only, the cargo differs (the report; 1,765 bp aligned of 5.3 / 4.6 kb)
PB = ["madison_200702b_2901_C|findel_DEL_14", "ww_eff1_2306_C|findel_DEL_20", "ww_eff3_213_C|findel_INS_11"]   # panel b: the records of cluster R22140, top to bottom
HABITAT = {"sludge_wwtp": "wastewater sludge", "sludge_madison": "activated sludge", "wastewater_effluent": "wastewater effluent"}
W, XT, XR, BAR = 183.0, 49.0, 11.0, 2.2                                          # page width, start of the genome bars, right margin, bar height (mm)
FS, FSS = PF.TEXT_PT, PF.TEXT_PT


def tsv(path, copy=True):
    if copy:
        shutil.copy(path, f"{SD}/{os.path.basename(path)}")
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rows_of(path, col, keys, out):
    """The rows of a large release table whose column col is in keys; they are written to source_data/out."""
    with open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        rows = [r for r in rd if r[col] in keys]
        head = rd.fieldnames
    assert {r[col] for r in rows} == set(keys), (path, sorted(set(keys) - {r[col] for r in rows}))
    with open(f"{SD}/{out}", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=head, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return rows


GIDS = [GA, GB] + [u.split("|")[0] for u in PB]
GEN = {r["genome_id"]: r for r in rows_of(f"{a.release}/genomes.tsv", "genome_id", GIDS, "genomes_rows_read.tsv")}
LEN = {g: int(GEN[g]["genome_length"]) for g in GIDS}
assert all(g.endswith("_C") for g in GIDS)                                        # circular contigs

# ---- panel a: E1 from the insertion records (panel b of the old tables), E2 to E5 from the read-built alleles
E = {}                                                                            # element -> genome -> dict
for t in (r for r in tsv(f"{a.sup}/tracks.tsv") if r["panel"] == "b"):
    e0 = int(t["element_start_in_window"])
    site = int(t["window_start"]) + e0 - 2 if t["orientation_drawn"] == "as in the genome" else int(t["window_end"]) - (e0 - 1)   # base before the insertion
    E.setdefault("E1", {})[t["genome_id"]] = dict(site=site, element_bp=int(t["element_bp"]), trna="", support=t["read_evidence"], status="insertion record")
i1 = [r for r in tsv(f"{a.sup}/element_identity.tsv") if r["panel"] == "b"]
assert len(i1) == 1
IDN = {"E1": dict(aligned=int(i1[0]["aligned_columns"]), diff=int(i1[0]["differences"]), pct=float(i1[0]["identity_percent"]))}
for t in tsv(f"{a.sup}/panel_c_tracks.tsv"):
    nr = [int(t[f"reads_{s}_own"]) + int(t[f"reads_{s}_other"]) for s in ("left", "right", "span")]
    E.setdefault(t["element"], {})[t["genome_id"]] = dict(
        site=int(t["site_contig_pos"]), element_bp=int(t["element_bp"]), trna=t["trna_at_site"].split(" ")[0] if t["trna_at_site"].startswith("tRNA") else "",
        support=f"junction reads left / right {nr[0]} / {nr[1]}" + (f", spanning {nr[2]}" if nr[2] else ""), status=t["status"])
for r in tsv(f"{a.sup}/panel_c_element_identity.tsv"):
    IDN[r["element"]] = dict(aligned=int(r["aligned_columns"]), diff=int(r["differences"]), pct=float(r["identity_percent"]))
ELS = sorted(E)
assert ELS == ["E1", "E2", "E3", "E4", "E5"] and all(set(E[e]) == {GA, GB} for e in ELS), ELS
for g in (GA, GB):                                                                # E1 and E2 are two alleles of ONE site; E1 takes the site's tRNA from E2
    assert abs(E["E1"][g]["site"] - E["E2"][g]["site"]) <= 10, (g, E["E1"][g]["site"], E["E2"][g]["site"])
    E["E1"][g]["trna"] = E["E2"][g]["trna"]
SITES = {}                                                                        # elements at one site in both genomes: first element -> [elements]
for e in ELS:
    k = next((k for k in SITES if all(abs(E[k][g]["site"] - E[e][g]["site"]) <= 10 for g in (GA, GB))), e)
    SITES.setdefault(k, []).append(e)
assert list(SITES.values()) == [["E1", "E2"], ["E3"], ["E4"], ["E5"]], SITES
VREC = {}                                                                         # (element, genome) -> the VCF record of INDEL_A
for (e, g), rid in INDEL_A.items():
    with open(f"{a.release}/{GEN[g]['vcf']}") as fh:
        f = next(l for l in fh if not l.startswith("#") and l.split("\t", 3)[2] == rid).rstrip("\n").split("\t")
    info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
    assert info["SVTYPE"] == "INS" and abs(int(f[1]) - E[e][g]["site"]) <= 10 and int(info["SUPPORT"]) >= 2, (e, g, f[:3], info["SVTYPE"])
    VREC[(e, g)] = dict(record_uid=f"{g}|{rid}", pos=int(f[1]), filter=f[6], svlen=int(info["SVLEN"]), support=int(info["SUPPORT"]), af=float(info["AF"]))
with open(f"{SD}/panel_{LP}_indel_records.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["element", "genome_id"] + list(next(iter(VREC.values()))), delimiter="\t")
    w.writeheader()
    w.writerows(dict(element=e, genome_id=g, **v) for (e, g), v in VREC.items())
GROUPS_A = []
for k, els in SITES.items():
    if set(els) <= DROP:
        continue
    assert not set(els) & DROP, els
    dashed = set(els) <= LSR_END_ONLY
    assert dashed or not (set(els) & LSR_END_ONLY), els
    GROUPS_A.append(dict(site={g: E[k][g]["site"] for g in (GA, GB)}, trna={g: E[k][g]["trna"] for g in (GA, GB)}, dashed=dashed, els=els,
                         indel={g: [e for e in els if (e, g) in VREC] for g in (GA, GB)},
                         texts=[num_text(e) for e in els if e not in NO_TEXT]))

# ---- panel b: the three records of one element cluster
REC = {r["record_uid"]: r for r in rows_of(f"{a.release}/complete_indels_ge500bp.tsv", "record_uid", PB, f"records_panel_{LS}_release.tsv")}
SID = {r["record_uid"]: r for r in rows_of(f"{a.sides}/records.tsv", "record_uid", PB, f"records_panel_{LS}_sides.tsv")}
assert all(SID[u]["class_in_element"] == "LSR" and SID[u]["tRNA_junction_class"] == "3prime_end_of_tRNA" for u in PB), [SID[u]["tRNA_junction_class"] for u in PB]
with open(f"{SD}/panel_{LS}_ids.txt", "w") as fh:
    fh.write("\n".join(PB) + "\n")
with open(f"{SD}/panel_{LS}_records.fa", "w") as fh:
    subprocess.run([a.samtools, "faidx", f"{a.release}/complete_indels_ge500bp.fna", "-r", f"{SD}/panel_{LS}_ids.txt"], check=True, stdout=fh)
paf = subprocess.run([a.minimap2, "-cx", "asm20", f"{SD}/panel_{LS}_records.fa", f"{SD}/panel_{LS}_records.fa"], check=True, capture_output=True, text=True).stdout
PAIR = {}
for l in paf.splitlines():
    f = l.split("\t")
    if f[0] == f[5]:
        continue
    nm = int(next(x for x in f[12:] if x.startswith("NM:i:"))[5:])
    assert f[4] == "+" and int(f[3]) - int(f[2]) >= 0.99 * int(f[1]) and int(f[8]) - int(f[7]) >= 0.99 * int(f[6]), l[:120]   # the whole record aligns
    PAIR[tuple(sorted((f[0], f[5]), key=PB.index))] = dict(block=int(f[10]), differences=nm, identity_percent=round(100 * (1 - nm / int(f[10])), 3))
assert set(PAIR) == set(itertools.combinations(PB, 2)), sorted(PAIR)
GPB = [u.split("|")[0] for u in PB]
LOW = min(p["identity_percent"] for p in PAIR.values())
bp_b = [int(REC[u]["event_bp"]) for u in PB]
GROUPS_B = [dict(site={u.split("|")[0]: int(REC[u]["start"]) for u in PB}, trna={u.split("|")[0]: SID[u]["tRNA"] for u in PB}, dashed=False, els=["R22140"],
                 indel={u.split("|")[0]: ["R22140"] for u in PB if REC[u]["type"] in ("INS", "DEL")},
                 texts=[f"{sum(bp_b) / len(bp_b) / 1000:.1f} kb, ≥ {LOW:.2f} %"])]

# ---- panel c (--gene-maps): the gene maps of the three indel elements, one row each, one scale
KCOL = {"LSR": GMC.LSR[1], "defense": GMC.CCOL["defense / restriction-modification"], "regulation": GMC.CCOL["regulation"],
        "replication / repair": GMC.CCOL["replication / repair / nucleic-acid enzyme"], "other annotated": GMC.OTHER[1], "unknown": GMC.HYP[1],
        "flanking gene": GMC.HOST[1]}                                             # the class names of the key = KNAME of plot_fig5_lsr_host.py
KFULL = {"LSR": GMC.LSR[0], "defense": "defense / restriction-modification", "regulation": "regulation", "replication / repair": "replication / repair / nucleic-acid enzyme",
         "other annotated": "other annotated", "unknown": "unknown", "flanking gene": "flanking gene"}
KLONG = {"LSR": "large serine recombinase"}                                           # the key text of the LSR class (as Figure 5)
GNAME = {"LSR": "LSR", "CfrBI restriction enzyme": "CfrBI REase", "N6/N4 MTase": "N6/N4 MTase", "HTH": "HTH", "Res (type III)": "Res (type III)", "REase": "REase",
         "UvrD helicase": "UvrD helicase", "Rce1-like protease": "Rce1-like protease"}      # table label -> the name drawn
TCLASS = {"LSR": "LSR", "REase": "defense", "MTase": "defense", "HTH": "regulation"}  # class column of the --sup tables -> class of the key
FLANK_BP = 1000
ANG = 45.0


def pfam_r22140(ids):
    """Pfam 36 families (hmmsearch --cut_ga) of the proteins ids of cluster R22140; the domtblout is kept in source_data/"""
    faa, cur, keep = {}, None, False
    with open(f"{a.sides}/context_proteins.faa") as fh:
        for l in fh:
            if l.startswith(">"):
                cur = l[1:].split()[0]
                keep = cur in ids
                if keep:
                    faa[cur] = []
            elif keep:
                faa[cur].append(l.strip())
    assert set(faa) == set(ids), sorted(set(ids) - set(faa))
    with open(f"{SD}/panel_c_r22140_genes.faa", "w") as fh:
        for k in ids:
            fh.write(f">{k}\n{''.join(faa[k])}\n")
    subprocess.run([a.hmmsearch, "--cut_ga", "--cpu", "4", "--domtblout", f"{SD}/panel_c_r22140_pfam.domtbl", "-o", "/dev/null", a.pfam, f"{SD}/panel_c_r22140_genes.faa"], check=True)
    hits = {}
    with open(f"{SD}/panel_c_r22140_pfam.domtbl") as fh:
        for l in fh:
            if not l.startswith("#"):
                f = l.split()
                hits.setdefault(f[0], set()).add((int(f[19]), f[3]))                # env start, Pfam name
    return {k: ";".join(n for _, n in sorted(v)) for k, v in hits.items()}


def build_c():
    rows = []
    # (1) R22140 in madison_200702b_2901_C: coordinates relative to the element (1 = its first base; the left flank is <= 0)
    g1 = PB[0].split("|")[0]
    with open(f"{a.sides}/context_genes.tsv") as fh:
        cg = [r for r in csv.DictReader(fh, delimiter="\t") if r["rec"] == "R22140"]
    el_len = int(next(r for r in tsv(f"{a.sides}/context_meta.tsv", copy=False) if r["rec"] == "R22140")["element_len"])
    assert el_len == 3250 and REC[PB[0]]["event_bp"] == "3250"
    shown = [r for r in cg if int(r["end"]) > -FLANK_BP and int(r["start"]) <= el_len + FLANK_BP]
    pf = pfam_r22140([r["protein"] for r in shown])
    genes = []
    for r in shown:
        inside = r["class"] == "in_element"
        fam = pf.get(r["protein"], "")
        if inside and "Resolvase" in fam and "Recombinase" in fam:
            nm, kc = "LSR", "LSR"
        elif inside and "Rce1-like" in fam:
            nm, kc = "Rce1-like protease", "other annotated"
        else:
            assert not inside, (r["protein"], fam)
            nm, kc = "", "flanking gene"
        genes.append(dict(name=r["protein"], u0=int(r["start"]) - 1, u1=int(r["end"]), strand=r["strand"], aa=r["aa_len"], pfam=fam, label=nm, cls=kc, inside=inside,
                          ts=int(r["start"]), te=int(r["end"])))
    assert sum(g["label"] == "LSR" for g in genes) == 1 and sum(g["label"] == "Rce1-like protease" for g in genes) == 1, [(g["name"], g["pfam"]) for g in genes]
    with open(f"{a.sides}/empty_trna.tsv") as fh:
        t = next(r for r in csv.DictReader(fh, delimiter="\t") if r["rec"] == "R22140")
    assert (t["type"], t["anticodon"]) == ("Leu", "GAG") and SID[PB[0]]["tRNA"] == "tRNA-Leu(GAG)"
    tb, te = int(t["begin"]) - 300, int(t["end"]) - 300                              # empty window of 600 bp, junction between positions 300 and 301
    assert tb < te
    rows.append(dict(el="R22140", genome=g1, size="3.2 kb", trna_name="tRNA-Leu(GAG)", trna=dict(u0=tb - 1, u1=te, strand="+", ts=tb, te=te, src="empty_trna.tsv (empty window of 600 bp, position minus 300)"),
                     bnd=(0, el_len), win=(-FLANK_BP, el_len + FLANK_BP), genes=genes, src="context_genes.tsv, context_proteins.faa (Pfam 36: hmmsearch --cut_ga, run here), records.tsv, empty_trna.tsv of --sides",
                     coord="relative to the element (1 = first base, flank <= 0)"))
    # (2) E1 in wwtp_slu2_4679_C: panel b of the --sup tables (window coordinates); (3) E3: the panel_c tables (sequence coordinates)
    tk = next(r for r in tsv(f"{a.sup}/tracks.tsv") if r["panel"] == "b" and r["genome_id"] == GA)
    assert tk["orientation_drawn"] == "as in the genome"
    gl = [r for r in tsv(f"{a.sup}/genes.tsv") if r["panel"] == "b" and r["genome_id"] == GA]
    tl = [r for r in tsv(f"{a.sup}/trna.tsv") if r["panel"] == "b" and r["genome_id"] == GA]
    tk3 = next(r for r in tsv(f"{a.sup}/panel_c_tracks.tsv") if r["element"] == "E3" and r["genome_id"] == GA)
    gl3 = [r for r in tsv(f"{a.sup}/panel_c_genes.tsv") if r["element"] == "E3" and r["genome_id"] == GA]
    tl3 = [r for r in tsv(f"{a.sup}/panel_c_trna.tsv") if r["element"] == "E3" and r["genome_id"] == GA]
    for el, size, tkr, glr, tlr, wl_, trn, srcn in (
            ("E1", "4.6 kb", tk, gl, tl, int(tk["window_bp"]), "tRNA-Ser(GCT)", "tracks.tsv, genes.tsv, trna.tsv (panel b)"),
            ("E3", "9.6 kb", tk3, gl3, tl3, int(tk3["seq_bp"]), "tRNA-Pro(TGG)", "panel_c_tracks.tsv, panel_c_genes.tsv, panel_c_trna.tsv (E3)")):
        e0_ = int(tkr["element_start_in_window" if el == "E1" else "element_start_in_seq"]) - 1
        e1_ = int(tkr["element_end_in_window" if el == "E1" else "element_end_in_seq"])
        w0, w1 = e0_ - FLANK_BP, e1_ + FLANK_BP
        assert w0 >= 0 and w1 <= wl_ and f"{(e1_ - e0_) / 1000:.1f} kb" == size
        genes = []
        for r in glr:
            s_, e_ = int(r["start"]), int(r["end"])
            if e_ <= w0 or s_ - 1 >= w1:
                continue
            ins = r["inside_element"] == "yes"
            lab = r["label"]
            if not ins:
                kc, nm = "flanking gene", ""
            elif r["class"] == "LSR":
                kc, nm = "LSR", "LSR"
            elif r["class"] in TCLASS:
                assert lab in GNAME, lab
                kc, nm = TCLASS[r["class"]], GNAME[lab]
            elif lab == "UvrD helicase":
                kc, nm = "replication / repair", "UvrD helicase"
            else:
                assert r["class"] == "unknown", r
                kc, nm = "unknown", ""
            genes.append(dict(name=f"{el}_{s_}_{e_}", u0=s_ - 1, u1=e_, strand=r["strand"], aa=r["aa"], pfam=r["pfam_families"], label=nm, cls=kc, inside=ins, ts=s_, te=e_))
        tr = [r for r in tlr if r["trna"] == trn]
        assert len(tr) == 1
        tr = tr[0]
        rows.append(dict(el=el, genome=GA, size=size, trna_name=trn, trna=dict(u0=int(tr["start"]) - 1, u1=int(tr["end"]), strand=tr["strand"], ts=int(tr["start"]), te=int(tr["end"]),
                                                                              src=srcn.split(", ")[-1].split(" ")[0]),
                         bnd=(e0_, e1_), win=(w0, w1), genes=genes, src=srcn, coord="coordinates of the table (window / sequence of the table)"))
    return rows


def polys_overlap(p, q):
    """separating-axis test of two convex polygons ((x, y) lists): True when they overlap by more than 0.05 mm"""
    for poly in (p, q):
        for i in range(len(poly)):
            (x0, y0), (x1, y1) = poly[i], poly[(i + 1) % len(poly)]
            nx, ny = y1 - y0, x0 - x1
            n = (nx * nx + ny * ny) ** 0.5
            nx, ny = nx / n, ny / n
            pa = [nx * x + ny * y for x, y in p]
            pb = [nx * x + ny * y for x, y in q]
            if max(pa) <= min(pb) + 0.05 or max(pb) <= min(pa) + 0.05:
                return False
    return True


def carrow(x0, x1, y, strand, color, head_left, head_right):
    """the arrow of plot_fig5_lsr_host.arrow; a gene clipped by the window edge has a square end there instead of a head"""
    hl = min(1.1, 0.6 * (x1 - x0))
    if strand == "+":
        pts = [(x0, y - GH), (x1 - (hl if head_right else 0), y - GH)] + ([(x1, y)] if head_right else []) + [(x1 - (hl if head_right else 0), y + GH), (x0, y + GH)]
    else:
        pts = [(x1, y - GH), (x0 + (hl if head_left else 0), y - GH)] + ([(x0, y)] if head_left else []) + [(x0 + (hl if head_left else 0), y + GH), (x1, y + GH)]
    ax.add_patch(plt.Polygon(pts, closed=True, fc=color, ec="black", lw=0.35, zorder=3))




def row_geom(row):
    """flip, x of a position, x range of a span (mm) and the x range of the baseline of a row of panel c; the row is reverse-complemented
    when its tRNA lies left of its LSR gene (LSR gene and tRNA at the right)"""
    w0, w1 = row["win"]
    lsr = next(q for q in row["genes"] if q["label"] == "LSR")
    flip = (row["trna"]["u0"] + row["trna"]["u1"]) / 2 < (lsr["u0"] + lsr["u1"]) / 2
    xm = lambda u: XT + ((w1 - u) if flip else (u - w0)) * SCC                    # noqa: E731
    fx = lambda u0, u1: (min(xm(u0), xm(u1)), max(xm(u0), xm(u1)))                # noqa: E731
    return flip, xm, fx, XT, XT + (w1 - w0) * SCC, lsr


def plan_row(row, meas):
    """the orientation of the names of one row (shuai 2026-12-21): all horizontal (each centred over its gene, no two touching, 0.8 mm clear,
    inside the page and right of the label column) when that works, else every name but the LSR slanted 45 degrees. Returns the height (mm)
    that the names need above the arrows' top."""
    flip, xm, fx, XLO, XHI, lsr = row_geom(row)
    ca, sa = math.cos(math.radians(ANG)), math.sin(math.radians(ANG))
    labs = []
    for q in sorted(row["genes"], key=lambda q: q["u0"]):
        if q["label"]:
            ta, tb_ = fx(q["u0"], q["u1"])
            tw, th = meas(q["label"], q["label"] == "LSR")
            xa_, xb_ = max(ta, XLO), min(tb_, XHI)
            xc = (xa_ + xb_) / 2
            x0 = xc - tw / 2                                                      # centred over the gene; moved sideways (still over its gene) off a dashed boundary line it would cross
            for u in row["bnd"]:
                if x0 - 0.5 < xm(u) < x0 + tw + 0.5:
                    x0 = xm(u) + 0.7 if xm(u) < xc else xm(u) - 0.7 - tw
                    assert xa_ <= x0 + tw / 2 <= xb_, (row["el"], q["label"])
            q["hx0"] = x0
            labs.append((q["label"], xc, tw, th, x0))
    def polys(slant):
        out = []
        for lab, xc, tw, th, x0h in labs:
            if slant and lab != "LSR":
                x0 = xc - 0.3
                out.append((lab, [(x0 + p_ * ca - b_ * sa, -(p_ * sa + b_ * ca)) for p_, b_ in ((0, 0), (tw, 0), (tw, th), (0, th))]))
            else:
                x0 = x0h
                out.append((lab, [(x0, 0), (x0 + tw, 0), (x0 + tw, -th), (x0, -th)]))
        return out
    def ok(ps):
        pad = lambda poly: [(x + (0.4 if x > sum(px for px, _ in poly) / len(poly) else -0.4), y) for x, y in poly]   # noqa: E731  0.4 mm on each side
        if any(max(px for px, _ in poly) > W - 0.5 or min(px for px, _ in poly) < XT for _, poly in ps):
            return False
        wall = [[(xm(u) - 0.25, -0.7 - 1e-3), (xm(u) + 0.25, -0.7 - 1e-3), (xm(u) + 0.25, 5.0), (xm(u) - 0.25, 5.0)] for u in row["bnd"]]   # the dashed boundary lines rise 0.7 mm above the names' foot
        if any(polys_overlap(poly, w_) for _, poly in ps for w_ in wall):
            return False
        return not any(polys_overlap(pad(p1), pad(p2)) for (_, p1), (_, p2) in itertools.combinations(ps, 2))
    ps = polys(False)
    row["form"] = "horizontal"
    if not ok(ps):
        ps = polys(True)
        row["form"] = "slanted"
        assert ok(ps), f"panel c: the names of row {row['el']} touch even when slanted"
    return max(-py for _, poly in ps for _, py in poly)


import math  # noqa: E402

SC = (W - XT - XR) / max(LEN.values())                                            # mm per bp, one scale for both panels
# compact layout (shuai 2026-12-06: "这个图似乎很不compact"): bars 11 mm apart, two text rows per genome, a lone site named level above its tick
# (YA0, GROUPS_A, XA, src_a = the pair; YB0, GROUPS_B, XB, src_b = the Saccharibacteria genomes, whatever letters --order gives them)
YA0, DY = 22.0, 13.5                                                              # the pair: top of its first bar (21 mm under its letter: the slanted names); distance of two bars (both panels)
YB0 = YA0 + DY + BAR + 16.0 + 8.0                                                 # the Saccharibacteria genomes: top of the first bar (6 mm under the letter)
H = YB0 + 2 * DY + BAR + 12.5 + 6.0 + 3.8
TOP_P, TOP_S = 1.0, YB0 - 6.0                                                     # top of the two panel letters
NK = 2                                                                            # rows of the key (4 with --gene-maps)
if a.order == "sacchari_first":                                                   # the same distances, the panels in the other order: letter, bars, 12.5 mm for the texts under the last bar
    TOP_S, YB0 = 1.0, 7.0
    TOP_P = YB0 + 2 * DY + BAR + 12.5 + 3.0
    YA0 = TOP_P + 21.0
    H = YA0 + DY + BAR + 12.5 + 6.0 + 3.8
GH = 1.3                                                                          # half height of a gene arrow in panel c (mm)
if a.gene_maps:                                                                   # the page grows downward only: letter c, three rows (as high as their names need), a key of three rows
    NK = 3
    CROWS = build_c()
    SCC = (W - XT - XR) / max(r["win"][1] - r["win"][0] for r in CROWS)               # mm per bp of panel c
    TOP_C = H - 9.8 + 3.0                                                         # the same distance under panel b's texts as letter b under panel a's
    _tf = plt.figure()                                                            # measuring figure (same dpi as the page)
    _tr = _tf.canvas.get_renderer()

    def meas(lab, bold):
        t = _tf.text(0, 0, lab, fontsize=FS, fontweight="bold" if bold else "normal")
        bb = t.get_window_extent(_tr)
        t.remove()
        return bb.width * 25.4 / _tf.dpi, bb.height * 25.4 / _tf.dpi

    YC = []
    for r_ in CROWS:
        ext = plan_row(r_, meas)
        if not YC:
            YC.append(TOP_C + max(7.2, 2.0 + GH + 0.6 + ext))                    # 7.2: the two label lines clear of the letter c
        else:
            YC.append(YC[-1] + max(7.5, 2.6 + 2.0 + GH + 0.6 + ext))             # 2 mm clear between the tRNA / boundary mark of the row above and the names
    plt.close(_tf)
    H = YC[2] + 2.6 + 4.0 + 3.8 * (NK - 1) + 2.5
    if a.key_in_panel:                                                            # no key under the maps: the page ends 1 mm under the last row's second label line
        H = YC[2] + 4.2
fig = plt.figure(figsize=(W / 25.4, H / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(H, 0)
ax.axis("off")
REND = fig.canvas.get_renderer()


def twidth(s, fs, **kw):
    t = ax.text(0, 0, s, fontsize=fs, **kw)
    bb = t.get_window_extent(REND)
    t.remove()
    return (ax.transData.inverted().transform((bb.x1, 0))[0] - ax.transData.inverted().transform((bb.x0, 0))[0])


X = lambda bp: XT + bp * SC                                                       # noqa: E731
XG = lambda g, bp: X(LEN[g] - bp if g in FLIP else bp)                            # noqa: E731  a site on its genome as drawn
BOXW, BOXD = 2.6, 1.2                                                             # the dashed box of an indel: width, distance beyond the bar (mm)


def trna_text(x, y, t, **kw):
    ax.text(x, y, t or "no tRNA", fontsize=FSS, fontweight="bold" if t else "normal", color=TRNA_C if t else MUTED, **kw)


def panel(letter, genomes, y0, groups, ytop):
    """Genomes as bars from y0 down, the sites of every group of elements as ticks, lines between the ticks of neighbouring bars."""
    ys = {g: y0 + DY * i for i, g in enumerate(genomes)}
    xs = lambda g, gr: XG(g, gr["site"][g])                                       # noqa: E731
    off = lambda g, gr: BOXD + 0.4 if gr["indel"][g] else 0.9                     # noqa: E731  where a line leaves a tick: outside the box of an indel
    ax.text(1.0, ytop, letter, fontsize=PF.LETTER_PT, fontweight="bold", ha="left", va="top")
    for g in genomes:
        r, y = GEN[g], ys[g]
        ax.add_patch(Rectangle((X(0), y), LEN[g] * SC, BAR, fc="#D9D9D9", ec="#777777", lw=0.4, zorder=2))
        yc = y + BAR / 2
        # the lineage of a CPR genome is its ggKbase group (shuai 2026-12-18: every CPR lineage name of the paper; bench/cpr_names.py), not its GTDB
        # class as until that day: the two do not nest (Minisyncoccia = 16 groups). The genus (italic) is the GTDB genus, as in the Figure 5 table.
        lin = cpr_names.fine(g)                                                   # the finer name, as in Figure 5 (shuai 2026-12-18); KeyError: a genome without a group, never a GTDB name instead
        ax.text(1.0, yc - 1.9, lin + " ", fontsize=FS, ha="left", va="center", color=INK)
        ax.text(1.0 + twidth(lin + " ", FS), yc - 1.9, r["tax_genus"], fontsize=FS, ha="left", va="center", color=INK, fontstyle="italic")
        ax.text(1.0, yc + 1.9, f"{LEN[g] / 1000:,.0f} kb, {HABITAT[r['dataset']]}", fontsize=FSS, ha="left", va="center", color=MUTED)
        assert 1.0 + max(twidth(lin + " ", FS) + twidth(r["tax_genus"], FS, fontstyle="italic"), twidth(f"{LEN[g] / 1000:,.0f} kb, {HABITAT[r['dataset']]}", FSS)) + 1.5 <= XT, g
    first, last = genomes[0], genomes[-1]
    gap = 5.8                                                                     # least distance of two slanted names above the first genome
    ups = sorted(([xs(first, gr), xs(first, gr), gr] for gr in groups), key=lambda v: v[0])
    for _ in range(5000):
        moved = False
        for p, q in zip(ups[:-1], ups[1:]):
            if q[1] - p[1] < gap - 1e-6:
                d = (gap - (q[1] - p[1])) / 2
                p[1] -= d
                q[1] += d
                moved = True
        if not moved:
            break
    yf = ys[first]
    for xm, xa, gr in ups:
        if len(groups) == 1:                                                      # a lone site: its name level, above the tick
            trna_text(xm, yf - 2.4 - (0.6 if gr["indel"][first] else 0), gr["trna"][first], ha="center", va="center")
            continue
        o = off(first, gr)
        ax.plot([xm, xm, xa, xa], [yf - o, yf - max(1.6, o + 0.3), yf - 3.0, yf - 3.5], color="#555555", lw=0.35)
        trna_text(xa - 0.4, yf - 3.8, gr["trna"][first], rotation=45, rotation_mode="anchor", ha="left", va="bottom")
    for gr in groups:
        for g in genomes:
            ax.add_patch(Rectangle((xs(g, gr) - 0.35, ys[g] - 0.7), 0.7, BAR + 1.4, fc=ELC, ec="none", zorder=4))
            if gr["indel"][g]:                                                    # an indel in this genome: a dashed box around the tick
                ax.add_patch(Rectangle((xs(g, gr) - BOXW / 2, ys[g] - BOXD), BOXW, BAR + 2 * BOXD, fc="none", ec=INK, lw=0.55, ls=(0, (3.2, 1.8)), zorder=5))
        for g, h in zip(genomes[:-1], genomes[1:]):
            ax.plot([xs(g, gr), xs(h, gr)], [ys[g] + BAR + off(g, gr), ys[h] - off(h, gr)], color=ELC, lw=0.9, ls=(0, (3, 2)) if gr["dashed"] else "solid",
                    solid_capstyle="butt", zorder=3)
        for g, up, dn in zip(genomes[1:-1], genomes[:-2], genomes[2:]):          # a middle genome: the name beside the tick, on the side no line passes
            x, left = xs(g, gr), xs(up, gr) < xs(g, gr)
            assert (xs(dn, gr) < x) != left or len(groups) == 1, g
            d = BOXW / 2 + 0.7 if gr["indel"][g] else 1.3
            trna_text(x + (d if left else -d), ys[g] - 2.2, gr["trna"][g], ha="left" if left else "right", va="center")
    # under the last genome: the tRNA and the numbers of each site, centred under the tick and moved apart where two would touch
    yl = ys[last]
    low = sorted(([xs(last, gr), xs(last, gr), gr, max([twidth(gr["trna"][last] or "no tRNA", FSS, fontweight="bold")] + [twidth(t, FSS) for t in gr["texts"]])]
                  for gr in groups), key=lambda v: v[0])
    for _ in range(5000):
        moved = False
        for p, q in zip(low[:-1], low[1:]):
            need = (p[3] + q[3]) / 2 + 2.0
            if q[1] - p[1] < need - 1e-6:
                d = (need - (q[1] - p[1])) / 2
                p[1] -= d
                q[1] += d
                moved = True
        if low[0][1] - low[0][3] / 2 < XT - 1e-6:                                 # the first text starts at the bars' left end at the earliest
            low[0][1] = XT + low[0][3] / 2
            moved = True
        if not moved:
            break
    assert low[-1][1] + low[-1][3] / 2 <= W - 0.5 and low[0][1] - low[0][3] / 2 >= XT - 1e-3, [v[1] for v in low]
    for xm, xa, gr, _ in low:
        o = off(last, gr)
        ax.plot([xm, xm, xa], [yl + BAR + o, yl + BAR + o + 0.4, yl + BAR + 2.6], color="#555555", lw=0.35)
        trna_text(xa, yl + BAR + 4.6, gr["trna"][last], ha="center", va="center")
        for j, txt in enumerate(gr["texts"]):
            ax.text(xa, yl + BAR + 8.0 + 3.4 * j, txt, ha="center", va="center", fontsize=FSS, color=INK)
    return {g: [round(xs(g, gr), 2) for gr in groups] for g in genomes}


XA = panel(LP, [GA, GB], YA0, GROUPS_A, TOP_P)
XB = panel(LS, GPB, YB0, GROUPS_B, TOP_S)
SRC_C, CUSED = [], []
if a.gene_maps:
    ax.text(1.0, TOP_C, "c", fontsize=PF.LETTER_PT, fontweight="bold", ha="left", va="top")
    ca, sa = math.cos(math.radians(ANG)), math.sin(math.radians(ANG))
    for ri, row in enumerate(CROWS):
        y, g = YC[ri], row["genome"]
        w0, w1 = row["win"]
        flip, xm, fx, XLO, XHI, lsr = row_geom(row)
        row["flip"] = flip
        ax.plot([XLO, XHI], [y, y], color="#555555", lw=0.5, zorder=1, solid_capstyle="butt")   # the baseline
        lin = cpr_names.fine(g)
        ax.text(1.0, y - 1.9, lin + " ", fontsize=FS, ha="left", va="center", color=INK)
        ax.text(1.0 + twidth(lin + " ", FS), y - 1.9, GEN[g]["tax_genus"], fontsize=FS, ha="left", va="center", color=INK, fontstyle="italic")
        l2 = f"{row['size']} element, {row['trna_name']}"
        ax.text(1.0, y + 1.9, l2, fontsize=FSS, ha="left", va="center", color=MUTED)
        assert 1.0 + max(twidth(lin + " ", FS) + twidth(GEN[g]["tax_genus"], FS, fontstyle="italic"), twidth(l2, FSS)) + 1.5 <= XT, g
        texts = []
        for q in sorted(row["genes"], key=lambda q: q["u0"]):
            ta, tb_ = fx(q["u0"], q["u1"])                                            # the whole gene, before clipping
            xa, xb = max(ta, XLO), min(tb_, XHI)
            carrow(xa, xb, y, "+" if (q["strand"] == "+") != flip else "-", KCOL[q["cls"]], ta >= XLO - 1e-9, tb_ <= XHI + 1e-9)
            q.update(x0=xa, x1=xb, clipped=int(ta < XLO - 1e-9 or tb_ > XHI + 1e-9))
            if q["cls"] not in CUSED:
                CUSED.append(q["cls"])
            if q["label"]:
                texts.append(q)
        polys = []
        for q in texts:                                                               # names: horizontal where they fit over the gene, else slanted 45 degrees
            lab, xc = q["label"], (q["x0"] + q["x1"]) / 2
            bold = lab == "LSR"
            kw = dict(fontsize=FS, color=GMC.LSR[1] if bold else INK, fontweight="bold" if bold else "normal")
            t0 = ax.text(0, 0, lab, **kw)
            bb = t0.get_window_extent(REND)
            t0.remove()
            tw, th = bb.width * 25.4 / fig.dpi, bb.height * 25.4 / fig.dpi
            yb = y - GH - 0.6
            if row["form"] == "horizontal" or lab == "LSR":
                x0t = q["hx0"]
                ax.text(x0t, yb, lab, ha="left", va="bottom", **kw)
                poly = [(x0t, yb), (x0t + tw, yb), (x0t + tw, yb - th), (x0t, yb - th)]
                q["label_form"] = "horizontal"
            else:
                xs0 = xc - 0.3
                ax.text(xs0, yb, lab, rotation=ANG, rotation_mode="anchor", ha="left", va="bottom", **kw)
                poly = [(xs0 + p_ * ca - b_ * sa, yb - (p_ * sa + b_ * ca)) for p_, b_ in ((0, 0), (tw, 0), (tw, th), (0, th))]
                q["label_form"] = "slanted 45 degrees"
            if lab == "LSR":
                q["label_form"] = "horizontal"
            polys.append((lab, poly))
        for (n1, p1), (n2, p2) in itertools.combinations(polys, 2):
            assert not polys_overlap(p1, p2), f"panel c: the names {n1!r} and {n2!r} touch in row {row['el']}"
        for lab, poly in polys:                                                       # a name stays on the page and clear of the row above
            assert max(px for px, _ in poly) <= W - 0.5 and min(px for px, _ in poly) >= XT - 1e-6, (row["el"], lab)
            assert min(py for _, py in poly) >= (TOP_C if ri == 0 else YC[ri - 1] + 2.6) + 0.3, (row["el"], lab, min(py for _, py in poly))
        tr = row["trna"]
        xa, xb = fx(tr["u0"], tr["u1"])
        ax.add_patch(Rectangle((xa, y - 2.0), max(xb - xa, 0.55), 4.0, fc=TRNA_C, ec="none", zorder=6))
        assert xa > max(q["x0"] for q in texts if q["label"] == "LSR") and (xa + xb) / 2 > (lsr["x0"] + lsr["x1"]) / 2, row["el"]   # tRNA and LSR gene end at the right
        for u in row["bnd"]:
            ax.plot([xm(u)] * 2, [y - 2.6, y + 2.6], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt", zorder=8)
        d0 = dict(element=row["el"], genome_id=g, row_orientation_drawn="reverse-complemented (LSR gene and tRNA to the right)" if flip else "as in the table (LSR gene and tRNA at the right)",
                  coordinates=row["coord"], window_start=w0 + 1, window_end=w1, source_tables=row["src"], bp_per_mm=round(1 / SCC, 2))
        for q in sorted(row["genes"], key=lambda q: q["u0"]):
            SRC_C.append(dict(d0, feature_type="gene" if q["inside"] else "flanking gene", name=q["name"], start=q["ts"], end=q["te"], strand=q["strand"], aa=q["aa"], pfam_families=q["pfam"],
                              label_drawn=q["label"], label_form=q.get("label_form", ""), gene_class=KFULL[q["cls"]], clipped_at_window_edge=q["clipped"],
                              x_mm=round(q["x0"], 3), x_end_mm=round(q["x1"], 3), tRNA_source=""))
        SRC_C.append(dict(d0, feature_type="tRNA", name=row["trna_name"], start=tr["ts"], end=tr["te"], strand=tr["strand"], aa="", pfam_families="", label_drawn="", label_form="",
                          gene_class="tRNA", clipped_at_window_edge=0, x_mm=round(xa, 3), x_end_mm=round(xb, 3), tRNA_source=tr["src"]))
        for nm_, u in zip(("element start", "element end"), row["bnd"]):
            p_ = u + 1 if nm_ == "element start" else u
            SRC_C.append(dict(d0, feature_type="element boundary", name=nm_, start=p_, end=p_, strand="", aa="", pfam_families="", label_drawn="", label_form="",
                              gene_class="element boundary (dashed line)", clipped_at_window_edge=0, x_mm=round(xm(u), 3), x_end_mm=round(xm(u), 3), tRNA_source=""))
# key (and scale bars)
if a.key_in_panel:
    # the key in the blank at the right of the pair's first genome; no scale bar (docstring "--key-in-panel")
    KORD = ["LSR", "defense", "regulation", "replication / repair", "other annotated", "unknown", "flanking gene"]
    assert set(CUSED) == set(KORD), (CUSED, KORD)
    LINE_TXT = "shared LSR element (aligned length, identity)"
    col1 = [("box", "indel in this genome", "")] + [("swatch", KLONG.get(c, c), KCOL[c]) for c in KORD[:4]]
    col2 = [("dash", "element boundary", "")] + [("swatch", KLONG.get(c, c), KCOL[c]) for c in KORD[4:]] + [("tRNA", "tRNA", TRNA_C)]
    assert len(col1) == len(col2)
    KSW, KTX, KROW = 3.6, 5.0, 3.8                                                # swatch width, x of the text after the swatch's left end, row distance (mm)
    w1 = KTX + max(twidth(t, FSS) for _, t, _ in col1)
    w2 = KTX + max(twidth(t, FSS) for _, t, _ in col2)
    kwid = max(KTX + twidth(LINE_TXT, FSS), w1 + 3.4 + w2)
    kx = W - 1.0 - kwid                                                           # the key ends 1 mm from the page edge, as the genome names start 1 mm from the other
    ky = YA0 + BAR / 2 - KROW * len(col1)                                         # first row; the last row is level with the first bar of the pair
    PRE_T, PRE_L, PRE_P = list(ax.texts), list(ax.lines), list(ax.patches)       # everything drawn before the key
    KEY_C = []

    def kentry(kind, txt, v, x, yy):
        if kind == "line":
            ax.plot([x, x + KSW], [yy, yy], color=ELC, lw=0.9, solid_capstyle="butt")
        elif kind == "box":
            ax.add_patch(Rectangle((x + KSW / 2 - 0.35, yy - 1.2), 0.7, 2.4, fc=ELC, ec="none"))
            ax.add_patch(Rectangle((x + KSW / 2 - 0.9, yy - 1.6), 1.8, 3.2, fc="none", ec=INK, lw=0.55, ls=(0, (3.2, 1.8))))
        elif kind == "dash":
            ax.plot([x + KSW / 2] * 2, [yy - 1.6, yy + 1.6], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt")
        else:
            ax.add_patch(Rectangle((x, yy - 1.2), KSW, 2.4, fc=v, ec="black" if kind == "swatch" else "none", lw=0.35))
        ax.text(x + KTX, yy, txt, fontsize=FSS, ha="left", va="center", color=INK)
        KEY_C.append(dict(entry=txt, x_mm=round(x, 3), y_mm=round(yy, 3), color=v or (ELC if kind in ("line", "box") else INK)))

    kentry("line", LINE_TXT, "", kx, ky)
    for cx, col in ((kx, col1), (kx + w1 + 3.4, col2)):
        for j, (kind, txt, v) in enumerate(col):
            kentry(kind, txt, v, cx, ky + KROW * (j + 1))
    # the key's box (1.5 mm around its rows) is clear of everything drawn before it: texts and patches by their extents, lines by points along them
    KBOX = (kx - 1.5, ky - 1.6 - 1.5, W - 0.2, ky + KROW * len(col1) + 1.6 + 1.5)
    assert KBOX[1] >= TOP_P - 1e-6 and kx - 1.5 >= X(LEN[GA]) + 2.0, KBOX
    _inv = ax.transData.inverted()

    def _mm(bb):
        (u0, v0), (u1, v1) = _inv.transform((bb.x0, bb.y0)), _inv.transform((bb.x1, bb.y1))
        return min(u0, u1), min(v0, v1), max(u0, u1), max(v0, v1)

    for o in PRE_T + PRE_P:
        b = _mm(o.get_window_extent(REND))
        assert b[2] <= KBOX[0] or b[0] >= KBOX[2] or b[3] <= KBOX[1] or b[1] >= KBOX[3], ("the key touches", o, b, KBOX)
    for o in PRE_L:
        xy = o.get_xydata()
        for (u0, v0), (u1, v1) in zip(xy[:-1], xy[1:]):
            for k in range(201):
                u, v = u0 + (u1 - u0) * k / 200, v0 + (v1 - v0) * k / 200
                assert not (KBOX[0] < u < KBOX[2] and KBOX[1] < v < KBOX[3]), ("the key touches a line", (u, v), KBOX)
else:
    yk = H - 2.5 - 3.8 * (NK - 1)
    ax.plot([XT, XT + 6.0], [yk, yk], color=ELC, lw=0.9, solid_capstyle="butt")
    ax.text(XT + 7.2, yk, "shared LSR element (aligned length, identity)", fontsize=FSS, ha="left", va="center", color=INK)
    x, yk2 = XT, yk + 3.8                                                            # second key row: the dashed line (when one is drawn), the dashed box
    if a.gene_maps:                                                                   # with panel c the box entry shares the first row (one row less)
        x = XT + 7.2 + twidth("shared LSR element (aligned length, identity)", FSS) + 7.0
        xtxt, yk2 = x + 3.0, yk
    elif any(gr["dashed"] for gr in GROUPS_A + GROUPS_B):
        ax.plot([x, x + 6.0], [yk2, yk2], color=ELC, lw=0.9, ls=(0, (3, 2)))
        ax.text(x + 7.2, yk2, "related at the LSR end only", fontsize=FSS, ha="left", va="center", color=INK)
        x += 7.2 + twidth("related at the LSR end only", FSS) + 7.0
        xtxt = x + 3.0
    else:                                                                             # alone in its row: the box in the middle of the 6 mm swatch, the text under the first row's
        x, xtxt = XT + 2.1, XT + 7.2
    ax.add_patch(Rectangle((x + 0.9 - 0.35, yk2 - 1.2), 0.7, 2.4, fc=ELC, ec="none"))
    ax.add_patch(Rectangle((x, yk2 - 1.6), 1.8, 3.2, fc="none", ec=INK, lw=0.55, ls=(0, (3.2, 1.8))))
    ax.text(xtxt, yk2, "indel in this genome", fontsize=FSS, ha="left", va="center", color=INK)
    assert xtxt + twidth("indel in this genome", FSS) <= W - 0.5
    ax.plot([W - XR - 100000 * SC, W - XR], [yk, yk], color="black", lw=1.0, solid_capstyle="butt")
    BAR_TXT = "100 kb (a, b)" if a.gene_maps else "100 kb"                           # with panel c two bars: say which panels each belongs to
    BAR_TXT = BAR_TXT.replace("(a, b)", f"({min(LP, LS)}, {max(LP, LS)})")
    ax.text(W - XR - 100000 * SC - 1.2, yk, BAR_TXT, fontsize=FSS, ha="right", va="center")
    if a.gene_maps:                                                                   # rows 2 and 3: the gene classes drawn in panel c, the tRNA, the dashed boundary; the 1 kb bar of panel c
        assert xtxt + twidth("indel in this genome", FSS) + 4.0 <= W - XR - 100000 * SC - 1.2 - twidth(BAR_TXT, FSS)
        KORD = ["LSR", "defense", "regulation", "replication / repair", "other annotated", "unknown", "flanking gene"]
        assert set(CUSED) == set(KORD), (CUSED, KORD)
        kents = [("swatch", KLONG.get(c, c), KCOL[c]) for c in KORD] + [("tRNA", "tRNA", TRNA_C), ("dash", "element boundary", "")]   # "element", not "indel": the 9.6 kb row is the UBA5272 copy, which is no indel in that genome
        KEY_C = []
        cut = 5                                                                       # first row: 5 entries, second row: the rest
        for rj, grp in enumerate((kents[:cut], kents[cut:])):
            x, yy = XT, yk + 3.8 * (rj + 1)
            for kind, txt, v in grp:
                wi = (3.6 if kind != "dash" else 1.0) + 1.4 + twidth(txt, FSS)
                if kind == "dash":
                    ax.plot([x + 0.5, x + 0.5], [yy - 1.6, yy + 1.6], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt")
                    ax.text(x + 2.4, yy, txt, fontsize=FSS, ha="left", va="center", color=INK)
                else:
                    ax.add_patch(Rectangle((x, yy - 1.2), 3.6, 2.4, fc=v, ec="black" if kind == "swatch" else "none", lw=0.35))
                    ax.text(x + 5.0, yy, txt, fontsize=FSS, ha="left", va="center", color=INK)
                KEY_C.append(dict(entry=txt, x_mm=round(x, 3), y_mm=round(yy, 3), color=v))
                x += wi + 3.4
            assert x - 3.4 <= W - 0.5, (rj, x)
        ax.plot([W - XR - 1000 * SCC, W - XR], [yy, yy], color="black", lw=1.0, solid_capstyle="butt")   # the 1 kb bar at the right of the last key row
        ax.text(W - XR - 1000 * SCC - 1.2, yy, "1 kb (c)", fontsize=FSS, ha="right", va="center")
        assert x - 3.4 + 4.0 <= W - XR - 1000 * SCC - 1.2 - twidth("1 kb (c)", FSS)
        KEY_C.append(dict(entry="1 kb (c)", x_mm=round(W - XR - 1000 * SCC, 3), y_mm=round(yy, 3), color="black"))
    else:
        assert XT + 7.2 + twidth("shared LSR element (aligned length, identity)", FSS) + 14.0 <= W - XR - 100000 * SC


PF.assert_text_sizes(fig)
fig.savefig(f"{D}/{NAME}.pdf")
subprocess.run(["pdftoppm", "-r", "600", "-png", "-singlefile", f"{D}/{NAME}.pdf", f"{D}/{NAME}"], check=True)


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


src_a = []
for gi, gr in enumerate(GROUPS_A):
    for e in gr["els"]:
        txt = "" if e in NO_TEXT else num_text(e)     # "" = the element's numbers are not written in the figure
        assert (txt in gr["texts"]) == (e not in NO_TEXT), e
        for g in (GA, GB):
            d, i = E[e][g], IDN[e]
            src_a.append(dict(element=e, genome_id=g, ggkbase_broad_group=cpr_names.group(g), ggkbase_subgroup=cpr_names.subgroup(g), gtdb_class=GEN[g]["tax_class"], genus=GEN[g]["tax_genus"], genome_length=LEN[g], site_position=d["site"],
                              trna_at_site=d["trna"], element_bp=d["element_bp"], status=d["status"], read_support=d["support"], aligned_columns=i["aligned"],
                              differences=i["diff"], identity_percent=i["pct"], same_site_as="" if e == gr["els"][0] else gr["els"][0],
                              line="dashed (LSR end only)" if gr["dashed"] else "solid",
                              orientation_drawn="reverse-complemented" if g in FLIP else "as in the assembly", x_mm=XA[g][gi], label_drawn=txt,
                              tick_in_dashed_box="yes" if gr["indel"][g] else "no", indel_in_genome="yes" if (e, g) in VREC else "no",
                              **{f"indel_{k}": VREC.get((e, g), {}).get(k, "") for k in ("record_uid", "pos", "filter", "svlen", "support", "af")}))
write(f"{D}/{NAME}_source_data_{LP}.csv", src_a)
src_b = [dict(element="R22140", record_uid=u, genome_id=g, ggkbase_broad_group=cpr_names.group(g), ggkbase_subgroup=cpr_names.subgroup(g), gtdb_class=GEN[g]["tax_class"], family=GEN[g]["tax_family"], genus=GEN[g]["tax_genus"], dataset=GEN[g]["dataset"],
              sample=GEN[g]["sample"], genome_length=LEN[g], record_type=REC[u]["type"], site_position=REC[u]["start"], end=REC[u]["end"], element_bp=REC[u]["event_bp"],
              support_reads=REC[u]["support"], allele_fraction=REC[u]["af"], trna_at_site=SID[u]["tRNA"], x_mm=XB[g][0], label_drawn=GROUPS_B[0]["texts"][0],
              tick_in_dashed_box="yes" if GROUPS_B[0]["indel"].get(g) else "no")
         for u, g in zip(PB, GPB)]
write(f"{D}/{NAME}_source_data_{LS}.csv", src_b)
if a.gene_maps:
    write(f"{D}/{NAME}_source_data_c.csv", SRC_C)
    write(f"{D}/{NAME}_source_data_c_key.csv", KEY_C)
write(f"{D}/{NAME}_source_data_{LS}_pairwise_identity.csv", [dict(record_1=p[0], record_2=p[1], **v) for p, v in PAIR.items()])
print(f"page {W:.0f} x {H:.1f} mm; {1 / SC:.0f} bp/mm; reverse-complemented: {sorted(FLIP) or 'none'}; indel boxes {LP}: "
      + ", ".join(f"{e} {GEN[g]['tax_genus']} {v['record_uid'].split('|')[1]} ({v['filter']}, {v['support']} reads)" for (e, g), v in VREC.items()) + f"; {LP}: " + "; ".join(f"{e} {IDN[e]['aligned']:,} bp at {IDN[e]['pct']:.2f} %" for e in ELS if e not in DROP | NO_TEXT)
      + f"; {LS}: " + "; ".join(f"{p[0].split('|')[0]} / {p[1].split('|')[0]} {v['differences']} differences, {v['identity_percent']} %" for p, v in PAIR.items()))
if a.gene_maps:
    for r in CROWS:
        print(f"panel c {r['el']} ({r['size']}, {r['genome']}): window {r['win'][0] + 1}..{r['win'][1]}, {'reverse-complemented' if r['flip'] else 'as in the table'}; "
              + ", ".join(f"{q['label']} ({q['aa']} aa, {q['label_form']})" for q in r["genes"] if q["label"]))
    print(f"panel c scale {1 / SCC:.1f} bp/mm, page {W:.0f} x {H:.1f} mm")
if a.repo_copy:
    os.makedirs(a.repo_copy, exist_ok=True)
    for f in (f"{NAME}.pdf", f"{NAME}.png", f"{NAME}_source_data_a.csv", f"{NAME}_source_data_b.csv", f"{NAME}_source_data_{LS}_pairwise_identity.csv") + ((f"{NAME}_source_data_c.csv",) if a.gene_maps else ()):
        shutil.copy(f"{D}/{f}", f"{a.repo_copy}/{f}")
