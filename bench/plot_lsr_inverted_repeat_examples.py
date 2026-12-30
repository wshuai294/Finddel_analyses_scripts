#!/usr/bin/env python
"""Ten CPR LSR integrative elements built from two blocks back to back, each bounded by its own inverted repeat.

With s = element start, e = element end the element reads  s . U1 . rc(s) | rc(e) . U2 . e : one block (about 1.7 kb,
next to the tRNA) holds the LSR gene ("LSR unit"), the other the cargo ("cargo unit"). The inner copies abut at the
internal site, which is the reverse complement of the element's end|start junction.
a  schematic of the arrangement
b  ten elements to one scale, right-aligned at the tRNA end: genes (Pfam 36 labels; a transposase is labelled with its IS family and the LSR gene LSR, not by
   its best-scoring domain "Resolvase"), tRNA, the two repeat pairs, the
   internal site
c  the repeat sequences: first 24 nt of the outer copy, last 24 nt of the inner copy, first 24 nt of the other inner
   copy, last 24 nt of its outer copy, all 5'->3' on the drawn strand

All elements are drawn with the tRNA on the right (context reverse-complemented when units.tsv tRNA_side == L), so the LSR
unit is the right block in every row. All coordinates 1-based closed; drawn element coordinates run 1..element_len, the
host flank has coordinates <= 0 (left) and > element_len (right).
Blocks are taken from the strict arm intervals (arms_raw_all.tsv), not from the element ends: an outer copy may start up
to 12 nt inside the element end.

--build : selection (rule below), orientation, tRNA, genes + Pfam, sequence blocks; writes <FIG>/source_data/*.csv,
          README.md, COMMAND.txt
default : plot from <FIG>/source_data only (PDF + 300 dpi PNG) and copy to the repo figure folder.
Run: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_lsr_inverted_repeat_examples.py [--build]
"""
import argparse
import os
import re
import shutil
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cpr_elements"))
from pattern_common import classify_protein  # noqa: E402  (the IS family rule of the release classes)

FIG = "/groups/banfield/projects/multienv/findel/bench/figures/lsr_inverted_repeat_examples_2026-11-18"
COPY = "/home/shuaiw/Finddel/bench/figures/lsr_inverted_repeat_examples"
NAME = "lsr_inverted_repeat_examples"
D = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
TRNA = ("/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-16_sides/empty_trna.tsv")
EXPECTED = ["R24830", "R18964", "R26471", "R00649", "R01269", "R01350", "R01482", "R00860", "R23348", "R00949"]
FLANK = 300
BLK = 24
SRC = os.path.join(FIG, "source_data")

RM_RE = re.compile(r"(Mtase|Methyl|^RE_|Mrr|ResIII|Hsd|DNA_meth|Eco57|TaqI|N6_N4|AdoMet|MethylaseS|Type_III)")
HTH_RE = re.compile(r"^HTH_")
HAB_SHORT = {"sludge wwtp": "sludge", "wastewater bnr": "wastewater"}

# Okabe-Ito
C_CARGO = "#CC79A7"   # repeat pair 1 (cargo unit)
C_LSRP = "#56B4E9"    # repeat pair 2 (LSR unit)
CAT_COL = {"LSR": "#D55E00", "TPase": "#F0E442", "RM": "#009E73", "HTH": "#E69F00", "other Pfam": "#0072B2", "no Pfam": "#CCCCCC"}
CAT_NAME = {"LSR": "LSR", "TPase": "transposase (label = IS family)", "RM": "restriction-modification / methyltransferase", "HTH": "HTH regulator",
            "other Pfam": "other Pfam", "no Pfam": "no Pfam hit"}
BASE_COL = {"A": "#009E73", "C": "#0072B2", "G": "#E69F00", "T": "#D55E00", "N": "#888888"}

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    out, k, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if k is not None:
                out[k] = "".join(buf)
            k, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    out[k] = "".join(buf)
    return out


def parse_arm(v):
    q, s, pid = v.split("|")
    q1, q2 = map(int, q.split("-"))
    s1, s2 = map(int, s.split("-"))
    return q1, q2, s1, s2, float(pid)


def category(label, is_lsr, is_family=""):
    """LSR first, then transposase (any Pfam domain of the protein gives an IS family, pattern_common.classify_protein),
    then the classes read from the best-scoring Pfam domain. A transposase is judged on ALL its domains: the best-scoring
    domain of an IS3 transposase is its HTH, which would make it a regulator."""
    if is_lsr:
        return "LSR"
    if is_family:
        return "TPase"
    if not label:
        return "no Pfam"
    if HTH_RE.search(label):
        return "HTH"
    if RM_RE.search(label):
        return "RM"
    return "other Pfam"


# ------------------------------------------------------------------------------------------------ build
def select():
    el = pd.read_csv(f"{D}/input/elements.tsv", sep="\t", dtype=str, keep_default_na=False)
    ar = pd.read_csv(f"{D}/inverted_junction/arch_elements.tsv", sep="\t")
    un = pd.read_csv(f"{D}/inverted_junction/units.tsv", sep="\t")
    rd = pd.read_csv(f"{D}/inverted_junction/reads_per_element.tsv", sep="\t")
    m = (ar.merge(un[["rec", "tRNA_side", "lsr_unit_size", "other_unit_size"]], on="rec")
         .merge(rd[["rec", "span_whole_element", "span_site_1kb"]], on="rec")
         .merge(el[["rec", "tRNA", "habitat", "tax_class", "type", "af", "support"]].rename(
             columns={"tRNA": "tRNA_name", "type": "type_el"}), on="rec"))
    c = m[(m.strict_call == "both") & (m.strict_gap_rcs_rce.abs() <= 10) & (m.tRNA_name != "")
          & m.lsr_unit_size.notna() & (m.strict_s_arm_pid >= 99) & (m.strict_e_arm_pid >= 99)
          & (m.element_len <= 8000) & (m.span_whole_element >= 1)]
    c = c.sort_values(["span_whole_element", "rec"], ascending=[False, True])
    first = c[c.rec == "R24830"].iloc[0]
    sel, trs, gens = ["R24830"], {first.tRNA_name}, {first.genome_id}
    for _, r in c.iterrows():
        if r.rec in sel or r.tRNA_name in trs or r.genome_id in gens:
            continue
        sel.append(r.rec)
        trs.add(r.tRNA_name)
        gens.add(r.genome_id)
        if len(sel) == 10:
            break
    print("n candidates", len(c), "selected", sel)
    assert sel == EXPECTED, f"selection differs from the expected list: {sel}"
    return el, ar, un, rd, m.set_index("rec").loc[sel].reset_index()


def trna_drawn(rec, name, row, flip, L, side):
    """tRNA interval in drawn element coordinates (None when not found)."""
    t = pd.read_csv(TRNA, sep="\t", dtype={"anticodon": str})
    t = t[t.rec == rec]
    t = t[("tRNA-" + t.type + "(" + t.anticodon + ")") == name]
    if t.empty:
        return None
    t = t.assign(mid=(t.begin + t.end) / 2)
    r = t.iloc[(t.mid - 300.5).abs().argsort()].iloc[0]
    out = []
    for p in (min(r.begin, r.end), max(r.begin, r.end)):
        # the tRNA straddles the junction of the empty window by a few bp (att core): place the whole interval on the
        # flank that carries the tRNA in the genome orientation
        if side == "L":
            ctx = int(row.el_ctx_start) - 301 + p
        else:
            ctx = int(row.el_ctx_end) + (p - 300)
        out.append(ctx - int(row.el_ctx_start) + 1)  # element coordinate, genome orientation
    a, b = out
    if flip:
        a, b = L + 1 - b, L + 1 - a
    return a, b, "-" if (r.begin > r.end) != flip else "+"


def build():
    os.makedirs(SRC, exist_ok=True)
    el, ar, un, rd, sel = select()
    el = el.set_index("rec")
    ctx = read_fasta(f"{D}/input/elements_ctx.fna")
    genes = pd.read_csv(f"{D}/input/elements_genes.tsv", sep="\t")
    arms = pd.read_csv(f"{D}/inverted_junction/arms_raw_all.tsv", sep="\t").set_index("rec")
    arch = ar.set_index("rec")
    units = un.set_index("rec")
    # Pfam: best-scoring domain per protein (the label) and all domains per protein (the transposase rule)
    best, allfam = {}, {}
    for line in open(f"{D}/inverted_junction/element_pfam.domtbl"):
        if line.startswith("#"):
            continue
        f = line.split()
        prot, fam, score = f[0], f[3], float(f[13])
        allfam.setdefault(prot, set()).add(fam)
        if prot not in best or score > best[prot][1]:
            best[prot] = (fam, score)

    E, G, B = [], [], []
    checks = []
    for order, (_, s) in enumerate(sel.iterrows(), 1):
        rec = s.rec
        row = el.loc[rec]
        L = int(row.element_len)
        cs, ce = int(row.el_ctx_start), int(row.el_ctx_end)
        assert ce - cs + 1 == L
        flip = units.loc[rec, "tRNA_side"] == "L"
        raw = ctx[rec]
        # drawn element window: FLANK + element + FLANK in drawn coordinates (coordinate x -> index x-1 of the element)
        seg = raw[cs - 1 - FLANK: ce + FLANK]  # genome orientation
        elseq_g = raw[cs - 1: ce]
        if flip:
            elseq = rc(elseq_g)
        else:
            elseq = elseq_g
        # arms in element (genome) coordinates
        a = arms.loc[rec]
        s_q1, s_q2, s_s1, s_s2, s_pid = parse_arm(a.strict_s_inv)
        e_q1, e_q2, e_s1, e_s2, e_pid = parse_arm(a.strict_e_inv)
        site_g = int(arch.loc[rec, "strict_site"])
        gap = int(arch.loc[rec, "strict_gap_rcs_rce"])
        if not flip:
            cargo = (s_q1, s_q2, s_s1, s_s2, s_pid)   # outer left, inner ends at the site
            lsr = (e_s1, e_s2, e_q1, e_q2, e_pid)      # inner right after the site, outer at the right end
            lsr = (lsr[2], lsr[3], lsr[0], lsr[1], lsr[4])  # order: outer1, outer2, inner1, inner2
            site = site_g
        else:
            f = lambda x: L + 1 - x
            # genome end arm becomes the cargo repeat, genome start arm the LSR repeat
            cargo = (f(e_q2), f(e_q1), f(e_s2), f(e_s1), e_pid)
            lsr = (f(s_q2), f(s_q1), f(s_s2), f(s_s1), s_pid)
            site = L - site_g
        # tuple layout: outer_start, outer_end, inner_start, inner_end, pid
        assert cargo[0] < cargo[2] <= cargo[3] <= site and lsr[2] <= lsr[3] < lsr[0], rec
        # gap bases between the two inner copies (drawn)
        gap_start, gap_end = cargo[3] + 1, lsr[2] - 1
        gap_n = gap_end - gap_start + 1
        assert gap_n == abs(gap), (rec, gap_n, gap)
        gap_seq = elseq[gap_start - 1: gap_end].lower() if gap_n > 0 else ""
        def sub(x, y):
            return elseq[x - 1: y]
        ol_c, il_c = cargo[1] - cargo[0] + 1, cargo[3] - cargo[2] + 1
        ol_l, il_l = lsr[1] - lsr[0] + 1, lsr[3] - lsr[2] + 1
        assert min(ol_c, il_c, ol_l, il_l) >= BLK, (rec, ol_c, il_c, ol_l, il_l)
        if (ol_c != il_c) or (ol_l != il_l):
            print('NOTE unequal outer / inner copy length (gapped arm alignment):', rec, ol_c, il_c, ol_l, il_l)
        b1 = sub(cargo[0], cargo[0] + BLK - 1)
        b2 = sub(cargo[3] - BLK + 1, cargo[3])
        b3 = sub(lsr[2], lsr[2] + BLK - 1)
        b4 = sub(lsr[1] - BLK + 1, lsr[1])
        # mismatches within the printed 24 nt: block 2 vs rc(block 1), block 4 vs rc(block 3)
        def mism(x, y):
            r = rc(y)
            return [i for i in range(BLK) if x[i].upper() != r[i].upper()]
        mm12 = mism(b1, b2)   # positions in block 1; the same base in block 2 is index BLK-1-i
        mm34 = mism(b3, b4)
        # full-arm mismatch counts (whole repeat, ungapped pairing)
        full_c = sum(1 for i in range(ol_c) if sub(cargo[0], cargo[1])[i] != rc(sub(cargo[2], cargo[3]))[i]) if ol_c == il_c else -1
        full_l = sum(1 for i in range(ol_l) if sub(lsr[2], lsr[3])[i] != rc(sub(lsr[0], lsr[1]))[i]) if ol_l == il_l else -1

        def low(x, idx):
            return "".join(ch.lower() if i in idx else ch for i, ch in enumerate(x))
        b1s, b2s = low(b1, set(mm12)), low(b2, {BLK - 1 - i for i in mm12})
        b3s, b4s = low(b3, set(mm34)), low(b4, {BLK - 1 - i for i in mm34})
        # genes in drawn coordinates
        gg = genes[genes.rec == rec]
        lsr_in_right = []
        for _, g in gg.iterrows():
            gs, ge = g.ctx_start - cs + 1, g.ctx_end - cs + 1  # element coordinate, genome orientation, may be <1 / >L
            if g.strand == "+":
                strand = "+"
            else:
                strand = "-"
            if flip:
                gs, ge = L + 1 - ge, L + 1 - gs
                strand = "-" if strand == "+" else "+"
            if ge < 1 - FLANK or gs > L + FLANK:
                continue
            fam = best.get(g.protein, ("", 0))[0]
            is_l = int(g.is_lsr) == 1
            isf = "" if is_l else (classify_protein(sorted(allfam.get(g.protein, ())), 0)[2] or "")
            isf = isf.split(" (")[0]                              # "IS3 (rve + HTH)" -> "IS3"
            cat = category(fam, is_l, isf)
            label = "LSR" if is_l else (isf or fam)
            mid = (gs + ge) / 2
            unit = "flank" if (mid < 1 or mid > L) else ("cargo" if mid <= site else "LSR")
            if is_l:
                lsr_in_right.append(unit == "LSR")
            G.append(dict(order=order, rec=rec, protein=g.protein, start=gs, end=ge, strand=strand, pfam=fam,
                          pfam_all=";".join(sorted(allfam.get(g.protein, ()))), is_family=isf, label=label,
                          category=cat, unit=unit, is_lsr=int(is_l), partial=int(g.partial)))
        tr = trna_drawn(rec, s.tRNA_name, row, flip, L, units.loc[rec, "tRNA_side"])
        checks.append((rec, flip, site, site_g, int(s.lsr_unit_size), int(s.other_unit_size), L - site, site,
                       all(lsr_in_right) and len(lsr_in_right) > 0, len(lsr_in_right), full_c, full_l))
        hab = row.habitat.split(" (")[0]
        hab = HAB_SHORT.get(hab, hab)
        E.append(dict(
            order=order, rec=rec, genome=row.genome_id, tax_class=row.tax_class, habitat=row.habitat,
            habitat_short=hab, tRNA=s.tRNA_name, type=row.type, element_len=L, af=row.af, support=row.support,
            drawn_orientation="reverse complement of the genome orientation" if flip else "genome orientation",
            tRNA_side_genome=units.loc[rec, "tRNA_side"], internal_site=site, cargo_unit_size=site,
            lsr_unit_size=L - site, units_tsv_lsr_unit_size=int(s.lsr_unit_size),
            units_tsv_other_unit_size=int(s.other_unit_size), gap_between_inner_copies=gap_n, gap_seq=gap_seq,
            cargo_outer_start=cargo[0], cargo_outer_end=cargo[1], cargo_inner_start=cargo[2],
            cargo_inner_end=cargo[3], cargo_repeat_len=ol_c, cargo_repeat_pid=cargo[4],
            lsr_inner_start=lsr[2], lsr_inner_end=lsr[3], lsr_outer_start=lsr[0], lsr_outer_end=lsr[1],
            lsr_repeat_len=ol_l, lsr_repeat_pid=lsr[4], mismatches_cargo_pair_24nt=len(mm12),
            mismatches_lsr_pair_24nt=len(mm34), mismatches_cargo_pair_full=full_c, mismatches_lsr_pair_full=full_l,
            lsr_gene_in_right_block=all(lsr_in_right) and len(lsr_in_right) > 0,
            whole_element_reads=int(s.span_whole_element), site_1kb_reads=int(s.span_site_1kb),
            trna_start=tr[0] if tr else "", trna_end=tr[1] if tr else "", trna_strand_drawn=tr[2] if tr else "",
            element_first24=elseq[:24], element_last24=elseq[-24:],
            site_context=elseq[max(0, site - 13): site] + "|" + elseq[site: site + 15]))
        for blk, (nm, pair, x, y, sq, mmn) in enumerate([
                ("block1_cargo_outer_first24", "cargo", cargo[0], cargo[0] + BLK - 1, b1s, len(mm12)),
                ("block2_cargo_inner_last24", "cargo", cargo[3] - BLK + 1, cargo[3], b2s, len(mm12)),
                ("block3_lsr_inner_first24", "LSR", lsr[2], lsr[2] + BLK - 1, b3s, len(mm34)),
                ("block4_lsr_outer_last24", "LSR", lsr[1] - BLK + 1, lsr[1], b4s, len(mm34))], 1):
            B.append(dict(order=order, rec=rec, block=blk, block_name=nm, repeat_pair=pair, drawn_start=x,
                          drawn_end=y, sequence=sq, mismatches_in_pair=mmn,
                          paired_block=(2 if blk == 1 else 1 if blk == 2 else 4 if blk == 3 else 3)))
    E, G, B = pd.DataFrame(E), pd.DataFrame(G), pd.DataFrame(B)
    E.to_csv(f"{SRC}/elements.csv", index=False)
    G.to_csv(f"{SRC}/genes.csv", index=False)
    B.to_csv(f"{SRC}/sequence_blocks.csv", index=False)
    # checks
    print("rec flip site(drawn) site(genome) units.lsr units.other drawn_right drawn_left lsr_in_right nLSR mm_full(c,l)")
    for c in checks:
        print(*c)
    print(E[["rec", "mismatches_cargo_pair_24nt", "mismatches_lsr_pair_24nt", "mismatches_cargo_pair_full",
             "mismatches_lsr_pair_full", "lsr_gene_in_right_block", "trna_start", "trna_end"]].to_string())
    assert (E.lsr_unit_size == E.units_tsv_lsr_unit_size).all() and \
           (E.cargo_unit_size == E.units_tsv_other_unit_size).all(), "unit sizes differ from units.tsv"
    r = E[E.rec == "R24830"].iloc[0]
    print("R24830", r.cargo_outer_start, r.cargo_outer_end, r.cargo_inner_start, r.cargo_inner_end, r.lsr_inner_start,
          r.lsr_inner_end, r.lsr_outer_start, r.lsr_outer_end, r.element_first24, r.element_last24, r.site_context)
    print("labels", sorted(set(G.pfam)))
    write_readme()


def write_readme():
    cmd = "/home/shuaiw/miniconda3/envs/sv_bench/bin/python /home/shuaiw/Finddel/bench/plot_lsr_inverted_repeat_examples.py"
    open(f"{FIG}/COMMAND.txt", "w").write(f"{cmd} --build\n{cmd}\n")
    open(f"{FIG}/README.md", "w").write(f"""# Ten CPR LSR elements with two inverted-repeat blocks (2026-11-18)

Figure: {NAME}.pdf / .png (183 mm wide). Script: bench/plot_lsr_inverted_repeat_examples.py.

Structure: with s = element start and e = element end, element = s . U1 . rc(s) | rc(e) . U2 . e. One block (about 1.7 kb,
next to the tRNA) holds the LSR gene ("LSR unit"), the other the cargo ("cargo unit"). The inner copies abut at the
internal site, the reverse complement of the element's end|start junction. Every element is drawn with the tRNA on the
right (context reverse-complemented where units.tsv tRNA_side == L), so the LSR unit is the right block in every row.

## Panels
- a: schematic of the arrangement (cargo-unit repeat pair, LSR-unit repeat pair, internal site, tRNA).
- b: the ten elements to one scale (1 kb bar), right-aligned at the tRNA end; 300 bp of host flank each side; genes as
  arrows coloured by category, Pfam 36 label (best-scoring domain per protein, hmmsearch --cut_ga; the LSR gene is
  labelled LSR: its best-scoring domain is the catalytic domain that Pfam names Resolvase; a transposase, judged on all
  its Pfam domains by the IS family rule of bench/cpr_elements/pattern_common.py, is labelled with its IS family); the two
  repeat pairs
  as triangles pointing along the copy (outer and inner copy of a pair point toward each other); vertical dashed tick =
  internal site. The tRNA box is mapped from the 300 + 300 nt empty-site window (a few bp of imprecision from the att core).
- c: repeat sequences. Block 1 = first 24 nt of the cargo-unit repeat's outer copy, block 2 = last 24 nt of its inner copy
  (ending at the internal site), block 3 = first 24 nt of the LSR-unit repeat's inner copy, block 4 = last 24 nt of its
  outer copy; all 5'->3' on the drawn strand. Bases that mismatch between a block and the reverse complement of its partner
  are lower case. Lower-case grey bases between blocks 2 and 3 are the bases between the two inner copies (gap), "|" is the
  internal site (last base of unit 1 in the genome orientation; for rows drawn reverse-complemented the gap bases belong to
  the cargo block and "|" follows them).
  Blocks are taken from the strict arm intervals (arms_raw_all.tsv), not from the element ends: an outer copy may start up
  to 12 nt inside the element end (the first printed base is then the first base of the repeat, not of the element).

## Selection (implemented in --build, asserted)
Candidates: strict_call == "both", |strict_gap_rcs_rce| <= 10, tRNA name present, lsr_unit_size present in units.tsv, both
arm identities >= 99, element_len <= 8000, span_whole_element >= 1 (24 candidates). R24830 first (the element found in two
CPR classes: Minisyncoccia wwtp_slu2_4679_C and Microgenomatia wwtp_slu3_3359_C); then the candidates sorted by
span_whole_element descending, rec ascending, taking an element when neither its tRNA name nor its genome has been taken;
stop at ten. Result: {", ".join(EXPECTED)}.

## Source data (source_data/)
- elements.csv: one row per element (selection fields, drawn orientation, unit sizes, repeat intervals / lengths /
  identities in the DRAWN orientation, mismatch counts for the 24 nt blocks and the whole repeat, LSR gene in right block,
  reads spanning the whole element, tRNA interval in drawn coordinates, first / last 24 nt of the element, site context).
- genes.csv: one row per drawn gene (drawn coordinates, strand, pfam = best-scoring domain, pfam_all = all domains,
  is_family, label = the drawn text, category, unit).
- sequence_blocks.csv: one row per element x block (drawn interval, sequence with mismatches in lower case, mismatches of
  the pair).

## Inputs
{D}/input/{{elements.tsv, elements_ctx.fna, elements_genes.tsv}};
{D}/inverted_junction/{{element_pfam.domtbl, arch_elements.tsv, arms_raw_all.tsv, units.tsv, reads_per_element.tsv}};
{TRNA}.

## Command
see COMMAND.txt
""")


# ------------------------------------------------------------------------------------------------ plot
def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Rectangle, FancyArrow
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.linewidth": 0.5})
    E = pd.read_csv(f"{SRC}/elements.csv", keep_default_na=False)
    G = pd.read_csv(f"{SRC}/genes.csv", keep_default_na=False)
    B = pd.read_csv(f"{SRC}/sequence_blocks.csv", keep_default_na=False)
    n = len(E)
    W = 183 / 25.4
    ROW_B, ROW_C = 0.52, 0.27
    H_A, H_B, H_C = 1.75, n * ROW_B + 0.45, n * ROW_C + 0.85
    fig = plt.figure(figsize=(W, H_A + H_B + H_C + 0.5))
    tot = H_A + H_B + H_C + 0.5
    lm = 0.34  # left margin fraction for row labels in b
    axa = fig.add_axes([0.02, 1 - (H_A + 0.1) / tot, 0.96, (H_A - 0.1) / tot])
    axb = fig.add_axes([lm, 1 - (H_A + H_B + 0.1) / tot + 0.0, 0.64, (H_B - 0.1) / tot])
    axc = fig.add_axes([0.02, 0.02, 0.96, (H_C + 0.1) / tot - 0.02])
    fig.text(0.005, 1 - 0.02 / tot, "a", fontsize=10, fontweight="bold", va="top")
    fig.text(0.005, 1 - (H_A + 0.05) / tot, "b", fontsize=10, fontweight="bold", va="top")
    fig.text(0.005, (H_C + 0.12) / tot, "c", fontsize=10, fontweight="bold", va="top")

    def tri(ax, x0, x1, y, h, col, right=True, **kw):
        """Triangle between x0 < x1 with its base at the tail and apex at the head."""
        if right:
            pts = [(x0, y - h / 2), (x0, y + h / 2), (x1, y)]
        else:
            pts = [(x1, y - h / 2), (x1, y + h / 2), (x0, y)]
        ax.add_patch(Polygon(pts, closed=True, fc=col, ec="none", **kw))

    def garrow(ax, s, e, strand, y, h, col, hl=70):
        L = e - s
        hl = min(hl, L * 0.6)
        if strand == "+":
            pts = [(s, y - h / 2), (e - hl, y - h / 2), (e - hl, y - h / 2 - h * 0.15), (e, y), (e - hl, y + h / 2 + h * 0.15),
                   (e - hl, y + h / 2), (s, y + h / 2)]
        else:
            pts = [(e, y - h / 2), (s + hl, y - h / 2), (s + hl, y - h / 2 - h * 0.15), (s, y), (s + hl, y + h / 2 + h * 0.15),
                   (s + hl, y + h / 2), (e, y + h / 2)]
        ax.add_patch(Polygon(pts, closed=True, fc=col, ec="black", lw=0.3))

    # ---------------- a: schematic (unit-less x)
    axa.set_xlim(0, 100)
    axa.set_ylim(-1.2, 1.3)
    axa.axis("off")
    y0 = 0.0
    axa.plot([1, 99], [y0, y0], color="#999999", lw=0.8, zorder=1)
    xs = dict(f0=1, a0=9, a1=14, c1=14, c0=39, a2=39, a3=44, site=44, b0=44, b1=49, l0=49, l1=67, b2=67, b3=72, t0=75, t1=81)
    # cargo unit block, LSR unit block
    axa.add_patch(Rectangle((14, y0 - 0.12), 25, 0.24, fc="#DDDDDD", ec="black", lw=0.4))
    axa.text(26.5, y0, "cargo genes", ha="center", va="center", fontsize=6)
    tri(axa, 9, 14, y0, 0.45, C_CARGO, True)
    tri(axa, 39, 44, y0, 0.45, C_CARGO, False)
    tri(axa, 44, 49, y0, 0.45, C_LSRP, True)
    tri(axa, 67, 72, y0, 0.45, C_LSRP, False)
    garrow(axa, 49, 67, "+", y0, 0.24, CAT_COL["LSR"], hl=2)
    axa.text(58, y0, "LSR", ha="center", va="center", fontsize=6, color="white", fontweight="bold")
    axa.add_patch(Rectangle((75, y0 - 0.1), 6, 0.2, fc="black", ec="none"))
    axa.text(78, y0 + 0.2, "tRNA", ha="center", va="bottom", fontsize=6)
    axa.text(5, y0 + 0.2, "host flank", ha="center", va="bottom", fontsize=6, color="#555555")
    axa.text(90, y0 + 0.2, "host flank", ha="center", va="bottom", fontsize=6, color="#555555")
    axa.plot([44, 44], [y0 - 0.3, y0 + 0.3], color="black", lw=0.6, ls=(0, (2, 1.5)))
    # brackets
    def bracket(x0, x1, y, txt, col="black", up=False):
        # up = bracket above the element: the ticks point down to it and the label sits above the line
        d = -0.08 if up else 0.08
        axa.plot([x0, x0, x1, x1], [y + d, y, y, y + d], color=col, lw=0.6)
        axa.text((x0 + x1) / 2, y + (0.06 if up else -0.06), txt, ha="center",
                 va="bottom" if up else "top", fontsize=6.5)
    bracket(9, 39 + 5, 0.62, "cargo unit (exchanged between related elements)", up=True)
    bracket(44, 72, 0.62, "LSR unit (about 1.7 kb, constant)", up=True)
    axa.text(44, -0.62, "internal site = reverse complement of the\nelement's end|start junction", ha="center",
             va="top", fontsize=6.5)
    axa.text(26.5, -0.40, "cargo-unit repeat pair", ha="center", va="top", fontsize=6.5, color="#9a4b78")
    axa.text(58, -0.40, "LSR-unit repeat pair", ha="center", va="top", fontsize=6.5, color="#2a86b8")
    axa.text(1, 1.25, "element = s . U1 . rc(s) | rc(e) . U2 . e  (s = element start, e = element end), drawn with the tRNA on the right",
             ha="left", va="top", fontsize=6.5, color="#555555")
    # legend (right side of a): gene categories
    hs = [Line2D([0], [0], marker="s", ls="", mfc=CAT_COL[k], mec="black", mew=0.3, ms=5, label=CAT_NAME[k])
          for k in ["LSR", "TPase", "RM", "HTH", "other Pfam", "no Pfam"]]
    hs += [Line2D([0], [0], marker=">", ls="", mfc=C_CARGO, mec="none", ms=6, label="repeat pair, cargo unit"),
           Line2D([0], [0], marker=">", ls="", mfc=C_LSRP, mec="none", ms=6, label="repeat pair, LSR unit")]
    axb_legend_handles = hs

    # ---------------- b: ten elements
    xmin, xmax = -8150, 1500
    axb.set_xlim(xmin, xmax)
    axb.set_ylim(-n + 0.45, 0.65)
    for sp in ("top", "right", "left"):
        axb.spines[sp].set_visible(False)
    axb.set_yticks([])
    axb.set_xticks([])
    axb.spines["bottom"].set_visible(False)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = axb.transData.inverted()

    def text_extent(t):
        bb = t.get_window_extent(rend)
        (x0, _), (x1, _) = inv.transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
        return x0, x1

    for i, e in E.iterrows():
        y = -i
        Lr = e.element_len
        off = -Lr  # right end of element at x = 0
        axb.plot([-Lr - FLANK + 1 + 0, FLANK], [y, y], color="#BBBBBB", lw=0.8, zorder=1)
        # element backbone
        axb.plot([1 + off, Lr + off], [y, y], color="#444444", lw=0.8, zorder=1)
        gg = G[G.rec == e.rec]
        for _, g in gg.iterrows():
            s0, e0 = max(g.start, 1 - FLANK), min(g.end, Lr + FLANK)
            garrow(axb, s0 + off, e0 + off, g.strand, y, 0.2, CAT_COL[g.category])
        # tRNA
        if e.trna_start != "":
            axb.add_patch(Rectangle((e.trna_start + off - 0.5, y - 0.14), max(e.trna_end - e.trna_start + 1, 30), 0.28,
                                    fc="black", ec="none", zorder=3))
            axb.text(FLANK + 40, y, e.tRNA, ha="left", va="center", fontsize=6)
        # repeats (triangles in a lane below)
        ty, th = y - 0.27, 0.15
        tri(axb, e.cargo_outer_start + off - 0.5, e.cargo_outer_end + off + 0.5, ty, th, C_CARGO, True)
        tri(axb, e.cargo_inner_start + off - 0.5, e.cargo_inner_end + off + 0.5, ty, th, C_CARGO, False)
        tri(axb, e.lsr_inner_start + off - 0.5, e.lsr_inner_end + off + 0.5, ty, th, C_LSRP, True)
        tri(axb, e.lsr_outer_start + off - 0.5, e.lsr_outer_end + off + 0.5, ty, th, C_LSRP, False)
        axb.plot([e.internal_site + off + 0.5] * 2, [y - 0.38, y + 0.17], color="black", lw=0.6, ls=(0, (2, 1.5)), zorder=4)
        # Pfam labels above, staggered
        placed = []
        lab = gg[gg.label != ""].copy()
        lab["mid"] = (lab.start.clip(lower=1 - FLANK) + lab.end.clip(upper=Lr + FLANK)) / 2
        for _, g in lab.sort_values("mid").iterrows():
            # label (genes.csv): LSR for the LSR gene (its best-scoring Pfam domain is the N-terminal catalytic domain, which
            # Pfam names "Resolvase", PF00239, although the protein also has Recombinase and Zn_ribbon_recom), the IS family
            # for a transposase, the best-scoring Pfam domain otherwise
            t = axb.text(g.mid + off, y + 0.2, g.label, ha="center", va="bottom", fontsize=5, color="black")
            x0, x1 = text_extent(t)
            lvl = 0
            while any((lv == lvl and x0 < b1 + 30 and x1 > b0 - 30) for (lv, b0, b1) in placed) and lvl < 3:
                lvl += 1
            t.set_y(y + 0.2 + lvl * 0.16)
            placed.append((lvl, x0, x1))
        name_txt = f"{e.rec}  {e.tax_class}, {e.habitat_short}  {int(Lr):,} bp"
        axb.annotate(name_txt, xy=(0, y), xycoords=("axes fraction", "data"), xytext=(-0.012, y), textcoords=("axes fraction", "data"),
                     ha="right", va="center", fontsize=6.5, annotation_clip=False)
        if e.rec == "R24830":
            axb.annotate("the element in two CPR classes\n(Minisyncoccia, Microgenomatia)", xy=(0, y),
                         xycoords=("axes fraction", "data"), xytext=(-0.012, y - 0.38), textcoords=("axes fraction", "data"),
                         ha="right", va="center", fontsize=5.5, color="#555555", annotation_clip=False, linespacing=1.0)
    axb.legend(handles=axb_legend_handles, loc="upper left", bbox_to_anchor=(0.0, 1.05), fontsize=5.5, frameon=False,
               ncol=1, handletextpad=0.3, labelspacing=0.2, borderaxespad=0)
    # scale bar
    sy = -n + 0.5
    axb.plot([-1000, 0], [sy, sy], color="black", lw=1.2)
    axb.text(-500, sy - 0.04, "1 kb", ha="center", va="top", fontsize=6.5)

    # ---------------- c: sequences, positions in points
    axc.axis("off")
    pw, ph = axc.get_window_extent(rend).width, axc.get_window_extent(rend).height
    dpi = fig.dpi
    ptw = pw / dpi * 72
    pth = ph / dpi * 72
    axc.set_xlim(0, ptw)
    axc.set_ylim(0, pth)
    FS = 5
    cw = 0.602 * FS   # DejaVu Sans Mono advance in points
    x_lab = 3
    x_b1 = 48
    x_dots1 = x_b1 + BLK * cw + 4
    x_b2 = x_dots1 + 3 * cw + 4
    x_site = x_b2 + BLK * cw
    GAPMAX = 6
    x_b3 = x_site + (GAPMAX + 1) * cw + 2
    x_dots2 = x_b3 + BLK * cw + 4
    x_b4 = x_dots2 + 3 * cw + 4
    x_info = x_b4 + BLK * cw + 10
    assert x_info + 24 * 0.55 * 5.5 < ptw, (x_info, ptw)
    top = pth - 14

    def seq(x, y, s, upper_color=True):
        for k, ch in enumerate(s):
            if ch.islower():
                col = BASE_COL.get(ch.upper(), "#888888")
                axc.text(x + k * cw, y, ch, family="DejaVu Sans Mono", fontsize=FS, color=col, va="center", ha="left",
                         fontstyle="italic")
            else:
                axc.text(x + k * cw, y, ch, family="DejaVu Sans Mono", fontsize=FS, color=BASE_COL.get(ch, "#888888"),
                         va="center", ha="left")

    def bar(x, y, col, right):
        w = BLK * cw
        axc.add_patch(Rectangle((x, y - 0.8), w - 5, 1.6, fc=col, ec="none"))
        if right:
            axc.add_patch(Polygon([(x + w - 5, y - 3), (x + w - 5, y + 3), (x + w, y)], fc=col, ec="none"))
        else:
            axc.add_patch(Polygon([(x + 5, y - 3), (x + 5, y + 3), (x, y)], fc=col, ec="none"))
    # column heads
    heads = [(x_b1, "block 1", C_CARGO, True), (x_b2, "block 2", C_CARGO, False),
             (x_b3, "block 3", C_LSRP, True), (x_b4, "block 4", C_LSRP, False)]
    for x, t, col, r in heads:
        bar(x, top - 3, col, r)
        axc.text(x + BLK * cw / 2, top + 4, t, ha="center", va="bottom", fontsize=6)
    axc.text(x_site + 0.5 * cw, top + 4, "internal\nsite", ha="center", va="bottom", fontsize=5.5, linespacing=0.9)
    for i, e in E.iterrows():
        y = top - 12 - i * ROW_C * 72
        axc.text(x_lab, y, e.rec, ha="left", va="center", fontsize=6)
        bl = B[B.rec == e.rec].sort_values("block")
        s1, s2, s3, s4 = list(bl.sequence)
        seq(x_b1, y, s1)
        axc.text(x_dots1, y, "...", fontsize=FS, family="DejaVu Sans Mono", va="center", ha="left", color="#555555")
        seq(x_b2, y, s2)
        gap = e.gap_seq
        flipped = e.drawn_orientation.startswith("reverse")
        gn = len(gap)
        for k, ch in enumerate(gap):
            axc.text(x_site + k * cw, y, ch, fontsize=FS, family="DejaVu Sans Mono", va="center", ha="left", color="#999999")
        xs_ = x_site + (gn * cw if flipped else 0)
        axc.plot([xs_ + 0.0, xs_ + 0.0], [y - 4, y + 4], color="black", lw=0.6)
        seq(x_b3, y, s3)
        axc.text(x_dots2, y, "...", fontsize=FS, family="DejaVu Sans Mono", va="center", ha="left", color="#555555")
        seq(x_b4, y, s4)
        axc.text(x_info, y + 0, f"cargo repeat {int(e.cargo_repeat_len)} bp, {e.cargo_repeat_pid:.1f} %\n"
                 f"LSR repeat {int(e.lsr_repeat_len)} bp, {e.lsr_repeat_pid:.1f} %", fontsize=5.5, va="center",
                 ha="left", linespacing=1.05)
    axc.text(x_lab, 18, "Blocks are read 5' to 3' on the drawn strand; block 2 is the reverse complement of block 1 and "
             "block 4 of block 3.", fontsize=6, ha="left", va="center")
    axc.text(x_lab, 8, "Lower-case italic bases mismatch the reverse complement of their partner block; grey lower-case "
             "bases lie between the two inner copies.", fontsize=6, ha="left", va="center", color="#555555")

    os.makedirs(FIG, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(f"{FIG}/{NAME}.{ext}", dpi=300)
    os.makedirs(COPY, exist_ok=True)
    for ext in ("pdf", "png"):
        shutil.copy(f"{FIG}/{NAME}.{ext}", f"{COPY}/{NAME}.{ext}")
    shutil.copytree(SRC, f"{COPY}/source_data", dirs_exist_ok=True)
    print("figure:", f"{FIG}/{NAME}.png", f"{FIG}/{NAME}.pdf")
    print("source data:", SRC)
    print(E[["rec", "tax_class", "habitat_short", "tRNA", "element_len", "cargo_repeat_len", "cargo_repeat_pid",
             "lsr_repeat_len", "lsr_repeat_pid", "mismatches_cargo_pair_24nt", "mismatches_lsr_pair_24nt",
             "lsr_gene_in_right_block", "whole_element_reads"]].to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    a = ap.parse_args()
    if a.build:
        build()
    plot()
