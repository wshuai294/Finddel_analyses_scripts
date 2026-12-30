#!/usr/bin/env python
"""Figure: gene maps of three InDel records of release complete_indels_2026-11-24 that carry the DNA phosphorothioation
cluster DndABCDE (a, b: the same 50.2 kb ICE in two samples, a drawn reverse-complemented; c: the 90.6 kb element of pair L7
of Figure 5d). One page, 183 mm wide, the three tracks on one scale (kb); the shaded band between the two boundary lines is the
element, the grey genes outside it are the reference genome (3 kb each side).

Reads ONLY the source data of bench/dnd_gene_maps_data.py in --fig-dir (dnd_gene_maps_source_data.csv, one row per drawn gene;
dnd_gene_maps_sites_source_data.csv, one row per marked site). Writes dnd_gene_maps.pdf / .png (300 dpi), README.md, COMMAND.txt;
--repo-copy DIR copies the PDF / PNG / README / CSVs.
usage (env sv_bench): python bench/plot_dnd_gene_maps.py [--fig-dir D] [--repo-copy D] [--flank 3000]
"""
import argparse
import collections
import csv
import os
import shlex
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paper_fonts as PF  # noqa: E402

PF.use_paper_font()
F = "/groups/banfield/projects/multienv/findel"
MM = 1 / 25.4
INK = "#222222"
BAND = "#FFF6DC"
COL = collections.OrderedDict([
    ("DNA phosphorothioation (Dnd)", "#0072B2"),
    ("other defense system", "#CC79A7"),
    ("recombinase", "#D55E00"),
    ("transposase", "#E69F00"),
    ("conjugation (T4SS, T4CP)", "#009E73"),
    ("replication / partition", "#56B4E9"),
    ("other annotated gene", "#C4DCF0"),
    ("unknown", "#FFFFFF"),
    ("flanking gene (genome)", "#9A9A9A"),
])
LEG = {"other defense system": "other defense system", "flanking gene (genome)": "flanking gene (reference genome)"}
GH = 1.5          # half height of a gene arrow (mm)
TIER = 1.0        # (mm) unit of the label-zone height
LABEL_GAP_MM = 3.55   # horizontal distance of two parallel 45-degree labels of 7 pt
W = 183.0
LEG_X, LEG_Y = 125.0, 14.0   # legend: upper left corner on the page (mm), right of the labels of a and b
X0, X1 = 3.0, 180.0   # axes extent on the page (mm)

TITLES = {   # third line of the track title
    "a": "ICE (integrative conjugative element), drawn reverse-complemented (same gene order as b)",
    "b": "the same ICE as a in the other sample (2020-07-02); the two copies differ by 5 single-base indels",
    "c": "the 90.6 kb element shared with a CPR genome (Figure 5d)",
}
WHERE = {"a": "inserted after base {gs:,}", "b": "removed {gs:,}-{ge:,}", "c": "removed {gs:,}-{ge:,}"}
HOST = {"a": "Gammaproteobacteria, Burkholderiales, Thiobacillaceae, JADJCP01",
        "b": "Gammaproteobacteria, Burkholderiales, Thiobacillaceae, JADJCP01",
        "c": "Myxococcota_A, Polyangia, Sandaracinaceae, JAFLCL01"}


def arrow(ax, x0, x1, y, strand, color, head, flat_l=False, flat_r=False):
    hr = 0 if flat_r else min(head, (x1 - x0) * 0.6)
    hl = 0 if flat_l else min(head, (x1 - x0) * 0.6)
    if strand == "+":
        pts = [(x0, y - GH), (x1 - hr, y - GH), (x1, y), (x1 - hr, y + GH), (x0, y + GH)]
        if flat_r:
            pts = [(x0, y - GH), (x1, y - GH), (x1, y + GH), (x0, y + GH)]
    else:
        pts = [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)]
        if flat_l:
            pts = [(x1, y - GH), (x0, y - GH), (x0, y + GH), (x1, y + GH)]
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec=INK, lw=0.35, joinstyle="miter", zorder=3))


def spread(targets, gap):
    """Anchors (left to right) at least `gap` apart, each as near its target as possible (clusters of colliding labels are
    centred on the mean of their targets): the usual 1-D label spreading."""
    cl = [[[i], t] for i, t in enumerate(targets)]          # [members, start of the cluster]
    changed = True
    while changed:
        changed = False
        for j in range(1, len(cl)):
            pm, ps = cl[j - 1]
            if ps + len(pm) * gap > cl[j][1] + 1e-9:
                mem = pm + cl[j][0]
                start = sum(targets[m] - k * gap for k, m in enumerate(mem)) / len(mem)
                cl[j - 1:j + 1] = [[mem, start]]
                changed = True
                break
    out = [0.0] * len(targets)
    for mem, start in cl:
        for k, m in enumerate(mem):
            out[m] = start + k * gap
    return out


LO = HI = 0.0


def main():
    global LO, HI
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", default=f"{F}/bench/figures/dnd_gene_maps")
    ap.add_argument("--repo-copy", default=None)
    ap.add_argument("--flank", type=int, default=3000)
    a = ap.parse_args()
    genes = list(csv.DictReader(open(f"{a.fig_dir}/dnd_gene_maps_source_data.csv")))
    sites = list(csv.DictReader(open(f"{a.fig_dir}/dnd_gene_maps_sites_source_data.csv")))
    tracks = collections.OrderedDict()
    for g in genes:
        tracks.setdefault(g["panel"], []).append(g)
    L = {p: int(gl[0]["element_bp"]) / 1000 for p, gl in tracks.items()}
    FL = a.flank / 1000
    xlo, xhi = -FL, max(L.values()) + FL
    kb_per_mm = (xhi - xlo) / (X1 - X0)
    head = 1.7 * kb_per_mm
    pad = 0.9 * kb_per_mm
    global KB_PER_MM
    KB_PER_MM = kb_per_mm

    fig0 = plt.figure(figsize=(W * MM, 100 * MM))
    r0 = fig0.canvas.get_renderer()

    def width_kb(text, italic):
        t = fig0.text(0, 0, text, fontsize=PF.TEXT_PT, fontstyle="italic" if italic else "normal")
        w = t.get_window_extent(r0).width / fig0.dpi / MM * kb_per_mm
        t.remove()
        return w

    # layout per track (mm from the top of the track block downwards)
    lay = {}
    for p, gl in tracks.items():
        Lk = L[p]
        LO, HI = xlo, Lk + FL
        items, groups, glab = [], collections.OrderedDict(), {}
        for i, g in enumerate(gl):
            lo, hi = sorted((float(g["draw_start"]) / 1000 - 0.0005, float(g["draw_end"]) / 1000))
            lo, hi = max(lo, xlo), min(hi, Lk + FL)
            g["_lo"], g["_hi"] = lo, hi
            if hi - lo <= 0:
                g["_skip"] = True
                continue
            if g["group"]:
                glo, ghi = groups.get(g["group"], (lo, hi))
                groups[g["group"]] = (min(glo, lo), max(ghi, hi))
            if g["label"] and not (g["group"] == "DndD (split)" and g["protein"].endswith("_017")):
                lab = g["label"]
                if g["group"] == "DndD (split)":
                    continue
                items.append(((lo + hi) / 2, width_kb(lab, g["label_italic"] == "1"), ("g", i)))
        for name, (lo, hi) in groups.items():
            if name == "DndD (split)":
                items.append(((lo + hi) / 2, width_kb(name, False), ("grp", name)))
        items.sort(key=lambda v: v[0])
        gap = LABEL_GAP_MM * kb_per_mm
        anc = spread([v[0] + 0.3 * kb_per_mm for v in items], gap)
        for i in range(len(anc) - 2, -1, -1):          # keep the last labels on the page
            anc[i] = min(anc[i], anc[i + 1] - gap)
        for i, v in enumerate(items):
            anc[i] = min(anc[i], xhi + 1.5 - (v[1] / kb_per_mm * 0.7071 + 1.0) * kb_per_mm)
        anc = [max(x, xlo) for x in anc]
        for i in range(1, len(anc)):
            anc[i] = max(anc[i], anc[i - 1] + gap)
        pl = {v[2]: (0, x) for v, x in zip(items, anc)}
        hlab = max([v[1] / kb_per_mm * 0.7071 + 2.0 for v in items] + [0])
        ntier = hlab / TIER
        brk = {k: v for k, v in groups.items() if k != "DndD (split)"}
        lay[p] = dict(pl=pl, groups=groups, brk=brk, ntier=ntier, hasgrp=bool(brk))
    plt.close(fig0)

    # vertical stack (mm): per track  title(2 lines) + tiers + bracket + gene + marks
    TITLE_H, GAP = 10.2, 2.2
    y = 2.0
    ytop = {}
    for p in tracks:
        lay[p]["h_above"] = TITLE_H + lay[p]["ntier"] * TIER + 1.2
        y += lay[p]["h_above"]
        ytop[p] = y + 0.0          # y of the gene centre line measured from the top, mm (increasing downward)
        y += GH + (3.2 if p in ("a", "b") else 0.8) + (3.6 if lay[p]["hasgrp"] else 0) + GAP
    axis_y = y - GAP + 0.3
    H = axis_y + 6.2
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([X0 / W, 0, (X1 - X0) / W, 1])
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(H, 0)
    ax.axis("off")
    key = {}
    for p, gl in tracks.items():
        yc = ytop[p]
        Lk = L[p]
        info = gl[0]
        ax.add_patch(Rectangle((0, yc - GH - 0.7), Lk, 2 * GH + 1.4, fc=BAND, ec="none", zorder=0))
        ax.plot([xlo, Lk + FL], [yc, yc], color="#9A9A9A", lw=0.5, zorder=1)
        ax.plot([0, Lk], [yc, yc], color=INK, lw=0.6, zorder=1)
        ybase = yc - GH - 0.9                    # base of the 45-degree labels
        pl, groups = lay[p]["pl"], lay[p]["groups"]
        n = collections.Counter()
        for i, g in enumerate(gl):
            if g.get("_skip"):
                continue
            lo, hi = g["_lo"], g["_hi"]
            full_l, full_r = float(g["draw_start"]) / 1000, float(g["draw_end"]) / 1000
            flat_l, flat_r = lo > full_l + 1e-6, hi < full_r - 1e-6
            arrow(ax, lo, hi, yc, g["draw_strand"], COL[g["class"]], head, flat_l, flat_r)
            n[g["class"]] += 1
            if ("g", i) in pl:
                _t, cx = pl[("g", i)]
                gx = (lo + hi) / 2
                ax.text(cx, ybase, g["label"], fontsize=PF.TEXT_PT, ha="left", va="bottom", rotation=45, rotation_mode="anchor",
                        color=INK, fontstyle="italic" if g["label_italic"] == "1" else "normal")
                if abs(cx - gx) > 0.5 * kb_per_mm:
                    ax.plot([gx, cx + 0.3 * kb_per_mm], [yc - GH - 0.1, ybase + 0.2], color="#666666", lw=0.3, zorder=2)
        for name, (lo, hi) in lay[p]["brk"].items():          # operon bracket and system name below the genes
            yb = yc + GH + 1.0
            ax.plot([lo, lo, hi, hi], [yb - 0.5, yb, yb, yb - 0.5], color=INK, lw=0.5, zorder=4)
            ax.text((lo + hi) / 2, yb + 0.35, name, fontsize=PF.TEXT_PT, ha="center", va="top", color=INK)
        for name in groups:                                   # DndD (split): one label over both ORFs
            if ("grp", name) in pl:
                _t, cx = pl[("grp", name)]
                lo, hi = groups[name]
                ax.text(cx, ybase, name, fontsize=PF.TEXT_PT, ha="left", va="bottom", rotation=45, rotation_mode="anchor", color=INK)
                if abs(cx - (lo + hi) / 2) > 0.5 * kb_per_mm:
                    ax.plot([(lo + hi) / 2, cx + 0.3 * kb_per_mm], [yc - GH - 0.1, ybase + 0.2], color="#666666", lw=0.3, zorder=2)
        for xb in (0, Lk):
            ax.plot([xb, xb], [yc - GH - 0.9, yc + GH + 0.9], color=INK, lw=1.0, zorder=6, solid_capstyle="butt")
        # tick marks every 10 kb under the track
        yt = yc + GH + 0.9
        for xk in range(0, int(Lk) + 1, 10):
            ax.plot([xk, xk], [yt, yt + 0.8], color=INK, lw=0.4)
        for s in sites:
            if s["record_uid"] == info["record_uid"] and p in ("a", "b"):
                ax.plot(float(s["draw_pos"]) / 1000, yc + GH + 1.6, marker="^", ms=3.2, color="black", mec="none", zorder=7,
                        clip_on=False)
        # title (3 lines): record, host lineage, note
        ytl = yc - lay[p]["h_above"] + 0.2
        ev = WHERE[p].format(gs=int(info["genome_start"]), ge=int(info["genome_end"]))
        ax.text(xlo, ytl, p, fontsize=PF.LETTER_PT, fontweight="bold", ha="left", va="top", color=INK)
        xt = xlo + 3.2 * kb_per_mm
        ax.text(xt, ytl + 0.1, f"{info['record_uid'].replace('|findel_', ' ')}, {ev}, {int(info['element_bp']):,} bp, "
                f"AF {float(info['af']):.2f}, {info['support']} reads", fontsize=PF.TEXT_PT, ha="left", va="top", color=INK)
        ax.text(xt, ytl + 3.3, HOST[p], fontsize=PF.TEXT_PT, ha="left", va="top", color=INK)
        ax.text(xt, ytl + 6.5, TITLES[p], fontsize=PF.TEXT_PT, ha="left", va="top", color=INK)
        key[p] = dict(n_genes=sum(n.values()), by_class=dict(n), label_zone_mm=round(lay[p]["ntier"], 1))
    # kb axis under the lowest track
    yl = axis_y
    ax.plot([0, 90], [yl, yl], color=INK, lw=0.6)
    for xk in range(0, 91, 10):
        ax.plot([xk, xk], [yl, yl + 0.9], color=INK, lw=0.6)
        ax.text(xk, yl + 1.3, str(xk), fontsize=PF.TEXT_PT, ha="center", va="top")
    ax.text(92.0, yl + 1.3, "kb", fontsize=PF.TEXT_PT, ha="left", va="top")
    # legend in the free space right of a and b
    used = {g["class"] for g in genes}
    h = [Patch(fc=c, ec=INK, lw=0.35, label=LEG.get(k, k)) for k, c in COL.items() if k in used]
    h.append(Patch(fc=BAND, ec="none", label="element"))
    h.append(Line2D([], [], color=INK, lw=1.0, marker="|", ms=7, mew=1.0, ls="", label="element boundary"))
    h.append(Line2D([], [], color="black", marker="^", ms=3.2, mec="none", ls="", label="single-base difference (a vs b)"))
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(LEG_X / W, 1 - LEG_Y / H), ncol=1,
               frameon=False, handlelength=1.5, handleheight=0.8, labelspacing=0.25, handletextpad=0.5, borderaxespad=0,
               fontsize=PF.TEXT_PT)
    PF.assert_text_sizes(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.fig_dir}/dnd_gene_maps.{ext}", dpi=300)
    plt.close(fig)

    cmd = "python " + " ".join(shlex.quote(x) for x in [os.path.relpath(__file__, os.path.dirname(HERE))] + sys.argv[1:])
    open(f"{a.fig_dir}/COMMAND.txt", "w").write(
        "export PATH=/home/shuaiw/miniconda3/envs/finddel/bin:$PATH\n"
        "/home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/dnd_gene_maps_data.py\n"
        "/home/shuaiw/miniconda3/envs/sv_bench/bin/" + cmd + "\n")
    open(f"{a.fig_dir}/README.md", "w").write(README.format(flank=a.flank // 1000))
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for fn in ("dnd_gene_maps.pdf", "dnd_gene_maps.png", "README.md", "COMMAND.txt", "dnd_gene_maps_source_data.csv",
                   "dnd_gene_maps_sites_source_data.csv"):
            if os.path.getsize(f"{a.fig_dir}/{fn}") < 5e6:
                shutil.copy(f"{a.fig_dir}/{fn}", f"{a.repo_copy}/{fn}")
    print("figure:", f"{a.fig_dir}/dnd_gene_maps.pdf", f"{a.fig_dir}/dnd_gene_maps.png")
    print("source data:", f"{a.fig_dir}/dnd_gene_maps_source_data.csv", f"{a.fig_dir}/dnd_gene_maps_sites_source_data.csv")
    print(f"page: {W} x {H:.1f} mm")
    for p, k in key.items():
        print(" ", p, k)


README = """# Gene maps of three InDel records that carry the DNA phosphorothioation cluster DndABCDE

Drawn by `bench/plot_dnd_gene_maps.py` from the source data in this folder (written by `bench/dnd_gene_maps_data.py`).

**Figure | Three InDels with the DndABCDE cluster.** Gene maps to scale (one kb scale, left-aligned); the element is the shaded
band between the two boundary lines, the grey genes outside it are the reference genome ({flank} kb each side).
**(a)** madison_200702a_39_C INS_5, a 50,227 bp integrative conjugative element (ICE; Gammaproteobacteria, Burkholderiales,
Thiobacillaceae, genus JADJCP01, AF 0.39, 31 reads), drawn reverse-complemented (x' = L + 1 - x, strands flipped, flanks
swapped) so that a and b have the same gene order. **(b)** madison_200702b_595_C DEL_13, the same ICE in the second sample of
the series (50,228 bp, AF 0.39, 8 reads); the two copies are in opposite orientation in the two records and differ by 5
single-base indels only (black triangles; the one in dndD splits it into two ORFs, DndD (split)). **(c)** madison_210120a_177_C
DEL_40, the 90.6 kb element of pair L7 of Figure 5d (large serine recombinase element shared at 100 % identity between this
Myxococcota genome and a CPR genome, Uhrbacteria CAIXDN01; AF 0.21, 2 reads).

## Classes (Okabe-Ito) and labels
- DNA phosphorothioation (Dnd, #0072B2): genes of dnd_gene_hits.tsv with score >= 100 or DndB..DndE (the weak DptH hit
  R22332_049, score 21.6, is not drawn as Dnd); label DndA..DndE; the product "DNA phosphorothioation-associated putative
  methyltransferase" = "PT MTase".
- other defense system (#CC79A7): DefenseFinder / MacSyFinder best_solution.tsv (AbiE: AbiEi, AbiEii; CBASS type III: CD-NTase,
  HORMA, TRIP13, SAVED; the Dnd rows of the same table are in the Dnd class); a bracket carries the system name.
- recombinase (#D55E00): product Integrase = "Int (YR)"; Pfam Phage_int_SAM_1 = "YR"; Pfam Resolvase + Recombinase = "LSR".
- transposase (#E69F00) "Tnp"; conjugation (#009E73): any gene with an annotation_conjscan entry or named trb* / traG / virB4 /
  eexN, label = gene name in italics; the conjugative DNA transfer family protein = "T4CP".
- replication / partition (#56B4E9): RepA, ParA (Soj), ParB, ParB-like (ParB/Sulfiredoxin domain protein).
- other annotated gene (#C4DCF0): product not "hypothetical protein" or any Pfam domain (so DUF-only products are in this
  class); labelled only when informative (short names: panel c from the Pfam -> name HAND table of bench/plot_fig5_lsr_host.py,
  a / b: helicase, ATPase 1,466 aa, phosphoesterase, RadC, TetR, LysR, T6SS protein, endonuclease); DUF-only genes are never
  labelled. unknown (white): hypothetical protein without a Pfam domain. flanking gene (#9A9A9A): reference genome, unnamed.
- Labels (45 degrees) sit above the genes, spread left to right (at least 3.55 mm apart); a leader line joins a displaced label to its gene; operon brackets (AbiE, CBASS type III) are drawn below the genes; DndD (split) = one label over both ORFs.

## Files
| file | content |
|---|---|
| dnd_gene_maps.pdf / .png | the figure (183 mm; PNG 300 dpi) |
| dnd_gene_maps_source_data.csv | one row per drawn gene: coordinates relative to the first element base (release frame) and as drawn, strand, product, Pfam, conjscan, class, label, group |
| dnd_gene_maps_sites_source_data.csv | one row per marked site: the 5 single-base differences between the two ICE copies (minimap2 -x asm5 --cs of a against b), in the frame of each record and as drawn |

## Inputs
- /groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-24_sides/context_genes.tsv (the gene set)
- /groups/banfield/projects/multienv/findel/batch/runs/2026-11-13_3323e5a/sludge_madison/<genome>/annot/sv_genes.tsv (names)
- /groups/banfield/projects/multienv/findel/dnd_screen/2026-12-12/dnd_gene_hits.tsv (Dnd genes)
- /groups/banfield/projects/multienv/findel/dnd_screen/2026-12-12/three_elements/defensefinder_all_models/best_solution.tsv
- /groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-24/complete_indels_ge500bp.tsv / .fna

## Commands
See COMMAND.txt (data step, then the plot step).
"""

if __name__ == "__main__":
    main()
