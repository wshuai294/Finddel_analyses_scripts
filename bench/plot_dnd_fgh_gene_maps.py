#!/usr/bin/env python
"""Figure: one chromosomal locus of two circular Methanocatella smithii genomes of one human gut sample, which carry two alternative
gene cassettes there: humangut_1_367_C a 2,152 bp cassette (RM type II), humangut_1_430_C a 12,982 bp cassette (DndFGH
restriction module, RM type IV). One page, 183 mm wide; every track = one genome's cassette with 5 kb of flank each side, one kb
scale; the two tracks are aligned on the left junction and the grey bands join the shared flanks. The lower track is drawn
reverse-complemented (same gene order as the upper one). The genome ANI is written in the title.

The nucleotide identity of each 5 kb flank between the two genomes is written on its band.

One band per aligned block: a segment that only one genome has is a gap between two bands.

Reads ONLY dnd_fgh_gene_maps_source_data.csv (one row per drawn gene), dnd_fgh_gene_maps_flank_identity_source_data.csv (one row
per flank) and dnd_fgh_gene_maps_flank_blocks_source_data.csv (one row per aligned block) of bench/dnd_fgh_gene_maps_data.py. Style, colours, arrows,
label spreading and brackets are those of bench/plot_dnd_gene_maps.py (imported, not copied).
usage (env sv_bench): python bench/plot_dnd_fgh_gene_maps.py [--fig-dir D] [--repo-copy D]
"""
import argparse
import collections
import csv
import math
import os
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
import plot_dnd_gene_maps as P  # noqa: E402  (arrow, spread, colours, constants)

F = P.F
MM, INK, BAND, GH, W, X0, X1 = P.MM, P.INK, P.BAND, P.GH, P.W, P.X0, P.X1
FLANK_BAND = "#E3E3E3"
METH = "methylation-based defense system"        # RM type II and RM type IV; drawn in the colour of "other defense system"
COL = collections.OrderedDict((METH if k == "other defense system" else k, c) for k, c in P.COL.items())
LEG = {"DNA phosphorothioation (Dnd)": "PT-dependent restriction (DndFGH)", METH: METH,
       "other annotated gene": "other annotated gene", "flanking gene (genome)": "flanking gene (genome)"}
FL = 5.0                     # kb of flank
LEG_X, LEG_Y = 126.0, 2.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", default=f"{F}/bench/figures/dnd_fgh_gene_maps")
    ap.add_argument("--repo-copy", default=None)
    a = ap.parse_args()
    genes = list(csv.DictReader(open(f"{a.fig_dir}/dnd_fgh_gene_maps_source_data.csv")))
    ident = {r["flank"]: r for r in csv.DictReader(open(f"{a.fig_dir}/dnd_fgh_gene_maps_flank_identity_source_data.csv"))}
    blocks = list(csv.DictReader(open(f"{a.fig_dir}/dnd_fgh_gene_maps_flank_blocks_source_data.csv")))
    tr = collections.OrderedDict()               # ("", track) -> genes; one panel, tracks upper / lower
    for g in genes:
        tr.setdefault(("", g["track"]), []).append(g)
    panels = [""]
    L = {k: int(v[0]["cassette_bp"]) / 1000 for k, v in tr.items()}
    xlo, xhi = -FL, max(L.values()) + FL
    kpm = (xhi - xlo) / (X1 - X0)                # kb per mm
    head, gap = 1.7 * kpm, P.LABEL_GAP_MM * kpm

    fig0 = plt.figure(figsize=(W * MM, 100 * MM))
    r0 = fig0.canvas.get_renderer()

    def width_kb(text):
        t = fig0.text(0, 0, text, fontsize=PF.TEXT_PT)
        w = t.get_window_extent(r0).width / fig0.dpi / MM * kpm
        t.remove()
        return w

    lay = {}
    for k, gl in tr.items():
        Lk, items, groups = L[k], [], collections.OrderedDict()
        for i, g in enumerate(gl):
            lo, hi = sorted((float(g["draw_start"]) / 1000 - 0.0005, float(g["draw_end"]) / 1000))
            g["_lo"], g["_hi"] = max(lo, xlo), min(hi, Lk + FL)
            if g["group"]:
                glo, ghi = groups.get(g["group"], (g["_lo"], g["_hi"]))
                groups[g["group"]] = (min(glo, g["_lo"]), max(ghi, g["_hi"]))
            if g["label"]:
                items.append(((g["_lo"] + g["_hi"]) / 2, width_kb(g["label"]), i))
        items.sort(key=lambda v: v[0])
        anc = P.spread([v[0] + 0.3 * kpm for v in items], gap)
        for i in range(len(anc) - 2, -1, -1):
            anc[i] = min(anc[i], anc[i + 1] - gap)
        for i, v in enumerate(items):
            anc[i] = min(anc[i], xhi - (v[1] / kpm * 0.7071 + 1.0) * kpm)
        anc = [max(x, xlo) for x in anc]
        for i in range(1, len(anc)):
            anc[i] = max(anc[i], anc[i - 1] + gap)
        hlab = max([v[1] / kpm * 0.7071 + 2.0 for v in items] + [0])
        lay[k] = dict(pl={v[2]: x for v, x in zip(items, anc)}, groups=groups, hlab=hlab)
    plt.close(fig0)

    BR = 4.4                                      # bracket zone (line + text), mm
    y, rows = 1.5, {}
    for p in panels:
        ku, kl = (p, "upper"), (p, "lower")
        r = dict(ytitle=y)
        y += 3.5 + 3.3                            # panel title, upper track title
        y += lay[ku]["hlab"] + GH + 0.9
        r["yu"] = y
        bu = BR if lay[ku]["groups"] else 1.0
        bl = BR if lay[kl]["groups"] else 1.0
        r["yl"] = y + 2 * GH + 1.8 + bu + bl + 2.2
        r["bu"], r["bl"] = bu, bl
        y = r["yl"] + GH + 0.9 + lay[kl]["hlab"] + 0.4
        r["ylt"] = y                              # title of the lower track
        y += 3.4 + 2.4
        rows[p] = r
    axis_y = y - 1.0
    H = axis_y + 5.8
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([X0 / W, 0, (X1 - X0) / W, 1])
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(H, 0)
    ax.axis("off")
    xt = xlo + 3.2 * kpm
    summary = {}
    for p in panels:
        ku, kl = (p, "upper"), (p, "lower")
        r = rows[p]
        iu, il = tr[ku][0], tr[kl][0]
        # bands between the tracks: shared left flank (rectangle) and shared right flank (slanted)
        top, bot = r["yu"] + GH + 0.9, r["yl"] - GH - 0.9
        Lu, Ll = L[ku], L[kl]
        quad = {}
        for b in blocks:                              # one band per aligned block (positions relative to each cassette)
            ou, ol = (0, 0) if b["flank"] == "left" else (Lu, Ll)
            u0, u1 = ou + (int(b["upper_start"]) - 1) / 1000, ou + int(b["upper_end"]) / 1000
            l0, l1 = ol + (int(b["lower_start"]) - 1) / 1000, ol + int(b["lower_end"]) / 1000
            ax.add_patch(Polygon([(u0, top), (u1, top), (l1, bot), (l0, bot)], fc=FLANK_BAND, ec="none", zorder=0))
            if b["flank"] not in quad or u1 - u0 > quad[b["flank"]][1] - quad[b["flank"]][0]:
                quad[b["flank"]] = (u0, u1, l0, l1)   # the longest block of the flank carries the identity label
        # identity of each flank between the two genomes, on its band (the right one along the slant of the band)
        for side, fr in (("left", 0.5), ("right", 0.3)):     # right: nearer the upper track, clear of the lower track's brackets
            u0, u1, l0, l1 = quad[side]
            cu, cl = (u0 + u1) / 2, (l0 + l1) / 2
            ang = -math.degrees(math.atan2(bot - top, (cl - cu) / kpm)) if abs(cl - cu) > 1.0 else 0
            ax.text(cu + (cl - cu) * fr, top + (bot - top) * fr, f"{float(ident[side]['identity_percent']):.2f} % identity",
                    fontsize=PF.TEXT_PT, ha="center", va="center", rotation=ang, rotation_mode="anchor", color=INK, zorder=3)
        species = r"$\it{" + iu["species"].replace(" ", r"\ ") + "}$"
        sample = iu["genome"].rsplit("_", 2)[0]
        ax.text(xlo, r["ytitle"] + 0.1, f"{species}, two strains of human gut sample {sample}, genome ANI "
                f"{float(iu['ani_percent']):.2f} %", fontsize=PF.TEXT_PT, ha="left", va="top", color=INK)
        title = {}
        for k, it in ((ku, iu), (kl, il)):
            title[k] = (f"{it['genome']}: {int(it['cassette_bp']):,} bp cassette (genome {int(it['genome_start']):,}-"
                        f"{int(it['genome_end']):,})"
                        + (", drawn reverse-complemented" if it["drawn_reverse_complemented"] == "1" else ""))
        ax.text(xlo, r["ytitle"] + 3.6, title[ku], fontsize=PF.TEXT_PT, ha="left", va="top", color=INK)
        ax.text(xlo, r["ylt"], title[kl], fontsize=PF.TEXT_PT, ha="left", va="top", color=INK)
        for k, yc, upper in ((ku, r["yu"], True), (kl, r["yl"], False)):
            gl, Lk, ly = tr[k], L[k], lay[k]
            ax.add_patch(Rectangle((0, yc - GH - 0.7), Lk, 2 * GH + 1.4, fc=BAND, ec="none", zorder=0))
            ax.plot([xlo, Lk + FL], [yc, yc], color="#9A9A9A", lw=0.5, zorder=1)
            ax.plot([0, Lk], [yc, yc], color=INK, lw=0.6, zorder=1)
            sgn = -1 if upper else 1                           # label side: up for the upper track, down for the lower
            ybase = yc + sgn * (GH + 0.9)
            n = collections.Counter()
            for i, g in enumerate(gl):
                lo, hi = g["_lo"], g["_hi"]
                P.arrow(ax, lo, hi, yc, g["draw_strand"], COL[g["class"]], head)
                n[g["class"]] += 1
                if i in ly["pl"]:
                    cx = ly["pl"][i]
                    ax.text(cx, ybase, g["label"], fontsize=PF.TEXT_PT, ha="left", va="bottom" if upper else "top",
                            rotation=45 if upper else -45, rotation_mode="anchor", color=INK)
                    gx = (lo + hi) / 2
                    if abs(cx - gx) > 0.5 * kpm:
                        ax.plot([gx, cx + 0.3 * kpm], [yc + sgn * (GH + 0.1), ybase - sgn * 0.2], color="#666666", lw=0.3, zorder=2)
            for name, (lo, hi) in ly["groups"].items():         # brackets on the side of the gap between the tracks
                yb = yc + (GH + 1.0) * (-sgn)
                ax.plot([lo, lo, hi, hi], [yb + sgn * 0.5, yb, yb, yb + sgn * 0.5], color=INK, lw=0.5, zorder=4)
                ax.text((lo + hi) / 2, yb - sgn * 0.35, name, fontsize=PF.TEXT_PT, ha="center",
                        va="top" if upper else "bottom", color=INK)
            for xb in (0, Lk):
                ax.plot([xb, xb], [yc - GH - 0.9, yc + GH + 0.9], color=INK, lw=1.0, zorder=6, solid_capstyle="butt")
            summary[f"{k[1]} {gl[0]['genome']} {gl[0]['rec']}"] = dict(n_genes=len(gl), by_class=dict(n))
    ax.plot([xlo, xhi], [axis_y, axis_y], color=INK, lw=0.6)
    for xk in range(-5, int(xhi) + 1, 5):
        ax.plot([xk, xk], [axis_y, axis_y + 0.9], color=INK, lw=0.6)
        ax.text(xk, axis_y + 1.3, str(xk), fontsize=PF.TEXT_PT, ha="center", va="top")
    ax.text(xhi - 0.2, axis_y - 0.9, "kb from the left junction", fontsize=PF.TEXT_PT, ha="right", va="bottom", color=INK)
    used = {g["class"] for g in genes}
    h = [Patch(fc=c, ec=INK, lw=0.35, label=LEG[k]) for k, c in COL.items() if k in used]
    h += [Patch(fc=BAND, ec="none", label="cassette"), Patch(fc=FLANK_BAND, ec="none", label="shared flank"),
          Line2D([], [], color=INK, lw=1.0, marker="|", ms=7, mew=1.0, ls="", label="cassette boundary")]
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(LEG_X / W, 1 - LEG_Y / H), ncol=1, frameon=False, handlelength=1.5,
               handleheight=0.8, labelspacing=0.25, handletextpad=0.5, borderaxespad=0, fontsize=PF.TEXT_PT)
    PF.assert_text_sizes(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.fig_dir}/dnd_fgh_gene_maps.{ext}", dpi=300)
    plt.close(fig)
    open(f"{a.fig_dir}/README.txt", "w").write(README)
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for fn in ("dnd_fgh_gene_maps.pdf", "dnd_fgh_gene_maps.png", "dnd_fgh_gene_maps_source_data.csv",
                   "dnd_fgh_gene_maps_flank_identity_source_data.csv", "dnd_fgh_gene_maps_flank_blocks_source_data.csv",
                   "README.txt"):
            if os.path.getsize(f"{a.fig_dir}/{fn}") < 5e6:
                shutil.copy(f"{a.fig_dir}/{fn}", f"{a.repo_copy}/{fn}")
    print(f"figure: {a.fig_dir}/dnd_fgh_gene_maps.pdf, .png\npage: {W} x {H:.1f} mm")
    for k, v in summary.items():
        print(" ", k, v)


README = """One locus, two cassettes: the DndFGH (DptFGH) restriction module in one of two co-existing Methanocatella smithii strains
======================================================================================================================

What it shows: two circular Methanocatella smithii genomes of one human gut sample (humangut_1, genome ANI 99.18 %, skani) carry
two alternative gene cassettes at ONE chromosomal locus.
 upper  humangut_1_367_C: 2,152 bp cassette (genome 1,621,803-1,623,954; RM type II MTase + REase).
 lower  humangut_1_430_C: 12,982 bp cassette (genome 1,335,969-1,348,950; DndF, DndG, DndH as two ORFs, RM type IV = McrB-like + McrC-like),
        drawn reverse-complemented (x' = L + 1 - x, strands flipped) so that the gene order matches the upper track.
Each track is the genome's own sequence with 5 kb of flank each side, one kb scale (0 = left junction); grey bands join the shared
flanks and carry the nucleotide identity of that flank between the two genomes (matches / (matches + mismatches) of the aligned
columns, minimap2 -x asm20; left 97.17 %, right 99.18 %; indels apart). One band per aligned block: the gap in the left band is a
472 bp segment that only humangut_1_367_C has, 414 to 885 bp before the cassette = one 142 aa gene, a paralogue (59 % aa identity)
of the 144 aa gene next to it, so the left flank holds six genes in humangut_1_367_C and five in humangut_1_430_C. Flank genes are named from Pfam 36 (FtsY, CapA-like, Na+ symporter, NUDIX, nuclease-helicase, tautomerase, dUTPase-like, TPP
enzyme; a gene with no Pfam domain or only a DUF has no name), on the upper track only; the
McrC-like gene is assigned by hand (column note of the source data). The label "MTase (m6A, GATC)" of the RM type II methyltransferase
is by homology, not measured (the sample has no kinetics): Pfam MethyltransfD12 (Dam class, N6-adenine), 99.7 % aa to the putative
MTases of M. smithii DSM 2374 and GRAZ-2, and every characterized REBASE relative recognises GATC (M.TspX514I 54.2 %, M.MjaIII
50.5 %, M1.MboI 44.6 %); its REase (Pfam DpnII) is nearest to MjaIII, DpnII and MboI, which cut unmethylated GATC (column note;
F/dnd_screen/2026-12-12/fgh_questions/q3/q_vs_all.m8). The restriction genes are labelled DndF, DndG, DndH; the DefenseFinder
profiles that call them are named DptF, DptG, DptH (the same genes under the dpt names of Xu et al. 2010), and the column dnd_gene
of the source data keeps the profile name. Dnd genes:
dnd_screen/2026-12-12/dnd_gene_hits.tsv; other defense systems: DefenseFinder 2.0.2 (fgh_elements/df/best_solution.tsv); Pfam 36
(fgh_elements/fgh.pfam.domtbl).
Finddel reports this difference as one replacement record in each genome (humangut_1_367_C|findel_REP_73,
humangut_1_430_C|findel_REP_42; column record_uid of the source data). The figure does not use that name or an allele frequency:
every junction-spanning read carries either the 367 flanks with the 2,152 bp cassette (123 reads) or the 430 flanks with the
12,982 bp cassette (471 reads), none a mixed combination (F/dnd_screen/2026-12-12/fgh_elements/README.txt), so the records are a
difference between the two strains.

Files: dnd_fgh_gene_maps.pdf / .png (300 dpi), dnd_fgh_gene_maps_source_data.csv (one row per drawn gene; ani_percent on every row),
dnd_fgh_gene_maps_flank_identity_source_data.csv (one row per flank: matches, mismatches, identity, indels),
dnd_fgh_gene_maps_flank_blocks_source_data.csv (one row per aligned block = one band).
Inputs (F = /groups/banfield/projects/multienv/findel): F/release/indel_mobility_gene_2026-11-24_sides/context_genes.tsv,
F/release/complete_indels_2026-11-24/complete_indels_ge500bp.tsv (and the two genome FASTAs it names, for skani),
F/dnd_screen/2026-12-12/{dnd_gene_hits.tsv, fgh_elements/}.

Regenerate (from /home/shuaiw/Findel):
python bench/dnd_fgh_gene_maps_data.py
/home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_dnd_fgh_gene_maps.py --repo-copy bench/figures/dnd_fgh_gene_maps
"""

if __name__ == "__main__":
    main()
