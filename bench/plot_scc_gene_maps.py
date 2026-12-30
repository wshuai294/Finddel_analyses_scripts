#!/usr/bin/env python
"""Figure: gene maps of the three staphylococcal cassette chromosome (SCC) elements found as InDels in release
complete_indels_2026-11-24, one compact page (183 mm wide), with the element boundaries.

One track per element, to scale, every track drawn with rlmH (orfX) to its left. The element = the shaded band
between the two boundary lines; outside it, the genes of the reference genome within the flank window (grey, named by
their best Pfam domain where the protein is known). Arrows = CDS coloured by class, hatched box = CRISPR array; a gene
of interest is named above the track, an operon drawn as one unit (type III-A CRISPR-Cas, type I
restriction-modification) gets a bracket. Triangles = the ccr attachment core (ISS, 18 bp).

Reads ONLY the source data of bench/scc_gene_maps_data.py in --fig-dir (scc_gene_maps_source_data.csv, one row per
gene; scc_gene_maps_sites_source_data.csv, one row per att feature). Writes scc_gene_maps.pdf / .png (300 dpi),
README.md, COMMAND.txt; --repo-copy DIR copies the PDF / PNG / README.
usage (env sv_bench): python bench/plot_scc_gene_maps.py [--fig-dir D] [--repo-copy D] [--flank 3000]
"""
import argparse
import collections
import csv
import os
import re
import shlex
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon, Rectangle

F = "/groups/banfield/projects/multienv/findel"
HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 6, "pdf.fonttype": 42, "ps.fonttype": 42, "hatch.linewidth": 0.4})
MM = 1 / 25.4
INK = "#222222"
FLANKC = "#9A9A9A"
BAND = "#FFF6DC"                            # the element (inserted sequence)
ATT = "#000000"
# Okabe-Ito, the classes of the CPR gene maps where they overlap (bench/cpr_gene_map_common.py)
COL = collections.OrderedDict([
    ("ccr recombinase (LSR)", "#D55E00"),
    ("methicillin resistance (mec)", "#0072B2"),
    ("transposase / IS", "#E69F00"),
    ("SCC replication (cch, ssb, primase, polA)", "#009E73"),
    ("defense (CRISPR-Cas, restriction-modification)", "#CC79A7"),
    ("other annotated gene", "#C4DCF0"),
    ("unknown", "#FFFFFF"),
    ("flanking gene (reference genome)", FLANKC),
])
ITALIC = {"ccrA", "ccrB", "ccrC", "mecA", "mecR1", "cch1", "ssb", "polA", "tnp", "rlmH"}
SHORT = {"mecR1 (5' truncated)": r"$\Delta\mathit{mecR1}$", "hsdR fragment": r"$\Delta\mathit{hsdR}$",
         "rlmH (orfX)": r"$\mathbf{\mathit{rlmH}}$ ($\mathit{orfX}$)"}
GH = 0.30                                   # half height of a gene arrow, in track units


def fmt_label(lab):
    if lab in SHORT:
        return SHORT[lab]
    head, _, tail = lab.partition(" ")
    if head in ITALIC:
        return rf"$\mathit{{{head}}}$" + (f" {tail}" if tail else "")
    return lab


def fmt_element(text):
    """Gene names of an element description in italics."""
    return re.sub(r"(?<=SCC)mec\b|\b(?:mecA|mecR1|ccrC|ccrAB|mec|rlmH)\b", lambda m: rf"$\mathit{{{m.group(0)}}}$", text)


def spread(xs, gap):
    """Label anchors left to right, each at least `gap` after the one before."""
    out = []
    for x in xs:
        out.append(x if not out else max(x, out[-1] + gap))
    return out


def arrow(ax, x0, x1, y, strand, color, head, flat=False, **kw):
    """A gene arrow from x0 to x1 (kb) pointing with the strand; flat = the head end is cut by the window."""
    h = 0 if flat else min(head, (x1 - x0) * 0.6)
    if strand == "+":
        pts = [(x0, y - GH), (x1 - h, y - GH), (x1, y), (x1 - h, y + GH), (x0, y + GH)]
    else:
        pts = [(x1, y - GH), (x0 + h, y - GH), (x0, y), (x0 + h, y + GH), (x1, y + GH)]
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec=INK, lw=0.35, joinstyle="miter", **kw))


def kb(bp):
    return f"{bp / 1000:.1f} kb" if bp >= 1000 else f"{bp} bp"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", default=f"{F}/bench/figures/scc_gene_maps")
    ap.add_argument("--repo-copy", default=None)
    ap.add_argument("--flank", type=int, default=3000, help="bp of reference genome drawn on each side")
    a = ap.parse_args()
    genes = list(csv.DictReader(open(f"{a.fig_dir}/scc_gene_maps_source_data.csv")))
    sites = list(csv.DictReader(open(f"{a.fig_dir}/scc_gene_maps_sites_source_data.csv")))
    tracks = collections.OrderedDict()
    for g in genes:
        tracks.setdefault(g["record_uid"], []).append(g)
    info = {u: gl[0] for u, gl in tracks.items()}
    L = {u: int(info[u]["element_bp"]) for u in tracks}
    flip = {u: info[u]["flip"] == "1" for u in tracks}
    Lmax, FL = max(L.values()) / 1000, a.flank / 1000

    def tx(u, pos):                           # release coordinate (bp, element start = 1) -> plotted kb
        return (L[u] - float(pos) + 1) / 1000 if flip[u] else float(pos) / 1000

    DY = 2.35                                 # distance between tracks
    ypos = {u: -i * DY for i, u in enumerate(tracks)}
    W, H = 183, 80
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([0.008, 0.125, 0.984, 0.87])
    head = (Lmax + 2 * FL) * 0.006
    key = {}

    for u, gl in tracks.items():
        y, Lk = ypos[u], L[u] / 1000
        ax.add_patch(Rectangle((0, y - GH - 0.14), Lk, 2 * GH + 0.28, fc=BAND, ec="none", zorder=0))
        ax.plot([-FL, 0], [y, y], color=FLANKC, lw=0.5, zorder=1)
        ax.plot([Lk, Lk + FL], [y, y], color=FLANKC, lw=0.5, zorder=1)
        ax.plot([0, Lk], [y, y], color=INK, lw=0.6, zorder=1)
        labels, groups = [], collections.OrderedDict()
        for g in gl:
            x0, x1 = sorted((tx(u, g["start"]), tx(u, g["end"])))
            strand = g["strand"]
            if flip[u] and strand in "+-":
                strand = "+" if strand == "-" else "-"
            lo, hi = max(x0, -FL), min(x1, Lk + FL)           # a flank gene is cut at the window
            if hi - lo <= 0:
                continue
            flat = (strand == "+" and hi < x1) or (strand == "-" and lo > x0)
            if g["feature_type"] == "crispr":
                ax.add_patch(Rectangle((lo, y - GH * 0.8), hi - lo, GH * 1.6, fc="#FFFFFF", ec=COL[g["class"]],
                                       hatch="||||||", lw=0.5, zorder=3))
            else:
                arrow(ax, lo, hi, y, strand, COL[g["class"]], head, flat=flat, zorder=3)
            if g["group"]:
                glo, ghi = groups.get(g["group"], (lo, hi))
                groups[g["group"]] = (min(glo, lo), max(ghi, hi))
            elif g["label"]:
                labels.append(((lo + hi) / 2, fmt_label(g["label"]),
                               "#555555" if g["where"] != "element" and g["label"] not in ("rlmH (orfX)", "mecA")
                               else INK))
        # the element boundaries, over the genes (a gene may run across one)
        for xb in (0, Lk):
            ax.plot([xb, xb], [y - GH - 0.24, y + GH + 0.24], color=INK, lw=1.0, zorder=6, solid_capstyle="butt")
        # ccr attachment cores
        for s in sites:
            if s["record_uid"] == u and s["feature"] == "ISS":
                xs = (tx(u, s["start"]) + tx(u, s["end"])) / 2
                ax.plot(xs, y - GH - 0.20, marker="^", ms=3.4, color=ATT, mec="none", zorder=7, clip_on=False)
        labels.sort()
        for x, (_x, lab, c) in zip(spread([v[0] for v in labels], (Lmax + 2 * FL) * 0.0135), labels):
            ax.text(x, y + GH + 0.09, lab, fontsize=5.2, rotation=45, ha="left", va="bottom", rotation_mode="anchor",
                    color=c)
        for name, (lo, hi) in groups.items():
            yb = y + GH + 0.15
            ax.plot([lo, lo, hi, hi], [yb - 0.06, yb, yb, yb - 0.06], color=INK, lw=0.5)
            ax.text((lo + hi) / 2, yb + 0.05, name, fontsize=5.2, ha="center", va="bottom", color=INK)
        r = info[u]
        genus, _, sp = r["species"].partition(" ")
        rid = u.replace("|findel_", " ")
        gs, ge = int(r["genome_start"]), int(r["genome_end"])
        if r["type"] == "REP":
            size = f"{kb(L[u])} in place of {kb(int(r['removed_bp']))} ({gs:,} to {ge:,})"
        else:
            size = f"{kb(L[u])} inserted at {gs:,}"
        dr = next((s for s in sites if s["record_uid"] == u and s["feature"].startswith("direct_repeat")
                   and int(s["end"]) - int(s["start"]) + 1 >= 10), None)
        dr_txt = f", {int(dr['end']) - int(dr['start']) + 1} bp direct repeat at both ends" if dr else ""
        title = (rf"$\bf{{{chr(96 + list(tracks).index(u) + 1)}}}$  $\it{{{genus[0]}.\ {sp}}}$ {rid}, "
                 f"{fmt_element(r['element'])}: {size}, {kb(int(r['bp_from_rlmH_3prime_end']))} from the 3' end of "
                 rf"$\mathit{{rlmH}}${dr_txt}; AF {float(r['af']):.2f}, {r['support']} reads")
        ax.text(-FL, y - GH - 0.42, title, fontsize=5.5, ha="left", va="top", color=INK)
        key[u] = dict(element_bp=L[u], flip=int(flip[u]), bp_from_rlmH=int(r["bp_from_rlmH_3prime_end"]),
                      iss=[(int(s["start"]), s["sequence"]) for s in sites
                           if s["record_uid"] == u and s["feature"] == "ISS"],
                      direct_repeat=dr["note"] if dr else "none",
                      inverted_repeat=next(s["note"] for s in sites if s["record_uid"] == u
                                           and s["feature"] == "terminal_inverted_repeat_test"))

    ytop = max(ypos.values())                 # the scale bar sits right of the first (shorter) track
    xr = Lmax + FL
    ax.plot([xr - 5, xr], [ytop + 0.25, ytop + 0.25], color=INK, lw=0.8)
    ax.text(xr - 2.5, ytop + 0.17, "5 kb", fontsize=5.5, ha="center", va="top")
    ax.set_xlim(-FL - (Lmax + 2 * FL) * 0.004, xr + 1.9)          # room for the last flank gene's name
    ax.set_ylim(min(ypos.values()) - GH - 0.80, ytop + GH + 1.32)
    ax.axis("off")
    used = {g["class"] for g in genes}
    h = [Patch(fc=c, ec=INK, lw=0.35, label=k) for k, c in COL.items() if k in used]
    h.append(Patch(fc="#FFFFFF", ec=COL["defense (CRISPR-Cas, restriction-modification)"], hatch="||||||", lw=0.5,
                   label="CRISPR array"))
    h.append(Patch(fc=BAND, ec="none", label="element (the inserted sequence)"))
    h.append(Line2D([], [], color=INK, lw=1.0, marker="|", ms=7, mew=1.0, ls="", label="element boundary"))
    h.append(Line2D([], [], color=ATT, marker="^", ms=3.4, mec="none", ls="",
                    label=r"$\it{ccr}$ attachment core (ISS, 18 bp)"))
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.004, 0.0), ncol=4, fontsize=5.3, frameon=False,
               handlelength=1.4, handleheight=0.8, columnspacing=1.2, labelspacing=0.3)
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.fig_dir}/scc_gene_maps.{ext}", dpi=300)
    plt.close(fig)

    cmd = "python " + " ".join(shlex.quote(x) for x in [os.path.relpath(__file__, os.path.dirname(HERE))] + sys.argv[1:])
    open(f"{a.fig_dir}/COMMAND.txt", "w").write("python bench/scc_gene_maps_data.py\n" + cmd + "\n")
    with open(f"{a.fig_dir}/README.md", "w") as fo:
        fo.write(
            "# Gene maps of the three SCC elements among the InDels, with their boundaries\n\n"
            "Drawn by `bench/plot_scc_gene_maps.py` from the source data in this folder (written by "
            "`bench/scc_gene_maps_data.py`). The three records are the only InDels of release "
            "complete_indels_2026-11-24 with a cassette chromosome recombinase (ccr) gene.\n\n"
            "**Figure | The staphylococcal cassette chromosome elements found as InDels.** Gene maps to scale; the "
            "element is the shaded band between the two boundary lines, the genes outside it are the reference "
            f"genome ({a.flank / 1000:g} kb each side), and every element is drawn with *rlmH* (*orfX*) to its left "
            "(a and c: the reverse complement of the release orientation). Triangles, the *ccr* attachment core "
            "(ISS). **(a)** SCC*mec* with *mecA* and two *ccrC* units, inserted 27 bp from the 3' end of *rlmH* and "
            "bounded by a 41 bp direct repeat that holds the ISS. **(b)** The *ccrAB* module of an SCC*mec*, inserted "
            "next to the *mecA* of the reference genome. **(c)** An SCC with *ccrAB*, a type III-A CRISPR-Cas system "
            "and a type I restriction-modification system.\n\n"
            "None of the three has a terminal inverted repeat (best match of the two 300 bp ends: 10 to 22 bp), and "
            "none is at a tRNA gene (no tRNA within 100 bp of a boundary).\n\n"
            "| file | content |\n|---|---|\n"
            "| scc_gene_maps.pdf / .png | the figure (183 mm) |\n"
            "| scc_gene_maps_source_data.csv | one row per gene (element and flanks): record, element length, genome "
            "interval, rlmH position and distance, AF, support, coordinates relative to the first base of the "
            "element (release orientation; `flip` = 1 is drawn as the reverse complement), class, label, operon "
            "group |\n"
            "| scc_gene_maps_sites_source_data.csv | one row per att feature: ISS hits, the direct repeat across each "
            "junction, the terminal inverted repeat test |\n")
    if a.repo_copy:
        os.makedirs(a.repo_copy, exist_ok=True)
        for fn in ("scc_gene_maps.pdf", "scc_gene_maps.png", "README.md", "COMMAND.txt"):
            shutil.copy(f"{a.fig_dir}/{fn}", f"{a.repo_copy}/{fn}")
    print("figure:", f"{a.fig_dir}/scc_gene_maps.pdf", f"{a.fig_dir}/scc_gene_maps.png")
    print("source data:", f"{a.fig_dir}/scc_gene_maps_source_data.csv", f"{a.fig_dir}/scc_gene_maps_sites_source_data.csv")
    for u, k in key.items():
        print(f"  {u}: {k}")


if __name__ == "__main__":
    main()
