#!/usr/bin/env python
"""The CRISPR figure (paper_final/fig_crispr; was Figure A, shuai 2026-11-15 / 16) and its supplementary figures: CRISPR
arrays that change inside one population, read on single molecules; the cases where the new spacers are against a
polymorphic prophage of the same genome; the MGE-host links the read-level spacers add. Reads only the files of
bench/fig_crispr_data.py and bench/crispr_spacer_linkage_fig_data.py.

Main figure (fig_crispr), three panels:
  a  per environment (natural communities), the share of the arrays with >= 30 leader reads that show gain (cells
     differ in their leader-most spacer) and loss (spacers missing inside the array) inside the population, in the
     clone; the number of arrays at each bar (the intervals and the two controls are on the supplementary panels)
  b  Limosilactobacillus mucosae: the array of the assembly; what single reads carry at the leader end (one row per
     state, one box per spacer, bar = reads); the polymorphic prophages of the genome as the colour key
  c  ten samples, one row each: the spacers of their arrays (assembled + only in reads that hold the array) and the
     MGE-host links (host genome x target contig, MGE by geNomad, >= 2 matching spacers) from the assembled spacers +
     the links the read-level spacers add
Supplementary figure 1 (fig_crispr_supp1_dynamics):
  a  the screen of the Finddel records (nested counts) and polymorphic against fixed spacers matching an own prophage
  b  protospacer flanks per Cas type (information logo)
  c  Megasphaera elsdenii, the type I-F array: the leader-end states of one sample, the four samples as a table
  d  Thiobacillaceae JADJCP01, two CRISPR systems against one prophage: states of replicate B, both replicates
  e  variable positions of the prophage in the reads: PAM and seed, rest of the protospacer, rest of the prophage
  f  new spacers found in one or several samples      g  perfect matches, polymorphic against fixed spacers
Supplementary figure 2 (fig_crispr_supp2_spacer_profile): hyperdiverse arrays, leader against trailer end, gain and
  loss by Cas type, polymorphic gaps, gain and loss by phylum, where on the prophage the new spacers come from.
Supplementary figure 3 (fig_crispr_supp3_exclusion):
  a  per array x prophage x sample: share of the cells with the prophage + share with a new leader spacer against it
  b  the same two shares as a scatter; on the dashed line they add up to 1
  c  the L. mucosae chromosome: the polymorphic prophages (share of the cells, size) and the type II-A locus
In a box: a number = the position of that spacer in the array of the assembly from the leader, a letter = a spacer
absent from the assembly (the same letter is the same spacer within one block of states; most reads first).
A spacer box: grey = a spacer of the assembly, ink outline = a spacer absent from the assembly, colour = it matches
(<= 2 edits) a polymorphic prophage of the same genome (the prophage's colour), a second colour in the corner = it
matches a second prophage site as well, hatched colour = no assembled sequence matches it but raw reads of the sample
hold its protospacer on a rare relative of that prophage (bench/crispr_prophage_raw_sources.py), pale violet = it
matches another element of the sample, beige = the genome elsewhere, hatched grey = its protospacer is in raw reads
that no assembled sequence explains.
Style = Figure 2 / 3 (panel letters only, a point on its interval, bars with the number at the end, Okabe-Ito).
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_fig_crispr.py [--repo-copy DIR]
"""
import argparse
import collections
import math
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import PathPatch, Polygon, Rectangle  # noqa: E402
from matplotlib.textpath import TextPath  # noqa: E402
from matplotlib.transforms import Affine2D  # noqa: E402

F = "/groups/banfield/projects/multienv/findel/bench/figures/fig_crispr_2026-11-20"   # 77 samples, asthma cohort excluded (2026-11-16: 88; fig_crispr = 85)
plt.rcParams.update({"hatch.linewidth": 0.5, "font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6,
                     "ytick.labelsize": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "xtick.major.size": 2, "ytick.major.size": 2, "pdf.fonttype": 42, "font.family": "DejaVu Sans",
                     "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4
W, H = 183, 230
INK, MUTED, GRID = "#222222", "#666666", "#DDDDDD"
REF_C, NEW_EDGE = "#D0D0D0", INK
PRO_C = ["#E69F00", "#56B4E9", "#CC79A7", "#009E73", "#D55E00", "#0072B2"]
OTHER_C = {"free phage genome of the sample": "#B8A9D9", "other polymorphic record": "#B8A9D9",
           "other contig of the sample assembly": "#B8A9D9", "genome elsewhere": "#EAD9B0", "no match": "white"}
ORG_C = {"Limosilactobacillus mucosae": "#0072B2", "Megasphaera elsdenii": "#D55E00",
         "Thiobacillaceae JADJCP01": "#009E73", "Methanoperedens": "#CC79A7"}
BASE_C = {"A": "#009E73", "C": "#0072B2", "G": "#E69F00", "T": "#D55E00"}
RAW_P, RAW_O = "relative of a prophage, raw reads only", "raw reads only"
HATCH = "//////"


def ital(name):
    genus = name.split()
    if name.startswith("Thiobacillaceae"):
        return "Thiobacillaceae JADJCP01"
    return "$\\it{" + "\\ ".join(genus) + "}$"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fig-dir", default=F)
    ap.add_argument("--repo-copy", default=None)
    ap.add_argument("--layout", choices=("sample", "environment"), default="environment",
                    help="main figure: sample = a (arrays by environment), b, c (spacers and links per sample); environment "
                         "= a (arrays, spacers and links on one set of environment rows), b")
    a = ap.parse_args()
    D = f"{a.fig_dir}/source_data"
    rd = lambda n: pd.read_csv(f"{D}/{n}", keep_default_na=False)
    funnel, enr, cases, states = rd("fig_crispr_funnel.csv"), rd("fig_crispr_enrichment.csv"), rd("fig_crispr_cases.csv"), rd("fig_crispr_states.csv")
    track, pam, excl, pros = rd("fig_crispr_track.csv"), rd("fig_crispr_pam.csv"), rd("fig_crispr_exclusion.csv"), rd("fig_crispr_prophages.csv")
    arr_sp = rd("fig_crispr_array_spacers.csv")
    prof_env, prof_cas = rd("fig_crispr_profile_environment.csv"), rd("fig_crispr_profile_cas_type.csv")
    prof_arr, prof_ev = rd("fig_crispr_profile_arrays.csv"), rd("fig_crispr_profile_events.csv")
    prof_phy, prof_phy_env = rd("fig_crispr_profile_phylum.csv"), rd("fig_crispr_profile_phylum_environment.csv")
    pmap, sites, pstat = rd("fig_crispr_protospacer_map.csv"), rd("fig_crispr_pam_sites.csv"), rd("fig_crispr_protospacer_stats.csv")
    genes, share_k = rd("fig_crispr_prophage_genes.csv"), rd("fig_crispr_spacer_sharing_k.csv")
    match, esc = rd("fig_crispr_match_quality.csv"), rd("fig_crispr_escape_sites.csv")
    lnk = rd("crispr_spacer_linkage_source_data.csv")      # bench/crispr_spacer_linkage_fig_data.py

    def build(kind, H):
        fig = plt.figure(figsize=(W * MM, H * MM))

        OFF = [0.0, 0.0]                 # every panel is drawn in its own mm coordinates, shifted by this offset

        def at(dx, dy):
            OFF[0], OFF[1] = dx, dy

        def axes(x, y, w, h, **kw):
            return fig.add_axes([(x + OFF[0]) / W, 1 - (y + OFF[1] + h) / H, w / W, h / H], **kw)

        def ftext(x, y, s, **kw):
            return fig.text((x + OFF[0]) / W, 1 - (y + OFF[1]) / H, s, **kw)

        def frect(x, y, w, h, **kw):
            """A rectangle in figure mm, (x, y) = its top-left corner."""
            fig.patches.append(Rectangle(((x + OFF[0]) / W, 1 - (y + OFF[1] + h) / H), w / W, h / H,
                                         transform=fig.transFigure, **kw))

        def fline(x0, x1, y, **kw):
            fig.add_artist(Line2D([(x0 + OFF[0]) / W, (x1 + OFF[0]) / W], [1 - (y + OFF[1]) / H] * 2, **kw))

        def fdot(x, y, d, **kw):
            fig.patches.append(matplotlib.patches.Ellipse(((x + OFF[0]) / W, 1 - (y + OFF[1]) / H), d / W, d / H,
                                                          transform=fig.transFigure, edgecolor="none", **kw))

        def letter(s, x, y):
            ftext(x, y, s, fontsize=9, fontweight="bold", va="top", ha="left", color=INK)

        # prophage sites and their colours, per genome
        pros["site"] = pros.apply(lambda r: f"{r.genome}:{round(int(r.pos) / 500)}", axis=1)
        site_of = {(r.genome, r.record): r.site for r in pros.itertuples()}
        site_info = {}
        for g, sub in pros.groupby("genome", sort=False):
            k = 0
            for site, s2 in sub.groupby("site", sort=False):
                kb = sorted({round(int(x) / 1000, 1) for x in s2.seq_len})
                top = s2.sort_values("vcf_support").iloc[-1]         # the commoner variant when a site holds two
                site_info[site] = dict(kb=kb, kb_main=round(int(top.seq_len) / 1000, 1),
                                       occ=float(s2.f_occupied.iloc[0]), pos=int(s2.pos.iloc[0]), order=k,
                                       n=int(s2.attL.iloc[0]) + int(s2.attR.iloc[0]) + int(s2.attB.iloc[0]))
                k += 1

        def block_colours(st):
            """site -> colour for the prophage sites the spacers of one block match, in order of appearance."""
            seen = []
            for r in st.itertuples():
                for rec in filter(None, str(r.prophage).split(",")):
                    s = site_of.get((r.genome, rec))
                    if s and s not in seen:
                        seen.append(s)
            # one phage genome at two sites (same length): one colour
            col, by_len = {}, {}
            for s in seen:
                key = tuple(site_info[s]["kb"])
                if key not in by_len:
                    by_len[key] = PRO_C[len(by_len) % len(PRO_C)]
                col[s] = by_len[key]
            return col

        def spacer_name(label, letters):
            """What is written in a box: a spacer of the assembly by its position from the leader (a7 -> 7), a spacer
            absent from the assembly by its letter in this block."""
            return label[1:] if label.startswith("a") else letters.get(label, "")

        def new_letters(st):
            """label -> letter for the new spacers of the drawn states of one block, the spacer in most reads first
            (A..Z, then a..z): the same letter is the same spacer, within the block."""
            reads = collections.Counter()
            for r in st[st.kind == "new"].itertuples():
                reads[r.label] += int(r.reads)
            names = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
            order = sorted(reads, key=lambda k: (-reads[k], int(k[1:])))
            return {lab: names[i] if i < len(names) else "" for i, lab in enumerate(order)}

        def spacer_box(ax, x, y, r, col, box=0.86, name="", dfs=0.0):
            """One spacer: r has genome, kind, target_class, prophage; name is written in the box."""
            cols = []
            for rec in filter(None, str(r.prophage).split(",")):
                c = col.get(site_of.get((r.genome, rec)))
                if c and c not in cols:
                    cols.append(c)
            raw = r.target_class in (RAW_P, RAW_O)
            face = cols[0] if cols else (REF_C if r.kind == "reference" else OTHER_C.get(r.target_class, "white"))
            new = r.kind == "new"
            if raw:        # the hatch is drawn in the edge colour: a white fill, the colour in the hatch, the outline on top
                ax.add_patch(Rectangle((x, y - 0.36), box, 0.72, facecolor="white", edgecolor=cols[0] if cols else MUTED,
                                       hatch=HATCH, linewidth=0, zorder=2))
            else:
                ax.add_patch(Rectangle((x, y - 0.36), box, 0.72, facecolor=face, edgecolor="none", linewidth=0, zorder=2))
            if len(cols) > 1 and not raw:
                # a spacer that matches two prophages: the box is cut along its diagonal, one colour per half
                ax.add_patch(Polygon([(x + box, y - 0.36), (x + box, y + 0.36), (x, y + 0.36)],
                                     closed=True, facecolor=cols[1], edgecolor="none", zorder=3))
            if new:
                ax.add_patch(Rectangle((x, y - 0.36), box, 0.72, facecolor="none", edgecolor=NEW_EDGE, linewidth=0.7,
                                       zorder=4))
            if name:
                t = ax.text(x + box / 2, y + 0.02, name, ha="center", va="center", fontsize=(4.6 if new else 4.2) + dfs, zorder=5,
                            color=INK if new or cols else "#555555", fontweight="bold" if new else "normal")
                if raw or len(cols) > 1:                         # over a hatch or two colours: a white halo
                    t.set_path_effects([pe.withStroke(linewidth=1.0, foreground="white")])

        def state_note(row):
            """A leader-end state in words: the new spacers at the leader and what they match."""
            row = row.sort_values("position")
            lead = []
            for r in row.itertuples():
                if r.kind != "new":
                    break
                lead.append(r.target_class)
            if not lead:
                return "the assembly" if list(row.label) == [f"a{i}" for i in range(1, len(row) + 1)] else \
                    "assembly spacers, some missing"
            k = len(lead)
            n_p, n_r = lead.count("prophage"), lead.count(RAW_P)
            n_o = sum(x in OTHER_C and x != "no match" for x in lead)
            n_0 = k - n_p - n_r - n_o
            if n_p == k:
                what = "against a prophage"
            elif n_r == k:
                what = "against a rare relative of a prophage"
            elif n_o == k:
                what = "against another element"
            elif n_0 == k:
                what = "source not found"
            else:
                what = ", ".join(x for x in (f"{n_p} against a prophage" if n_p else "",
                                             f"{n_r} against a rare relative" if n_r else "",
                                             f"{n_o} against another element" if n_o else "",
                                             f"{n_0} without a source" if n_0 else "") if x)
            return f"{k} new spacer{'s' if k > 1 else ''}: {what}"

        def draw_states(ax, st, ntop, title, col, bar_w=3.0, xmax=None, notes=False, dfs=0.0):
            st = st[st.state_rank <= ntop]
            nmax = st.reads.max()
            letters = new_letters(st)
            for rank, row in st.groupby("state_rank"):
                y = rank - 1
                for r in row.itertuples():
                    spacer_box(ax, r.position - 1, y, r, col, name=spacer_name(r.label, letters), dfs=dfs)
                n = int(row.reads.iloc[0])
                ax.add_patch(Rectangle((8.5, y - 0.3), bar_w * n / nmax, 0.6, facecolor="#9A9A9A", edgecolor=INK,
                                       linewidth=0.3))
                ax.text(8.5 + bar_w * n / nmax + 0.15, y, str(n), va="center", ha="left", fontsize=5.3, color=INK)
                if notes:
                    ax.text(8.5 + bar_w + 1.5, y, state_note(row), va="center", ha="left", fontsize=5.3, color=INK)
            ax.set_xlim(-0.2, xmax or (8.5 + bar_w + 1.6))
            nl = title.count("\n") + 1
            ax.set_ylim(ntop - 0.45, -0.45 - 0.85 * nl)
            ax.axis("off")
            ax.text(-0.1, -0.4 - 0.85 * nl, title, ha="left", va="top", fontsize=5.8, color=INK, linespacing=1.15)

        def table(x, y, cols, body, bold=(), dy=3.5, head_h=6.2):
            """A small table in figure mm: cols = [(offset, ha, header)], body = rows of strings; rules above and below."""
            x1 = x + cols[-1][0] + (cols[-1][3] if len(cols[-1]) > 3 else 0)
            for off, ha, head, *_ in cols:
                ftext((x + off), (y + head_h - 1.2), head, fontsize=5.5, ha=ha, va="bottom", color=MUTED,
                         linespacing=1.05)
            for yy in (y, y + head_h, y + head_h + dy * len(body) + 0.6):
                fline(x, x1, yy, color=INK, lw=0.4 if yy != y + head_h else 0.25)
            for i, row in enumerate(body):
                for (off, ha, *_), cell in zip(cols, row):
                    ftext((x + off), (y + head_h + 0.5 + dy * (i + 0.5)), cell, fontsize=5.7, ha=ha,
                             va="center", color=INK, fontweight="bold" if i in bold else "normal")

        def other_elements(c):
            """Distinct new leader spacers of an array that match an element of the sample other than a polymorphic
            prophage of the genome (another record, a circular phage genome, another contig, a rare relative)."""
            return sum(int(getattr(c, k)) for k in ("new_vs_free_phage", "new_vs_other_record",
                                                    "new_vs_other_contig_of_sample", "new_vs_prophage_relative_raw_reads"))

        def main_prophage(genome, array, kb=None):
            """(kb, percent of cells) of the prophage most new leader spacers of an array match; kb = (lo, hi) keeps the
            prophages of that size (the one prophage every sample of an organism shares)."""
            sub = excl[(excl.genome == genome) & (excl.array == array)]
            sub = sub[sub.reads_new_leader_spacer.astype(int) > 0]
            if kb:
                sub = sub[(sub.prophage_kb.astype(float) >= kb[0]) & (sub.prophage_kb.astype(float) <= kb[1])]
            if not len(sub):
                return "", ""
            top = sub.sort_values("reads_new_leader_spacer", ascending=False).iloc[0]
            key = tuple(site_info[site_of[(genome, top.prophage)]]["kb"])
            occ = [site_info[s_]["occ"] for s_ in site_info if s_.startswith(genome + ":") and tuple(site_info[s_]["kb"]) == key]
            return "/".join(f"{k:g}" for k in key), " + ".join(f"{100 * o:.0f}" for o in occ)

        def legend_sites(ax_x, ax_y, col, genome, width=40, per_row=1, dy=3.0):
            """Colour chips of the prophage sites of one block, drawn in figure mm."""
            groups = {}
            for s, c in col.items():
                groups.setdefault(c, []).append(s)
            for i, (c, ss) in enumerate(groups.items()):
                x, y = ax_x + (i % per_row) * width / per_row, ax_y + (i // per_row) * dy
                frect(x, y - 0.8, 1.8, 1.8, facecolor=c, edgecolor="none")
                kb = "/".join(f"{k:g}" for k in sorted({k for s in ss for k in site_info[s]["kb"]}))
                occ = " + ".join(f"{100 * site_info[s]['occ']:.0f}" for s in ss)
                ftext((x + 2.6), (y + 0.1), f"{kb} kb prophage, in {occ} % of cells", fontsize=5.5,
                         va="center", ha="left", color=INK)

        def panel_screen(L):
            letter(L, 2, 3)
            ax = axes(47, 8, 26, 33)
            y = list(range(len(funnel)))
            ax.barh(y, funnel.genomes, color="#B5B5B5", edgecolor=INK, linewidth=0.3, height=0.62)
            for yi, n in zip(y, funnel.genomes):
                ax.text(n * 1.15, yi, f"{n:,}", va="center", ha="left", fontsize=5.6, color=INK)
            ax.set_xscale("log")
            ax.set_xlim(1, 9000)
            ax.set_yticks(y)
            ax.set_yticklabels(funnel.step)
            ax.invert_yaxis()
            ax.set_xlabel("genomes")
            ax.tick_params(axis="y", length=0)
            ax = axes(92, 8, 24, 33)
            e = enr[enr.target.str.contains("same genome")].reset_index(drop=True)
            for i, r in e.iterrows():
                ax.plot([100 * r.lo, 100 * r.hi], [i, i], color=INK, lw=0.7)
                ax.plot(100 * r.share, i, "o", ms=4.2, mfc="#555555", mec="white", mew=0.5)
                ax.text(100 * r.hi + 0.25, i, f"{int(r.matching)} / {int(r.spacers)}", va="center", ha="left", fontsize=5.5)
            ax.set_yticks(range(len(e)))
            ax.set_yticklabels([s.replace(" spacers", "\nspacers") for s in e.spacer_class])
            ax.set_ylim(len(e) - 0.4, -0.9)
            ax.set_xlim(0, 8.5)
            ax.set_xlabel("matching a polymorphic\nprophage of their genome (%)")
            ax.text(0.2, -0.72, f"odds ratio {float(e.odds_ratio.iloc[0]):.1f}, P = {float(e.fisher_p.iloc[0]):.3f}", fontsize=5.6,
                    va="center", ha="left", color=INK)

        def panel_pam(L):
            letter(L, 124, 3)
            fp = FontProperties(family="DejaVu Sans", weight="bold")
            order = [t for t in ["I-F", "I-C", "II-A", "II-C"] if t in set(pam.cas_type)]
            known = {"I-F": "CC", "I-C": "TTC", "II-A": "NNAAA", "II-C": "GCAA (other strand)"}
            for k, ctype in enumerate(order):
                ax = axes(139, 8 + k * 9.3, 42, 7.2)
                sub = pam[pam.cas_type == ctype]
                for r in sub.itertuples():
                    x = (r.position + 10) if r.side == 5 or str(r.side) == "5" else (r.position + 12.2)
                    cnt = {b: getattr(r, b) for b in "ACGT"}
                    n = sum(cnt.values())
                    if not n:
                        continue
                    fr = {b: c / n for b, c in cnt.items()}
                    ic = 2 + sum(f * math.log2(f) for f in fr.values() if f > 0)
                    y0 = 0
                    for b, f in sorted(fr.items(), key=lambda kv: kv[1]):
                        h = f * ic
                        if h < 0.03:
                            continue
                        tp = TextPath((0, 0), b, size=1, prop=fp)
                        bb = tp.get_extents()
                        tr = Affine2D().translate(-bb.x0, -bb.y0).scale(0.92 / bb.width, h / bb.height).translate(x + 0.04, y0)
                        ax.add_patch(PathPatch(tp, transform=tr + ax.transData, facecolor=BASE_C[b], edgecolor="none"))
                        y0 += h
                ax.add_patch(Rectangle((10.15, 0), 2.9, 2, facecolor="#EEEEEE", edgecolor="none"))
                ax.text(11.6, 1.0, "proto-\nspacer", ha="center", va="center", fontsize=4.6, color=MUTED, linespacing=0.9)
                ax.set_xlim(0, 23.2)
                ax.set_ylim(0, 2)
                ax.set_yticks([0, 2])
                ax.set_xticks([])
                ax.spines["bottom"].set_visible(False)
                ax.tick_params(axis="y", labelsize=5)
                nps = int(sub.protospacers.iloc[0])
                ftext(137.5, (8 + k * 9.3 + 3.6), f"type {ctype}\n({nps})", fontsize=5.8, ha="right", va="center",
                         color=INK, linespacing=1.0)
                if k == len(order) - 1:
                    ax.text(5, -0.25, "10 nt upstream", ha="center", va="top", fontsize=5.4, color=MUTED)
                    ax.text(18.2, -0.25, "10 nt downstream", ha="center", va="top", fontsize=5.4, color=MUTED)
            ftext(128, 27, "bits", fontsize=5.6, rotation=90, va="center", ha="center", color=INK)

        def panel_lmucosae_chromosome(L, lx=2, ly=0, box=(16, 10, 54, 24)):
            """The L. mucosae chromosome: the polymorphic prophages (height = share of the cells) and the CRISPR locus."""
            letter(L, lx, ly)
            ftext(lx + 6, ly + 2.2, f"{ital('Limosilactobacillus mucosae')}: the polymorphic prophages on the chromosome",
                  fontsize=6.3, va="center", ha="left", color=INK)
            g = "cow_bioreactor_2_297_C"
            stb = states[(states.genome == g)]
            colb = block_colours(pd.concat([arr_sp[["genome", "prophage"]], stb[["genome", "prophage"]]]))
            ax = axes(*box)
            chrom = track[track.feature == "chromosome"].iloc[0]
            length = int(chrom.end) / 1e6
            ax.axhline(0, color=INK, lw=0.8)
            for r in pros[pros.genome == g].drop_duplicates("site").itertuples():
                c = colb.get(r.site, "#AAAAAA")
                x = int(r.pos) / 1e6
                ax.plot([x, x], [0, 100 * float(r.f_occupied)], color=c, lw=1.6, solid_capstyle="butt")
                ax.plot([x, x], [100 * float(r.lo), 100 * float(r.hi)], color=INK, lw=0.5)
                ax.plot(x, 100 * float(r.f_occupied), "o", ms=3.6, mfc=c, mec="white", mew=0.4)
                kb = "/".join(f"{k:g}" for k in site_info[r.site]["kb"])
                dx, ha = {"42.8": (-0.03, "right"), "45.4": (0.03, "left")}.get(kb, (0, "center"))
                ax.text(x + dx, 100 * float(r.hi) + (1.0 if ha == "center" else -1.5), kb, ha=ha, va="bottom", fontsize=5.0,
                        color=INK)
            ax.text(0.03, 35.5, "numbers: size of the\nprophage (kb)", ha="left", va="top", fontsize=5.3, color=MUTED)
            arr = track[track.feature == "CRISPR array"].iloc[0]
            xa = int(arr.start) / 1e6
            ax.plot([xa, xa], [0, 30], color=INK, lw=0.6, ls=(0, (2, 1.5)))
            ax.plot(xa, 0, marker="D", ms=3.6, mfc=INK, mec="white", mew=0.4, clip_on=False, zorder=5)
            ax.text(xa + 0.03, 30, "type II-A\nCRISPR-Cas", ha="left", va="top", fontsize=5.6, color=INK)
            ax.set_xlim(0, length)
            ax.set_ylim(0, 36)
            ax.set_xlabel("position on the chromosome (Mb)")
            ax.set_ylabel("cells with the\nprophage (%)")

        def panel_lmucosae_compact(L, wide=False):
            """The array of the assembly, the leader-end states of single reads, and the prophages as a colour key.
            wide: the panel has a whole row of the figure (boxes of 4.3 x 3.6 mm, the two keys at the right)."""
            LX = 2 if wide else 98
            letter(L, LX, 3 if not wide else 0)
            g = "cow_bioreactor_2_297_C"
            stb = states[(states.genome == g)]
            colb = block_colours(pd.concat([arr_sp[["genome", "prophage"]], stb[["genome", "prophage"]]]))
            c0 = cases[(cases.genome == g)].iloc[0]
            frag = rd("fig_crispr_phage_fragments.csv")       # the phage of the hatched spacer, laid out from raw reads
            frag = frag[frag.genome == g]
            # boxes of 3.5 x 3.0 mm (shuai: larger boxes): the 19 spacers of the assembly span the panel, one unit = 4.1 mm
            XB, X0, WB, U = 19.4, 103, 80, 4.2           # x range, left edge and width in mm, mm per row
            if wide:                                     # same box size as beside panel a, keys to the right
                X0 = 7
            DF = 1.0
            refs = arr_sp[arr_sp.kind == "reference"]
            ax = axes(X0, 2.6, WB, 2.2 * U)
            for r in refs.itertuples():
                spacer_box(ax, int(r.position_from_leader) - 1, 0, r, colb, name=str(r.position_from_leader), dfs=DF)
            ax.text(18.86, -1.4, "trailer", ha="right", va="top", fontsize=5.4, color=MUTED)
            ax.set_xlim(-0.1, XB)
            ax.set_ylim(0.75, -1.45)
            ax.axis("off")
            ax.text(0, -1.4, "$\\it{Limosilactobacillus\\ mucosae}$, assembly", ha="left", va="top", fontsize=5.8, color=INK)
            ax = axes(X0, 3.6 + 2.2 * U, WB, 7.75 * U)
            draw_states(ax, stb, 7, "single reads, leader end", colb, bar_w=2.6, xmax=XB, dfs=DF)
            ax.set_xlim(-0.1, XB)
            ax.text(8.5, 6.6, "reads", ha="left", va="top", fontsize=5.2, color=MUTED)
            # the prophages of the genome: colour and size (a site with two variants: the size of the commoner one)
            KX, KY = (100, 14.0) if wide else (157, 20.0)
            ftext(KX, KY, "matching prophage", fontsize=5.4, va="center", ha="left", color=MUTED)
            groups = {}
            for site, c in colb.items():
                groups.setdefault(c, []).append(site)
            for i, (c, ss) in enumerate(groups.items()):
                kb = "/".join(f"{k:g}" for k in sorted({site_info[s_]["kb_main"] for s_ in ss}))
                yy = KY + 4.2 + i * 3.5
                frect(KX, yy - 1.1, 2.5, 2.2, facecolor=c, edgecolor="none")
                ftext(KX + 3.5, yy, f"{kb} kb", fontsize=5.4, va="center", ha="left", color=INK)
            two = list(groups)[:2]                               # the key of a box in two colours
            yy = KY + 4.2 + len(groups) * 3.5 + 0.5
            frect(KX, yy - 1.1, 2.5, 2.2, facecolor=two[1], edgecolor="none")
            fig.patches.append(Polygon([((KX + 2.5 + OFF[0]) / W, 1 - (yy - 1.1 + OFF[1]) / H),
                                        ((KX + 2.5 + OFF[0]) / W, 1 - (yy + 1.1 + OFF[1]) / H),
                                        ((KX + OFF[0]) / W, 1 - (yy + 1.1 + OFF[1]) / H)], closed=True,
                                       transform=fig.transFigure, facecolor=two[0], edgecolor="none"))
            ftext(KX + 3.5, yy, "matches both", fontsize=5.4, va="center", ha="left", color=INK)
            key = [(REF_C, "none", "", "assembled spacer", X0 + 0.4), ("white", INK, "", "new spacer", X0 + 27),
                   ("white", PRO_C[0], HATCH, f"phage fragment, {int(frag.fragment_nt.iloc[0]) / 1000:.1f} kb", X0 + 47)]
            for n, (face, edge, hatch, text, x) in enumerate(key):
                x, ky = (KX + 36, KY + 4.2 + n * 3.5 - 1.1) if wide else (x, 49.0)      # wide: a column beside the prophages
                frect(x, ky, 2.5, 2.2, facecolor=face, edgecolor=edge, hatch=hatch, linewidth=0.6 if not hatch else 0)
                if hatch:
                    frect(x, ky, 2.5, 2.2, facecolor="none", edgecolor=INK, linewidth=0.6)
                ftext(x + 3.5, ky + 1.1, text, fontsize=5.4, va="center", ha="left", color=INK)
            if wide:
                ftext(KX + 36, KY, "spacer", fontsize=5.4, va="center", ha="left", color=MUTED)

        def panel_megasphaera(L):
            letter(L, 2, 115)
            meg = cases[(cases.organism == "Megasphaera elsdenii") & (cases.cas_type == "I-F")].reset_index(drop=True)
            ftext(8, 117.2, f"{ital('Megasphaera elsdenii')}, the type I-F array", fontsize=6.3, va="center",
                     ha="left", color=INK)
            shown_c = "rumen reactor 2"                  # the sample of panel b; its commonest state is the assembly's
            c = meg[meg["sample"] == shown_c].iloc[0]
            st = states[(states.genome == c.genome) & (states.array == c["array"])]
            col = block_colours(st)
            ax = axes(6, 120, 52, 30)
            draw_states(ax, st, 7, f"{c['sample']}: single reads at the leader end", col, bar_w=2.6)
            legend_sites(6.6, 151.6, col, c.genome, dy=2.9)
            body = []
            for r in meg.itertuples():
                kb, occ = main_prophage(r.genome, r.array, kb=(35, 38))
                body.append([r.sample, f"{int(r.leader_reads)}", f"{int(r.reads_with_new_leader_spacers)}",
                             f"{int(r.distinct_new_spacers)}", f"{int(r.new_vs_own_prophage)}", f"{other_elements(r)}",
                             f"{kb} kb", occ])
            ftext(70, 121.2, "the same array in four samples", fontsize=5.8, va="center", ha="left", color=INK)
            table(70, 123.5, [(0, "left", "sample"), (27, "right", "array\nreads"), (40, "right", "reads with\nnew spacers"),
                              (54, "right", "distinct\nnew spacers"), (67, "right", "against own\nprophages"),
                              (84, "right", "other elements\nof the sample"), (99, "right", "36 to 37 kb\nprophage"),
                              (111, "right", "in % of\ncells", 0)], body,
                  bold=tuple(i for i, r in enumerate(meg.itertuples()) if r.sample == shown_c))

        def panel_jadjcp01(L):
            letter(L, 2, 158)
            tj = cases[cases.organism == "Thiobacillaceae JADJCP01"].reset_index(drop=True)
            ftext(8, 160.2, "Thiobacillaceae JADJCP01, two CRISPR-Cas systems against one prophage", fontsize=6.3,
                     va="center", ha="left", color=INK)
            shown = tj[tj["sample"].str.contains("replicate B")].reset_index(drop=True)
            for i, c in shown.iterrows():
                st = states[(states.genome == c.genome) & (states.array == c["array"])]
                col = block_colours(st)
                ax = axes(6 + i * 58, 163, 56, 25)
                draw_states(ax, st, 6, f"replicate B, type {c.cas_type}: single reads at the leader end", col, bar_w=2.6)
            legend_sites(6.6, 189.8, block_colours(states[states.genome == shown.genome.iloc[0]]), shown.genome.iloc[0])
            body = []
            for r in tj.itertuples():
                kb, occ = main_prophage(r.genome, r.array)
                body.append(["A" if "replicate A" in r.sample else "B", f"type {r.cas_type}", f"{int(r.leader_reads)}",
                             f"{int(r.reads_with_new_leader_spacers)}", f"{int(r.distinct_new_spacers)}",
                             f"{int(r.new_vs_own_prophage)}", f"{other_elements(r)}", f"{kb} kb", occ])
            table(6, 195, [(0, "left", "replicate"), (13, "left", "system"), (33, "right", "array\nreads"),
                           (47, "right", "reads with\nnew spacers"), (61, "right", "distinct\nnew spacers"),
                           (74, "right", "against own\nprophage"), (91, "right", "other elements\nof the sample"),
                           (104, "right", "prophage"), (116, "right", "in % of\ncells", 0)], body,
                  bold=tuple(i for i, r in enumerate(tj.itertuples()) if "replicate B" in r.sample))

        def exclusion_cases():
            """One row per array x prophage site x sample with >= 2 reads carrying a new leader spacer against it."""
            ok = {(c.genome, c.array) for c in cases.itertuples()
                  if c.flank2k_identity_median_new == "" or float(c.flank2k_identity_median_new) >= 0.998}
            ex = excl[(excl.reads_new_leader_spacer.astype(int) >= 2)].copy()
            ex = ex[[(r.organism == "Methanoperedens") or ((r.genome, r.array) in ok) for r in ex.itertuples()]]
            ex["site"] = [site_of.get((r.genome, r.prophage), r.sample) for r in ex.itertuples()]
            return ex.sort_values("reads_new_leader_spacer", ascending=False).drop_duplicates(
                ["genome", "array", "site", "sample"])

        def panel_exclusion_bars(L):
            """The same cases as stacked bars: cells with the prophage, then cells with a new spacer against it."""
            letter(L, 2, 0)
            ftext(8, 2.2, "cells with a prophage and cells with a new spacer against it, in one population",
                  fontsize=6.3, va="center", ha="left", color=INK)
            ex = exclusion_cases()
            ex["occ"] = ex.f_occupied.astype(float)
            ex["new"] = ex.f_new.astype(float)
            ex["total"] = ex.occ + ex.new
            ax = axes(47, 8, 92, 47)
            y, within = 0.0, 0
            ax.axvspan(100, 150, color="#F3F3F3", zorder=0, linewidth=0)
            ax.axvline(100, color=MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
            for org in ORG_C:
                sub = ex[ex.organism == org].sort_values("total", ascending=False)
                y0 = y
                for r in sub.itertuples():
                    ax.barh(y, 100 * r.occ, height=0.74, color=PRO_C[0], edgecolor="none", zorder=2)
                    ax.barh(y, 100 * r.new, left=100 * r.occ, height=0.74, color=GAIN_C, edgecolor="none", zorder=2)
                    ax.plot([100 * (r.occ + float(r.f_new_lo)), 100 * (r.occ + float(r.f_new_hi))], [y, y], color=INK,
                            lw=0.45, zorder=3, solid_capstyle="butt")
                    within += r.total <= 1.0
                    y += 1
                ax.text(-2.5, (y0 + y - 1) / 2, f"{ital(org)} ({len(sub)})", ha="right", va="center", fontsize=6,
                        color=INK)
                y += 0.9
            ax.set_ylim(y - 0.9 - 0.35, -0.65)
            ax.set_xlim(0, 150)
            ax.set_xticks([0, 25, 50, 75, 100])
            ax.set_yticks([])
            ax.spines["left"].set_visible(False)
            ax.set_xlabel("share of the cells (%)", x=1 / 3)
            ax.text(103, -0.3, "over 100 %:\nsome cells have both", ha="left", va="top", fontsize=5.4, color=MUTED,
                    linespacing=1.1)
            for j, (c, lab) in enumerate(((PRO_C[0], "cells with the prophage"),
                                          (GAIN_C, "cells with a new leader spacer\nagainst that prophage"))):
                frect(144, 11.2 + j * 5.2, 2.2, 1.8, facecolor=c, edgecolor="none")
                ftext(147.4, 12.1 + j * 5.2, lab, fontsize=5.6, va="center", ha="left", color=INK, linespacing=1.1)
            ftext(144, 25.5, "one bar = one prophage\nin one sample\nline = 95 % interval of\nthe spacer share",
                  fontsize=5.2, va="top", ha="left", color=MUTED, linespacing=1.15)
            ftext(144, 40.5, f"{within} of {len(ex)} bars\nstay within 100 %", fontsize=5.8, va="top", ha="left",
                  color=INK, linespacing=1.15)

        def panel_exclusion(L):
            letter(L, 126, 158)
            ax = axes(139, 164, 40, 40)
            ex = exclusion_cases()
            ax.plot([0, 1], [1, 0], color=MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
            ax.fill_between([0, 1], [1, 0], [1, 1], color="#F3F3F3", zorder=0, linewidth=0)
            for r in ex.itertuples():
                c = ORG_C[r.organism]
                x, yv = float(r.f_occupied), float(r.f_new)
                ax.plot([float(r.f_occupied_lo), float(r.f_occupied_hi)], [yv, yv], color=c, lw=0.5, alpha=0.8, zorder=2)
                ax.plot([x, x], [float(r.f_new_lo), float(r.f_new_hi)], color=c, lw=0.5, alpha=0.8, zorder=2)
                ax.plot(x, yv, "o", ms=3.8, mfc=c, mec="white", mew=0.4, zorder=3)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.set_aspect("equal")
            ax.set_xlabel("cells with the prophage (fraction)")
            ax.set_ylabel("array reads with a new leader spacer\nagainst that prophage (fraction)")
            ax.text(0.97, 0.97, "sum > 1:\nboth in one cell", ha="right", va="top", fontsize=5.4, color=MUTED)
            for i, (org, c) in enumerate(ORG_C.items()):
                yy = 215.5 + i * 3.0
                fdot(129.5, yy, 1.7, facecolor=c)
                n = int((ex.organism == org).sum())
                ftext(131.6, yy, f"{ital(org)} ({n})", fontsize=5.6, va="center", ha="left", color=INK)

        # ================================================================ panels of the profile and of the protospacers
        def wilson(k, n, z=1.96):
            if n <= 0:
                return 0.0, 0.0, 0.0
            pp = k / n
            d = 1 + z * z / n
            c = (pp + z * z / (2 * n)) / d
            hh = z * math.sqrt(pp * (1 - pp) / n + z * z / (4 * n * n)) / d
            return pp, max(0.0, c - hh), min(1.0, c + hh)

        def fisher_p(a_, b_, c_, d_):
            lf = lambda n: math.lgamma(n + 1)
            lp = lambda x: lf(a_ + b_) + lf(c_ + d_) + lf(a_ + c_) + lf(b_ + d_) - lf(a_ + b_ + c_ + d_) - lf(x) \
                - lf(a_ + b_ - x) - lf(a_ + c_ - x) - lf(d_ - a_ + x)
            lo, hi = max(0, a_ - d_), min(a_ + b_, a_ + c_)
            return min(1.0, sum(math.exp(lp(x)) for x in range(lo, hi + 1) if lp(x) <= lp(a_) + 1e-9))

        GAIN_C, LOSS_C = "#0072B2", "#D55E00"

        def gain_loss_rows(ax, tab, key, names, min_n=15, last=(), xmax=100, num_fs=4.8, ci=True, drop=(), sep=0.19, frac=False):
            """Two bars per group: share of the evaluable arrays with gain and with internal change, with the Wilson
            95 % interval and the number of arrays; groups by falling share of gain, the controls (last) at the bottom."""
            t = tab[(tab[key] != "all") & (tab.arrays_evaluable.astype(int) >= min_n) & ~tab[key].isin(drop)].copy()
            t["n"] = t.arrays_evaluable.astype(int)
            t["ctrl"] = t[key].isin(last).astype(int)
            t["share"] = t.arrays_with_gain_in_clone.astype(int) / t.n
            t = t.sort_values(["ctrl", "share", "n"], ascending=[True, False, False]).reset_index(drop=True)
            for i, r in t.iterrows():
                for off, col, c in ((-sep, "arrays_with_gain_in_clone", GAIN_C),
                                    (sep, "arrays_with_internal_change_in_clone", LOSS_C)):
                    k = int(r[col])
                    pp, lo, hi = wilson(k, r.n)
                    ax.barh(i + off, 100 * pp, height=2 * sep - 0.02, color=c, edgecolor="none", zorder=2)
                    if ci:
                        ax.plot([100 * lo, 100 * hi], [i + off, i + off], color=INK, lw=0.45, zorder=3,
                                solid_capstyle="butt")
                    # frac: "24/35", so the number is not read as a percentage (shuai read "24" as 24 %)
                    ax.text(100 * (hi if ci else pp) + 1.2, i + off, f"{k}/{r.n}" if frac else str(k), va="center",
                            ha="left", fontsize=num_fs, color=c)
            ax.set_yticks(range(len(t)))
            ax.set_yticklabels([names.get(r[key], r[key]) + ("" if frac else f" ({r.n})") for _, r in t.iterrows()])
            ax.set_ylim(len(t) - 0.45, -0.55)
            ax.set_xlim(0, xmax)
            ax.set_xlabel("arrays with the change inside the population (%)")
            ax.tick_params(axis="y", length=0)
            n_ctrl = int(t.ctrl.sum())
            if n_ctrl:
                ax.axhline(len(t) - n_ctrl - 0.5, color=GRID, lw=0.6)
            return t

        ENV = {"human": "infant gut", "soil": "soil", "cow": "rumen reactors", "hot_spring": "hot springs",
               "sludge_madison": "activated sludge, Madison", "wastewater_bnr": "wastewater, BNR", "mine": "mine drainage",
               "sludge": "sludge", "insect_gut": "insect gut", "isolate": "isolates, control",
               "mock": "mock community, control", "sludge_wwtp": "sludge, treatment plant", "coral": "coral",
               "mouse": "mouse gut"}

        def gain_loss_key(ax, x, y, dx, labels):
            """Colour key of the two bars, in data coordinates of a gain_loss_rows axis."""
            for j, (c, lab) in enumerate(zip((GAIN_C, LOSS_C), labels)):
                ax.barh(y + j * 0.8, dx, left=x, height=0.42, color=c, edgecolor="none", clip_on=False)
                ax.text(x + 1.6 * dx, y + j * 0.8, lab, va="center", ha="left", fontsize=5.4, color=INK)

        def panel_profile(L, box=(41, 9, 58, 51), key_x=54, key_y=4.9, ci=True, notes=True):
            letter(L, 2, 3)
            if notes:                                    # the main figure carries no panel titles (the legend does)
                ftext(8, 5.2, "CRISPR arrays that change inside a population, by environment", fontsize=6.3,
                      va="center", ha="left", color=INK)
            ax = axes(*box)
            if notes:
                gain_loss_rows(ax, prof_env, "category", ENV, last=("isolate", "mock"), xmax=85 if ci else 70,
                               num_fs=5.4, ci=ci)
            else:                                        # main figure: natural communities only, the bars apart
                gain_loss_rows(ax, prof_env, "category", ENV, drop=("isolate", "mock"), xmax=70, num_fs=5.0, ci=ci,
                               sep=0.22, frac=True)
            gain_loss_key(ax, key_x, key_y, 2.6, ("gain, at the leader end", "loss, inside the array") if notes else
                          ("arrays that gained spacers", "arrays that lost spacers"))
            if notes:
                note = "(n) arrays with >= 30 leader reads\nnumber at a bar = arrays" + ("\nline = 95 % interval" if ci else "")
                ax.text(key_x, key_y + (2.2 if key_y < 6 else 2.9) - (0 if ci else 0.4), note, ha="left", va="center",
                        fontsize=5.0, color=MUTED, linespacing=1.15)
            else:
                ax.set_xlabel("arrays with the change (%)")

        ENV_SHORT = {"human": "infant gut", "soil": "soil", "cow": "rumen", "hot_spring": "hot springs",
                     "sludge_madison": "sludge", "wastewater_bnr": "wastewater", "mine": "mine", "sludge": "sludge"}

        def panel_phylum(L, lx=106, ly=3, box=(137, 9, 26, 42), title="the same by phylum", two_lines=True):
            """The same shares by phylum (natural samples); the right column names where most of its arrays come from."""
            letter(L, lx, ly)
            ftext(lx + 6, ly + 2.2, title, fontsize=6.3, va="center", ha="left", color=INK)
            ax = axes(*box)
            t = gain_loss_rows(ax, prof_phy, "phylum", {p_: p_.replace("_", " ") for p_ in prof_phy.phylum}, xmax=85,
                               num_fs=5.4)
            ax.set_xticks([0, 40, 80])
            ax.set_xlabel("arrays with the\nchange (%)" if two_lines else "arrays with the change (%)")
            for i, r in t.iterrows():
                e = prof_phy_env[prof_phy_env.phylum == r.phylum]
                top = e.sort_values("arrays_evaluable", ascending=False).iloc[0]
                ax.text(1.07, i, f"{ENV_SHORT.get(top.category, top.category)} {int(top.arrays_evaluable)}",
                        transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.0, color=MUTED)
            ax.text(1.07, -0.95, "most arrays from", transform=ax.get_yaxis_transform(), ha="left", va="center",
                    fontsize=5.0, color=MUTED)

        def panel_ends(L):
            letter(L, 100, 3)
            ftext(106, 5.2, "the leader end changes, the trailer end does not", fontsize=6.3, va="center", ha="left",
                  color=INK)
            pa = prof_arr[(prof_arr.evaluable.astype(int) == 1) & (prof_arr.trailer_evaluable.astype(int) == 1)
                          & (prof_arr.leader_basis != "end where reads carry new spacers")]
            x = pa.trailer_spacers_per_30.astype(float)
            y = pa.first_spacers_per_30.astype(float)
            ax = axes(116, 10, 36, 33)
            ax.plot([0.9, 32], [0.9, 32], color=GRID, lw=0.6, zorder=1)
            ax.plot(x, y, "o", ms=2.6, mfc=INK, mec="none", alpha=0.35, zorder=2, clip_on=False)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(0.9, 32)
            ax.set_ylim(0.9, 32)
            ax.set_xticks([1, 3, 10, 30])
            ax.set_yticks([1, 3, 10, 30])
            ax.set_xticklabels(["1", "3", "10", "30"])
            ax.set_yticklabels(["1", "3", "10", "30"])
            ax.minorticks_off()
            ax.set_xlabel("trailer-most spacers\nin 30 reads (distinct)")
            ax.set_ylabel("leader-most spacers\nin 30 reads (distinct)")
            n = len(pa)
            kl, kt = int(pa.has_gain.astype(int).sum()), int(pa.trailer_has_change.astype(int).sum())
            for i, (lab, k, c) in enumerate((("leader end", kl, GAIN_C), ("trailer end", kt, MUTED))):
                pp, lo, hi = wilson(k, n)
                ftext(156, 16 + i * 9.5, f"{lab}", fontsize=5.8, va="center", ha="left", color=INK)
                ftext(156, 19.2 + i * 9.5, f"{k} of {n} arrays", fontsize=5.6, va="center", ha="left", color=c)
                ftext(156, 22.0 + i * 9.5, f"{100 * pp:.0f} % ({100 * lo:.0f} to {100 * hi:.0f})", fontsize=5.4,
                      va="center", ha="left", color=MUTED)
            ftext(156, 37.5, "arrays read from both\nflanks, leader side set\nwithout the reads", fontsize=5.0,
                  va="top", ha="left", color=MUTED, linespacing=1.1)

        MARK = (("integrase", "integrase"), ("terminase", "terminase"), ("portal", "portal"), ("capsid", "capsid"),
                ("tail", "tail"), ("holin", "holin"), ("recombinase", "recombinase"), ("protease", "protease"))

        def panel_map(L, sets, y0=0.0, pitch=20.5, title=True):
            letter(L, 2, y0)
            if title:
                ftext(8, y0 + 2.2, "where on the prophage the new spacers come from (P of the position: against the "
                      "PAM sites)", fontsize=6.3, va="center", ha="left", color=INK)
            xmax = max(float(st_.prophage_bp) for st_ in pstat.itertuples()) / 1000
            for k, name in enumerate(sets):
                stt = pstat[pstat.set == name].iloc[0]
                Lkb = float(stt.prophage_bp) / 1000
                ax = axes(14, y0 + 9.5 + k * pitch, 102, 12.5)
                ax.plot([0, Lkb], [0, 0], color=INK, lw=0.6)
                seen, last_x = set(), -99.0
                for g_ in genes[genes.set == name].itertuples():
                    s0, e0 = int(g_.start) / 1000, int(g_.end) / 1000
                    prod = str(g_.product).lower()
                    lab = next((short for kw, short in MARK if kw in prod), "")
                    ax.add_patch(Rectangle((s0, 0.62), e0 - s0, 0.3, facecolor="#8F8F8F" if lab else "#DADADA",
                                           edgecolor="white", linewidth=0.3))
                    if lab and lab not in seen and (s0 + e0) / 2 - last_x >= 3.6:      # one label per kind, not crowded
                        seen.add(lab)
                        last_x = (s0 + e0) / 2
                        ax.text(last_x, 0.98, lab, ha="center", va="bottom", fontsize=4.6, color=MUTED)
                m = pmap[(pmap.set == name) & (pmap.on_prophage.astype(int) == 1) & (pmap.kind != "assembly")]
                m = m.drop_duplicates(["pam_proximal", "strand"])
                for r in m.itertuples():
                    xx = float(r.pam_proximal) / 1000
                    up = r.strand == "+"
                    ax.plot([xx, xx], [0, 0.42] if up else [0, -0.42], color=INK, lw=0.7, solid_capstyle="butt")
                ss = sites[sites.set == name]
                tot = (ss.plus.astype(int) + ss.minus.astype(int))
                top = tot.max()
                for w0, v in zip(ss.window_start.astype(int), tot):
                    ax.add_patch(Rectangle(((w0 - 1) / 1000, -1.0), 1.0, 0.42 * v / top, facecolor="#C9C9C9",
                                           edgecolor="none"))
                ax.text(-0.5, 0.77, "genes", ha="right", va="center", fontsize=5.0, color=MUTED)
                ax.text(-0.5, 0.0, "+ / -", ha="right", va="center", fontsize=5.0, color=MUTED)
                ax.text(-0.5, -0.8, "PAM sites", ha="right", va="center", fontsize=5.0, color=MUTED)
                ax.set_xlim(0, xmax)
                ax.set_ylim(-1.05, 1.3)
                ax.set_yticks([])
                ax.spines["left"].set_visible(False)
                if k < len(sets) - 1:
                    ax.set_xticks([])
                    ax.spines["bottom"].set_visible(False)
                else:
                    ax.set_xlabel("position on the prophage (kb)")
                org, ctype = name.split(", ")
                ks_p = float(stt.ks_p)
                ftext(14, y0 + 7.4 + k * pitch, f"{ital(org)}, {ctype}: {int(stt.protospacers_on_reference)} protospacers; "
                      f"strand {int(stt.plus)} + / {int(stt.minus)} - (P = {float(stt.strand_p):.2f}); position "
                      f"P = {ks_p:.4f}" if ks_p < 0.001 else
                      f"{ital(org)}, {ctype}: {int(stt.protospacers_on_reference)} protospacers; "
                      f"strand {int(stt.plus)} + / {int(stt.minus)} - (P = {float(stt.strand_p):.2f}); position "
                      f"P = {ks_p:.3f}", fontsize=5.6, va="center", ha="left", color=INK)

        def panel_cas(L):
            letter(L, 126, 52)
            ftext(132, 54.2, "the same by Cas type", fontsize=6.3, va="center", ha="left", color=INK)
            ax = axes(152, 58, 26, 40)
            gain_loss_rows(ax, prof_cas, "cas_type", {"no cas gene within 20 kb": "no cas gene\nwithin 20 kb",
                                                      "untyped": "cas, untyped"}, xmax=60)
            ax.set_xlabel("arrays with the\nchange (%)")
            for j, (c, lab) in enumerate(((GAIN_C, "gain"), (LOSS_C, "loss"))):
                ftext(133 + j * 14, 107.5, lab, fontsize=5.4, va="center", ha="left", color=INK)
                frect(130.2 + j * 14, 106.7, 2.0, 1.6, facecolor=c, edgecolor="none")

        def panel_hyper(L):
            letter(L, 2, 115)
            ftext(8, 117.2, "how many different leader-most spacers a population holds", fontsize=6.3, va="center",
                  ha="left", color=INK)
            t = prof_env[(prof_env.category != "all") & (prof_env.arrays_evaluable.astype(int) >= 15)].copy()
            t["n"] = t.arrays_evaluable.astype(int)
            t["ctrl"] = t.category.isin(("isolate", "mock")).astype(int)
            t = t.sort_values(["ctrl", "n"], ascending=[True, False]).reset_index(drop=True)
            ax = axes(41, 121, 46, 38)
            pa = prof_arr[prof_arr.evaluable.astype(int) == 1]
            for i, r in t.iterrows():
                v = sorted(pa[pa.category == r.category].first_spacers_per_30.astype(float))
                jit = [((j * 0.618034) % 1 - 0.5) * 0.62 for j in range(len(v))]
                ax.plot(v, [i + d for d in jit], "o", ms=2.2, mfc=INK, mec="none", alpha=0.4, clip_on=False)
            ax.set_xscale("log")
            ax.set_xlim(0.9, 32)
            ax.set_xticks([1, 3, 10, 30])
            ax.set_xticklabels(["1", "3", "10", "30"])
            ax.minorticks_off()
            ax.set_yticks(range(len(t)))
            ax.set_yticklabels([f"{ENV.get(r.category, r.category)} ({r.n})" for _, r in t.iterrows()])
            ax.set_ylim(len(t) - 0.4, -0.6)
            ax.tick_params(axis="y", length=0)
            ax.set_xlabel("leader-most spacers in 30 reads (distinct), one point per array")

        def panel_internal(L):
            letter(L, 98, 115)
            ftext(104, 117.2, "spacers lost inside the array", fontsize=6.3, va="center", ha="left", color=INK)
            pe = prof_ev[(prof_ev.state == "polymorphic") & (prof_ev.kind == "gap")]
            lead = pe[(pe.side == "leader") & (pe.leader_reads.astype(int) >= 30)]
            sizes = collections.Counter(min(int(v), 6) for v in lead.assembly_spacers_missing)
            ax = axes(110, 123, 28, 30)
            ax.bar(range(1, 7), [sizes[i] for i in range(1, 7)], color="#B5B5B5", edgecolor=INK, linewidth=0.3, width=0.7)
            for i in range(1, 7):
                ax.text(i, sizes[i] + 0.6, str(sizes[i]), ha="center", va="bottom", fontsize=5.2)
            ax.set_xticks(range(1, 7))
            ax.set_xticklabels(["1", "2", "3", "4", "5", "6+"])
            ax.set_xlabel("spacers missing in one gap")
            ax.set_ylabel("polymorphic gaps")
            both = pe[pe.side_reads.astype(int) >= 30].drop_duplicates(["genome", "array", "after_spacer", "before_spacer"])
            fifth = collections.Counter(min(int(float(v) * 5), 4) for v in both.position)
            ax = axes(151, 123, 28, 30)
            ax.bar(range(5), [fifth[i] for i in range(5)], color="#B5B5B5", edgecolor=INK, linewidth=0.3, width=0.7)
            for i in range(5):
                ax.text(i, fifth[i] + 0.4, str(fifth[i]), ha="center", va="bottom", fontsize=5.2)
            ax.set_xticks([0, 4])
            ax.set_xticklabels(["leader", "trailer"])
            ax.set_xlabel("place in the array (fifths)")
            ax.set_ylabel("polymorphic gaps")

        def panel_sharing(L):
            letter(L, 2, 0)
            ftext(8, 2.2, "new spacers shared between samples", fontsize=6.3, va="center", ha="left", color=INK)
            ax = axes(14, 11, 52, 27)
            x, ticks, labs = 0, [], []
            for name in share_k.set.drop_duplicates():
                sub = share_k[share_k.set == name]
                kmax = int(sub.in_samples.astype(int).max())
                start = x
                for k in range(1, kmax + 1):
                    on = int(sub[(sub.in_samples.astype(int) == k) & (sub.on_prophage.astype(int) == 1)].new_spacers.astype(int).sum())
                    off = int(sub[(sub.in_samples.astype(int) == k) & (sub.on_prophage.astype(int) == 0)].new_spacers.astype(int).sum())
                    ax.bar(x, on, color=PRO_C[0], edgecolor=INK, linewidth=0.3, width=0.7)
                    ax.bar(x, off, bottom=on, color="#DADADA", edgecolor=INK, linewidth=0.3, width=0.7)
                    ax.text(x, on + off + 0.6, str(on + off), ha="center", va="bottom", fontsize=5.0)
                    ticks.append(x)
                    labs.append(str(k))
                    x += 1
                org, ctype = name.split(", ")
                short = "$\\it{Megasphaera}$" if org.startswith("Megasphaera") else "JADJCP01"
                ax.text((start + x - 1) / 2, -0.15, f"{short}\n{ctype}", ha="center", va="top", fontsize=5.0, color=INK,
                        transform=ax.get_xaxis_transform(), linespacing=1.05)
                x += 0.8
            ax.set_xticks(ticks)
            ax.set_xticklabels(labs)
            ax.set_ylabel("distinct new spacers")
            ax.set_xlabel("found in this many samples", labelpad=17)
            frect(14, 5.4, 1.8, 1.8, facecolor=PRO_C[0], edgecolor="none")
            ftext(16.6, 6.3, "on the prophage", fontsize=5.3, va="center", ha="left", color=INK)
            frect(36, 5.4, 1.8, 1.8, facecolor="#DADADA", edgecolor="none")
            ftext(38.6, 6.3, "other or no source", fontsize=5.3, va="center", ha="left", color=INK)

        def panel_match(L):
            letter(L, 74, 0)
            ftext(80, 2.2, "spacers against an own prophage:\nperfect match", fontsize=6.3, va="top", ha="left", color=INK,
                  linespacing=1.1)
            mq = match[match.scope.str.startswith("screen")]
            ax = axes(92, 13, 24, 25)
            tab = {}
            for i, r in enumerate(mq.itertuples()):
                k, n = int(r.perfect), int(r.on_own_prophage)
                tab[r.spacers] = (k, n - k)
                pp, lo, hi = wilson(k, n)
                ax.plot([i, i], [100 * lo, 100 * hi], color=INK, lw=0.7)
                ax.plot(i, 100 * pp, "o", ms=4.2, mfc="#555555", mec="white", mew=0.5)
                ax.text(i + 0.12, 100 * pp, f"{k} / {n}", va="center", ha="left", fontsize=5.3)
            ax.set_xticks(range(len(mq)))
            ax.set_xticklabels([f"{s}\nspacers" for s in mq.spacers])
            ax.set_xlim(-0.5, len(mq) - 0.1)
            ax.set_ylim(50, 100)
            ax.set_ylabel("without a mismatch (%)")
            if len(tab) == 2:
                (a1, b1), (a2, b2) = tab["polymorphic"], tab["fixed"]
                ax.text(-0.4, 52, f"P = {fisher_p(a1, b1, a2, b2):.2f}", fontsize=5.4, va="bottom", ha="left", color=INK)

        def panel_escape(L):
            letter(L, 124, 0)
            ftext(130, 2.2, "variable positions of the prophage\nin the reads of the population", fontsize=6.3, va="top",
                  ha="left", color=INK, linespacing=1.1)
            ax = axes(152, 15, 27, 23)
            classes = ["PAM and seed", "rest of the protospacer", "rest of the prophage"]
            cols = ["#D55E00", "#E69F00", "#9A9A9A"]
            samples = list(esc["sample"].drop_duplicates())
            for i, sname in enumerate(samples):
                for j, (c, col) in enumerate(zip(classes, cols)):
                    r = esc[(esc["sample"] == sname) & (esc.position_class == c)].iloc[0]
                    v = float(r.variable_per_kb) if r.variable_per_kb != "" else 0.0
                    yy = i + (j - 1) * 0.26
                    ax.barh(yy, v, height=0.22, color=col, edgecolor=INK, linewidth=0.3)
                    ax.text(v + 0.2, yy, f"{int(r.variable)} / {int(r.positions):,}", va="center", ha="left", fontsize=4.8)
            ax.set_yticks(range(len(samples)))
            ax.set_yticklabels(samples)
            ax.set_ylim(len(samples) - 0.45, -0.55)
            ax.set_xlim(0, 12)
            ax.set_xlabel("variable positions per kb")
            ax.tick_params(axis="y", length=0)
            for j, (c, col) in enumerate(zip(classes, cols)):
                frect(130 + j * 17.5, 9.6, 1.8, 1.8, facecolor=col, edgecolor="none")
                ftext(132.3 + j * 17.5, 10.5, ("PAM + seed", "protospacer", "prophage")[j], fontsize=5.0, va="center",
                      ha="left", color=INK)

        # ================================================================ read-level spacers and MGE-host links
        SAMPLE = {"hotspring_1": "hot spring 1", "hotspring_2": "hot spring 2", "sludge_1": "sludge",
                  "madison_200702a": "activated sludge, Madison", "bnr_1": "wastewater, BNR", "soil_s3_1": "soil",
                  "cow_bioreactor_1": "rumen reactor 1", "mealworm_2": "insect gut", "infant_27": "infant gut",
                  "96plex": "mock community, control"}
        ASM_C = "#9A9A9A"

        def linkage_rows():
            t = lnk.copy()
            for c in ("spacers_assembly", "spacers_read_only", "mge_links_2plus_assembly", "mge_links_2plus_with_reads",
                      "host_genomes"):
                t[c] = t[c].astype(int)
            return t.sort_values("spacers_read_only", ascending=False).reset_index(drop=True)

        def panel_spacers_links(L, h=38):
            """Ten samples, one row each: the spacers of their arrays (assembled + only in single reads) and the MGE-host
            links (host genome x target contig, MGE by geNomad, >= 2 matching spacers) from the assembled spacers + the
            links the read-level spacers add."""
            letter(L, 2, 0)
            t = linkage_rows()
            y = list(range(len(t)))
            cols = (("spacers_assembly", "spacers_read_only", "CRISPR spacers", (41, 3, 62, h), 4000),
                    ("mge_links_2plus_assembly", None, "MGE-host links", (113, 3, 62, h), None))
            for base, add, xlabel, box, step in cols:
                ax = axes(*box)
                A = t[base]
                G = t[add] if add else t.mge_links_2plus_with_reads - t.mge_links_2plus_assembly
                ax.barh(y, A, height=0.62, color=ASM_C, edgecolor="none")
                ax.barh(y, G, left=A, height=0.62, color=GAIN_C, edgecolor="none")
                top = int((A + G).max())
                for i in y:
                    if G[i] > 0:
                        ax.text(A[i] + G[i] + 0.015 * top, i, f"+{G[i]:,}", va="center", ha="left", fontsize=5.2, color=INK)
                ax.set_ylim(len(t) - 0.45, -0.6)
                ax.set_xlim(0, top * 1.16)
                ax.set_xlabel(xlabel)
                ax.tick_params(axis="y", length=0)
                if add:
                    ax.set_yticks(y)
                    ax.set_yticklabels([f"{SAMPLE.get(s_, s_)} ({n})" for s_, n in zip(t["sample"], t.host_genomes)])
                    ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(step))
                    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
                else:
                    ax.set_yticks([])
                    for j, (c, lab) in enumerate(((ASM_C, "assembled spacers"), (GAIN_C, "added by single reads"))):
                        ax.barh(len(t) - 2.5 + j * 0.95, 0.035 * top, left=0.52 * top * 1.16, height=0.45, color=c,
                                edgecolor="none")
                        ax.text(0.52 * top * 1.16 + 0.055 * top, len(t) - 2.5 + j * 0.95, lab, va="center", ha="left",
                                fontsize=5.4, color=INK)

        def panel_env(L, h=45):
            """One row per environment, three columns on one set of rows: the arrays that change inside a population
            (gain, loss), the spacers of the arrays (assembled + only in single reads of the clone) and the MGE-host links
            (>= 2 matching spacers, MGE by geNomad) from the assembled spacers + those the read-level spacers add. The
            spacers and the links are summed over the samples of the environment."""
            letter(L, 2, 0)
            ax = axes(38, 3, 40, h)
            t = gain_loss_rows(ax, prof_env, "category", ENV, drop=("isolate", "mock"), xmax=88, num_fs=5.0, ci=False,
                               sep=0.22, frac=True)
            ax.set_xlabel("arrays with the change (%)")
            gain_loss_key(ax, 40, len(t) - 2.7, 2.6, ("arrays that gained spacers", "arrays that lost spacers"))
            ylim = ax.get_ylim()
            e = linkage_rows().groupby("category")[["spacers_assembly", "spacers_read_only", "mge_links_2plus_assembly",
                                                    "mge_links_2plus_with_reads"]].sum()
            e = e.reindex(list(t.category)).fillna(0).astype(int).reset_index()
            y = list(range(len(e)))
            cols = (("spacers_assembly", e.spacers_read_only, "CRISPR spacers", (93, 3, 40, h)),
                    ("mge_links_2plus_assembly", e.mge_links_2plus_with_reads - e.mge_links_2plus_assembly,
                     "MGE-host links", (141, 3, 40, h)))
            for k, (base, G, xlabel, box) in enumerate(cols):
                ax = axes(*box)
                A = e[base]
                ax.barh(y, A, height=0.5, color=ASM_C, edgecolor="none")
                ax.barh(y, G, left=A, height=0.5, color=GAIN_C, edgecolor="none")
                top = max(1, int((A + G).max()))
                for i in y:
                    if G[i] > 0:
                        ax.text(A[i] + G[i] + 0.015 * top, i, f"+{G[i]:,}", va="center", ha="left", fontsize=5.2, color=INK)
                ax.set_ylim(*ylim)
                ax.set_xlim(0, top * 1.2)
                ax.set_xlabel(xlabel)
                ax.set_yticks([])
                ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4, integer=True))
                ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
                if k == 1:
                    for j, (c, lab) in enumerate(((ASM_C, "assembled spacers"), (GAIN_C, "added by single reads"))):
                        yy = len(e) - 2.7 + j * 0.8
                        ax.barh(yy, 0.04 * top, left=0.45 * top, height=0.42, color=c, edgecolor="none")
                        ax.text(0.51 * top, yy, lab, va="center", ha="left", fontsize=5.4, color=INK)
            return e

        # ================================================================ the figures
        if kind == "main":
            if a.layout == "environment":                # a + c of the eighth version on one set of rows
                at(0, 2)
                panel_env("a")
                at(0, 64)
                panel_lmucosae_compact("b", wide=True)
            else:
                at(0, 0)
                panel_profile("a", box=(41, 4, 48, 44), key_x=35, key_y=5.4, ci=False, notes=False)
                panel_lmucosae_compact("b")
                at(0, 57)
                panel_spacers_links("c")
            name = "fig_crispr"
        elif kind == "s1":                               # the cases: who the new spacers target
            at(0, 0)
            panel_screen("a")
            panel_pam("b")
            at(0, -64)
            panel_megasphaera("c")
            at(0, -59)
            panel_jadjcp01("d")
            at(0, 99)
            panel_escape("e")
            at(0, 172)
            panel_sharing("f")
            panel_match("g")
            name = "fig_crispr_supp1_dynamics"
        elif kind == "s3":                               # prophage carriers against cells with a spacer against it
            at(0, 2)
            panel_exclusion_bars("a")
            at(-124, -88)
            panel_exclusion("b")
            at(0, 70)
            panel_lmucosae_chromosome("c", lx=72, ly=0, box=(92, 11, 78, 40))
            name = "fig_crispr_supp3_exclusion"
        else:                                            # the profile of all arrays and the protospacers
            at(0, -112)
            panel_hyper("a")
            at(0, 0)
            panel_ends("b")
            at(-124, 5)
            panel_cas("c")
            at(-30, -58)
            panel_internal("d")
            at(0, 115)
            panel_phylum("e", lx=2, ly=0, box=(41, 6, 40, 33), title="gain and loss by phylum (natural communities)",
                         two_lines=False)
            at(0, 167)
            panel_map("f", list(pstat.set))
            name = "fig_crispr_supp2_spacer_profile"
        os.makedirs(a.fig_dir, exist_ok=True)
        for ext in ("pdf", "png"):
            fig.savefig(f"{a.fig_dir}/{name}.{ext}", dpi=300)
        plt.close(fig)
        print(f"figure: {a.fig_dir}/{name}.pdf / .png")
        return name

    names = {build("main", 113 if a.layout == "environment" else 109): "Fig_crispr", build("s1", 220): "Fig_crispr_supp1_dynamics",
             build("s2", 245): "Fig_crispr_supp2_spacer_profile", build("s3", 140): "Fig_crispr_supp3_exclusion"}
    print(f"source data: {D}/")
    if a.repo_copy:
        os.makedirs(f"{a.repo_copy}/source_data", exist_ok=True)
        for src, dst in names.items():
            for ext in ("pdf", "png"):
                shutil.copy(f"{a.fig_dir}/{src}.{ext}", f"{a.repo_copy}/{dst}.{ext}")
        for f in sorted(os.listdir(D)):
            shutil.copy(f"{D}/{f}", f"{a.repo_copy}/source_data/{f}")
        print(f"copied to {a.repo_copy}/")


if __name__ == "__main__":
    main()
