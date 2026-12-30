#!/usr/bin/env python
"""Supplementary figure, two panels: a = distance from each LOOT locus to the nearest LSR gene (bench/plot_supp_loot_lsr_distance.py),
b = LOOT RNA read depth around the best covered locus and against the reference RNAs (bench/plot_supp_loot_transcription.py).
Reads only the source data CSVs; writes the rows drawn to <out>/source_data_distance_transcription/.
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_supp_loot_distance_transcription.py
"""
import argparse, os, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import paper_fonts as PF  # noqa: E402
import plot_supp_loot_lsr_distance as PD  # noqa: E402
import plot_supp_loot_transcription as PT  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--out", default=f"{HERE}/figures/paper_final_v2/fig_loot")
ap.add_argument("--copy-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/supp_loot_lsr_distance_2026-12-22")
a = ap.parse_args()
OUT, STEM = a.out, "FigS_loot_distance_transcription"
SD = f"{OUT}/source_data_distance_transcription"
os.makedirs(SD, exist_ok=True); os.makedirs(a.copy_dir, exist_ok=True)
lo = pd.read_csv(f"{OUT}/source_data_lsr_distance/FigS_loot_lsr_distance_source_data_loci.csv")
tb = PT.load_tables(f"{OUT}/source_data")

MM, W, H = 1 / 25.4, 183.0, 53.0
PX = 62.0                                   # left edge (mm) of panel b
INK = PT.INK
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([11.5 / W, 1 - 39.5 / H, 49.5 / W, 36.5 / H])
v = PD.draw_distance(ax, lo)
bx = lambda l, b, w, h: [(PX + l) / W, 1 - (b + h) / H, w / W, h / H]
rr, XL, exl, ex = PT.draw_transcription(fig, tb, bx, X0=14.0, XW=58.0, BX=92.5, BW=19.5,
                                        xlabel="position from the LOOT 5' end (nt),\nLOOT reading to the right",
                                        barlabel="mean read depth,\nsame genome")
for letter, x in (("a", 0.0), ("b", PX)):
    fig.text(x / W, 1 - 0.3 / H, letter, fontsize=PF.LETTER_PT, fontweight="bold", va="top", ha="left", color=INK)
sizes = PF.assert_text_sizes(fig)
for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}/{STEM}.{ext}", dpi=300)
    shutil.copy(f"{OUT}/{STEM}.{ext}", a.copy_dir)
plt.close(fig)
lo.to_csv(f"{SD}/{STEM}_source_data_a_loci.csv", index=False)
tb["wp"].to_csv(f"{SD}/{STEM}_source_data_b_depth.csv", index=False)
tb["wg"].to_csv(f"{SD}/{STEM}_source_data_b_genes.csv", index=False)
tb["rf"].to_csv(f"{SD}/{STEM}_source_data_b_reference_rnas.csv", index=False)
tb["en"].to_csv(f"{SD}/{STEM}_source_data_b_loci_with_reads.csv", index=False)
print("figure:", f"{OUT}/{STEM}.pdf", f"{OUT}/{STEM}.png", "| text sizes", sizes, "| size mm", W, H)
print("source data:", SD)
print("a:", dict(zip(PD.LAB, v.tolist())))
print("b: locus", ex, "| reference:", "; ".join(f"{x[0]} {x[1]:.0f}x" for x in rr))
