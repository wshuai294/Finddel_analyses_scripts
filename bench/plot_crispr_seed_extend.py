"""Figure: the new spacers of a sample that have a located target, from the contigs of the assembly alone and
with Finddel (InDel records and elements assembled from the raw reads). One bar per sample. Reads only the source
data CSV that bench/crispr_seed_extend_figure_data.py wrote beside the figure:
  crispr_seed_extend_source_data.csv   one row per new spacer
usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_crispr_seed_extend.py
           [--fig-dir DIR] [--repo-copy bench/figures/crispr_seed_extend]
"""
import argparse, os, shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix

ap = argparse.ArgumentParser()
ap.add_argument("--fig-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/crispr_seed_extend")
ap.add_argument("--repo-copy", default="")
a = ap.parse_args()
D = a.fig_dir
plt.rcParams.update({"font.size": 6.5, "axes.titlesize": 7, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6.5,
                     "legend.fontsize": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False})
MM = 1 / 25.4
INK, MUTED = "#222222", "#666666"
ASM, FINDDEL = "#999999", "#0072B2"          # grey = the assembly alone; blue = the fixed Finddel colour

d = pd.read_csv(f"{D}/crispr_seed_extend_source_data.csv", keep_default_na=False)
d["target"] = d["target"].map(strip_id_prefix)   # finddel_record / findel_record (a CSV written before the rename) -> record
t = d.groupby("sample").agg(n=("spacer", "size"), assembly=("target", lambda s: (s == "assembly").sum()),
                            finddel=("target", lambda s: s.isin(["record", "element"]).sum()),
                            finddel_record=("target", lambda s: (s == "record").sum()),
                            finddel_element=("target", lambda s: (s == "element").sum())).reset_index()
t["before"] = 100 * t.assembly / t.n
t["after"] = 100 * (t.assembly + t.finddel) / t.n
t = t.sort_values(["after", "n"], ascending=True).reset_index(drop=True)

fig, ax = plt.subplots(figsize=(120 * MM, (14 + 5.2 * len(t)) * MM))
for i, r in t.iterrows():
    ax.barh(i, r.before, height=0.66, color=ASM, edgecolor="white", linewidth=0.6)
    ax.barh(i, r.after - r.before, left=r.before, height=0.66, color=FINDDEL, edgecolor="white", linewidth=0.6)
    label = f"{r.before:.0f}%" if r.finddel == 0 else f"{r.before:.0f}%  to  {r.after:.0f}%   (+{int(r.finddel):,} spacers)"
    ax.text(r.after + 1.2, i, label, va="center", ha="left", fontsize=6, color=INK if r.finddel else MUTED)
ax.set_yticks(range(len(t)))
ax.set_yticklabels([f"{s.replace('_', ' ')}  (n = {n:,})" for s, n in zip(t["sample"], t.n)], color=INK)
ax.set_xlim(0, 100)
ax.set_ylim(-0.6, len(t) - 0.4)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("newly acquired spacers with a located target (%)")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=ASM), plt.Rectangle((0, 0), 1, 1, color=FINDDEL)],
          labels=["contigs of the assembly alone", "added by Finddel (InDel records, elements assembled from reads)"],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), frameon=False, handlelength=1.0, handleheight=0.8, labelspacing=0.35,
          borderaxespad=0.2)

for ext in ("pdf", "png"):
    fig.savefig(f"{D}/crispr_seed_extend.{ext}", dpi=300, bbox_inches="tight")
if a.repo_copy:
    os.makedirs(a.repo_copy, exist_ok=True)
    for f in ("crispr_seed_extend.pdf", "crispr_seed_extend.png", "crispr_seed_extend_source_data.csv"):
        shutil.copy(f"{D}/{f}", a.repo_copy)

print(f"figure: {D}/crispr_seed_extend.pdf / .png")
print(f"source data: {D}/crispr_seed_extend_source_data.csv")
for _, r in t[::-1].iterrows():
    print(f"  {r['sample']}: n {r.n:,}, assembly alone {r.before:.1f}%, with Finddel {r.after:.1f}% "
          f"(+{r.finddel}: {r.finddel_record} in records, {r.finddel_element} on elements from reads)")
tot = t[["n", "assembly", "finddel", "finddel_record", "finddel_element"]].sum()
print(f"all {len(t)} samples: {tot.n:,} new spacers, assembly alone {tot.assembly / tot.n:.1%}, with Finddel "
      f"{(tot.assembly + tot.finddel) / tot.n:.1%} (+{tot.finddel}: {tot.finddel_record} records, {tot.finddel_element} elements)")
