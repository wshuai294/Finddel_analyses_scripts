#!/usr/bin/env python
"""Supplementary figure: computational resources of Finddel (controlled run, shuai 2026-12-19). 183 mm wide, 2 x 2.

  a  wall time per isolate-pair mixture (4 threads): the mapping every tool needs, Finddel, Sniffles2 (default and
     mosaic), cuteSV, SVIM; one point per mixture, the bar is the median
  b  the same groups, peak memory of the whole process tree
  c  real metagenomes (24 threads), one point per sample: total CPU time (the pool index of the sample plus the
     mapping and the Finddel run of its timed genomes) against the sample's read volume; linear axes from zero, the
     least-squares line and its slope
  d  the same samples, peak memory (the largest of these steps)

Reads ONLY <dir>/source_data/fig_resources_source_data_ab.csv and _cd.csv (bench/resources_collect.py).
Usage (env sv_bench): python bench/plot_fig_resources.py --dir bench/figures/paper_final_v2/fig_resources
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_fonts as PF  # noqa: E402
from plot_fig1 import CALLERS, GREEN, GRID, INK, MM  # noqa: E402

W, H = 183.0, 118.0                                  # mm
COL = {lab: c for _, lab, c, _, _ in CALLERS}        # Finddel, Sniffles2, Sniffles2 mosaic, cuteSV, SVIM
GROUPS = [("mapping", "Mapping", GREEN, True), ("Finddel", "Finddel", COL["Finddel"], True),
          ("Sniffles2", "Sniffles2", COL["Sniffles2"], True), ("Sniffles2 mosaic", "Sniffles2\nmosaic", COL["Sniffles2"], False),
          ("cuteSV", "cuteSV", COL["cuteSV"], True), ("SVIM", "SVIM", COL["SVIM"], True)]       # key, label, hue, filled


def duration(s):
    return f"{s:.1f} s" if s < 60 else f"{s / 60:.1f} min" if s < 3600 else f"{s / 3600:.1f} h"


def memory(g):
    return f"{g * 1000:.0f} MB" if g < 1 else f"{g:.1f} GB"


def plain(v, _=None):
    return f"{v:,.0f}" if v >= 1 else f"{v:g}"


def log_axis(axis, lim):
    """Plain numbers on a log axis; the 2 and 5 of a decade are labeled only when the axis spans under ~1.5 decades."""
    def minor(v, _):
        lo, hi = lim()
        lead = round(v / 10 ** np.floor(np.log10(v)))
        return plain(v) if hi / lo < 30 and lead in (2, 5) else ""
    axis.set_major_formatter(matplotlib.ticker.FuncFormatter(plain))
    axis.set_minor_formatter(matplotlib.ticker.FuncFormatter(minor))


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.5)
        ax.spines[side].set_color(INK)
    ax.tick_params(width=0.5, length=2.5, color=INK, labelcolor=INK, pad=2)
    ax.tick_params(which="minor", width=0.4, length=1.5, color=INK)
    ax.grid(axis="y", color=GRID, lw=0.4, zorder=0)
    ax.set_axisbelow(True)


def strip(ax, d, col, ylabel, fmt, rng):
    for i, (key, lab, hue, filled) in enumerate(GROUPS):
        v = d.loc[d["group"] == key, col].to_numpy()
        x = i + rng.uniform(-0.27, 0.27, len(v))
        ax.scatter(x, v, s=5, marker="o", facecolor=hue if filled else "white", edgecolor=hue, linewidth=0.4,
                   alpha=0.55 if filled else 0.9, zorder=3, rasterized=False)
        m = float(np.median(v))
        ax.plot([i - 0.36, i + 0.36], [m, m], color=INK, lw=1.0, zorder=4, solid_capstyle="butt")
        ax.text(i, 1.02, fmt(m), transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=PF.TEXT_PT,
                color=INK)
    ax.set_yscale("log")
    log_axis(ax.yaxis, ax.get_ylim)
    ax.set_xticks(range(len(GROUPS)))
    ax.set_xticklabels([g[1] for g in GROUPS])
    ax.set_xlim(-0.6, len(GROUPS) - 0.4)
    ax.set_ylabel(ylabel)
    ax.tick_params(axis="x", length=0)
    style(ax)


def scatter(ax, d, col, ylabel, unit, ymax, ystep):
    """One point per sample on linear axes from zero, the least-squares line, a legend with its slope; returns the fit."""
    x, y = d["pool_gb"].to_numpy(), d[col].to_numpy()
    slope, icept = np.polyfit(x, y, 1)
    r = float(np.corrcoef(x, y)[0, 1])
    assert x.max() < 140 and y.max() < 0.8 * ymax, f"{col}: a point is outside the axis or under the legend"
    xs = np.array([x.min(), x.max()])
    pts = ax.scatter(x, y, s=16, marker="o", facecolor=COL["Finddel"], edgecolor="white", linewidth=0.4, alpha=0.9,
                     zorder=3)
    line, = ax.plot(xs, slope * xs + icept, color=INK, lw=0.8, zorder=2, solid_capstyle="butt")
    # the legend names the slope of the line, the number the Results text gives (RESULTS.md)
    ax.legend([pts, line], ["One sample", f"Linear fit, {slope:.2g} {unit} per Gb of reads (r = {r:.2f})"],
              loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False, borderaxespad=0.3, borderpad=0.2,
              handlelength=1.6, handletextpad=0.5, labelspacing=0.35)
    ax.set_xlim(0, 140)
    ax.set_xticks(range(0, 141, 20))
    ax.set_ylim(0, ymax)
    ax.set_yticks(np.arange(0, ymax + 1e-9, ystep))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(plain))
    ax.set_xlabel("HiFi reads of the sample (Gb)")
    ax.set_ylabel(ylabel)
    style(ax)
    return slope, icept, r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="the figure folder (holds source_data/)")
    ap.add_argument("--figure-name", default="Fig_resources")
    a = ap.parse_args()
    ab = pd.read_csv(f"{a.dir}/source_data/fig_resources_source_data_ab.csv")
    cd = pd.read_csv(f"{a.dir}/source_data/fig_resources_source_data_cd.csv")

    PF.use_paper_font()
    fig = plt.figure(figsize=(W * MM, H * MM))
    L, R, T, B, GX, GY = 14.0, 3.0, 8.0, 10.0, 17.0, 20.0           # mm
    pw, ph = (W - L - R - GX) / 2, (H - T - B - GY) / 2
    box = {"a": (L, B + ph + GY), "b": (L + pw + GX, B + ph + GY), "c": (L, B), "d": (L + pw + GX, B)}
    ax = {k: fig.add_axes([x / W, y / H, pw / W, ph / H]) for k, (x, y) in box.items()}
    rng = np.random.default_rng(1)
    n_case = ab["case"].nunique()
    threads_ab = int(ab["cpus"].iloc[0])
    threads_cd = int(cd["cpus"].iloc[0])
    assert cd["sample"].is_unique and cd["n_genomes"].nunique() == 1
    n_genomes = int(cd["n_genomes"].iloc[0])
    strip(ax["a"], ab, "wall_s", f"Wall time (s), {threads_ab} threads", duration, rng)
    strip(ax["b"], ab, "peak_gb", "Peak memory (GB)", memory, rng)
    # the top fifth of each axis is kept free of points for the legend
    fit_c = scatter(ax["c"], cd, "cpu_h", "Total CPU time (h)", "CPU h", 50, 10)
    fit_d = scatter(ax["d"], cd, "peak_gb", "Peak memory (GB)", "GB", 600, 100)
    for k, (x, y) in box.items():
        fig.text((x - L + 1.0) / W, (y + ph + 5.0) / H, k, fontsize=PF.LETTER_PT, fontweight="bold", va="bottom",
                 ha="left")
    PF.assert_text_sizes(fig)
    for ext in ("pdf", "png"):
        fig.savefig(f"{a.dir}/{a.figure_name}.{ext}", dpi=300)
    print(f"figure      {os.path.abspath(a.dir)}/{a.figure_name}.pdf / .png")
    print(f"source data {os.path.abspath(a.dir)}/source_data/fig_resources_source_data_ab.csv, _cd.csv")
    print(f"a, b: {n_case} mixtures, {threads_ab} threads; median wall / peak memory per group")
    for key, *_ in GROUPS:
        s = ab[ab["group"] == key]
        print(f"  {key:17s} n {len(s):3d}  wall {duration(s['wall_s'].median()):>9s} (max {duration(s['wall_s'].max())})  "
              f"CPU {duration(s['cpu_s'].median()):>9s}  memory {memory(s['peak_gb'].median()):>8s} (max {memory(s['peak_gb'].max())})")
    print(f"c, d: {len(cd)} samples, {n_genomes} genomes each, {threads_cd} threads; reads {cd['pool_gb'].min():.1f} to "
          f"{cd['pool_gb'].max():.1f} Gb")
    print(f"  total CPU time  median {cd['cpu_h'].median():.1f} h (range {cd['cpu_h'].min():.1f} to {cd['cpu_h'].max():.1f} h); "
          f"pool index {cd['cpu_h_pool'].sum() / cd['cpu_h'].sum():.0%}, mapping {cd['cpu_h_map'].sum() / cd['cpu_h'].sum():.0%}, "
          f"Finddel run {cd['cpu_h_run'].sum() / cd['cpu_h'].sum():.0%} of the sum over samples")
    for name, (k, b, r) in (("total CPU time (h)", fit_c), ("peak memory (GB)", fit_d)):
        print(f"  least squares, {name} = {k:.3f} x reads (Gb) {b:+.2f}, r {r:.3f}")
    print(f"  peak memory     median {cd['peak_gb'].median():.0f} GB (range {cd['peak_gb'].min():.0f} to "
          f"{cd['peak_gb'].max():.0f} GB); the step with the peak: {cd['peak_step'].value_counts().to_dict()}")


if __name__ == "__main__":
    main()
