"""Figure: AlphaFold3 segment models of Omnitrophota g00802 (ref, 15,478 aa) vs DEL_64 (4,151 aa).
Reads only the source_data written by bench/omnitrophota_g00802_af3_fig_data.py (plus the domain map CSVs and
the AF3 cif models for the PyMOL renders). Re-runnable; renders are cached in source_data/renders/.
Run: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_omnitrophota_g00802_af3.py [--rerender]
"""
import csv, os, textwrap, subprocess, sys, shutil, tempfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.gridspec import GridSpec
import matplotlib.image as mpimg

OUT = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_af3"
SD = OUT + "/source_data"
REN = SD + "/renders"
AF = "/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-24_g00802_af3/models/"
DM = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_del64_protein/source_data/"
PYMOL = "/home/shuaiw/miniconda3/envs/pymol/bin/pymol"
REPO_COPY = "/home/shuaiw/Finddel/bench/figures/omnitrophota_g00802_af3"
os.makedirs(REN, exist_ok=True); os.makedirs(REPO_COPY, exist_ok=True)

COL = {"membrane": "#0072B2", "regulatory": "#009E73", "enzyme": "#E69F00", "tpr": "#CC79A7",
       "tm": "#111111", "none": "#BDBDBD", "fs_tail": "#D55E00"}
FS = "#D55E00"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "pdf.fonttype": 42})
rd = lambda p: list(csv.DictReader(open(p)))

res = rd(SD + "/g00802_af3_per_residue.csv")
segs = rd(SD + "/g00802_af3_segments.csv")
doms = rd(DM + "domains.csv"); tms = rd(DM + "tm_helices.csv"); reps = rd(DM + "internal_repeats.csv")
tpr = {r["item"]: r for r in rd(SD + "/g00802_af3_domain_plddt.csv")}
N, ND = 15478, 4151
seginfo = {s["seg"]: s for s in segs}
byseg = {}
for r in res: byseg.setdefault(r["seg"], []).append(r)

# ---------------- renders (PyMOL, headless) ----------------
VIEWS = [(s["seg"], s["seg"], 1, int(s["length"])) for s in segs]
VIEWS.append(("S04kept", "S04", 1, 640))     # S04 residues aa 3501-4140, the part DEL_64 keeps
def need_render():
    return "--rerender" in sys.argv or any(not os.path.exists(f"{REN}/{v[0]}.png") for v in VIEWS)
if need_render():
    lines = ["from pymol import cmd", "cmd.bg_color('white')", "cmd.set('ray_shadow',0)", "cmd.set('antialias',2)",
             "cmd.set('cartoon_fancy_helices',1)", "cmd.set('ray_opaque_background',1)", "cmd.set('depth_cue',0)",
             "cmd.set('cartoon_loop_radius',0.18)", "cmd.set('cartoon_oval_length',1.0)",
             "cmd.set('cartoon_loop_quality',6)",
             "COL=%r" % {k: [int(v[i:i + 2], 16) / 255 for i in (1, 3, 5)] for k, v in COL.items()},
             "for k,v in COL.items(): cmd.set_color('c_'+k,v)"]
    for name, seg, r0, r1 in VIEWS:
        rows = byseg[seg]
        lines += ["cmd.delete('all')", f"cmd.load({AF + seg + '.cif'!r},'m')", "cmd.hide('everything')",
                  f"cmd.select('keep','m and resi {r0}-{r1}')", "cmd.show('cartoon','keep')"]
        # colour runs
        runs, cur = [], None
        for r in rows:
            i = int(r["local_resi"])
            if not (r0 <= i <= r1): continue
            c = "tm" if (r["tm_helix"] == "1" and r["domain_class"] != "fs_tail") else r["domain_class"]
            if cur and cur[0] == c and cur[2] == i - 1: cur[2] = i
            else:
                if cur: runs.append(cur)
                cur = [c, i, i]
        runs.append(cur)
        lines.append("cmd.color('c_none','keep')")
        for c, a, b in runs:
            if c != "none": lines.append(f"cmd.color('c_{c}','m and resi {a}-{b}')")
        lines += ["cmd.orient('keep')", "cmd.zoom('keep',complete=1,buffer=2)", "cmd.clip('slab',500)",
                  f"cmd.png({REN + '/' + name + '.png'!r},700,700,dpi=200,ray=1)"]
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as f:
        f.write("\n".join(lines)); tmp = f.name
    subprocess.run([PYMOL, "-cq", tmp], check=True)
    shutil.copy(tmp, SD + "/render_pymol_script.py")
    for fn in os.listdir(REN):   # crop white margins
        im = mpimg.imread(f"{REN}/{fn}")[..., :3]
        m = np.where((im < 0.98).any(axis=2))
        y0, y1, x0, x1 = m[0].min(), m[0].max(), m[1].min(), m[1].max()
        mpimg.imsave(f"{REN}/{fn}", im[max(y0 - 6, 0):y1 + 7, max(x0 - 6, 0):x1 + 7])

# ---------------- helpers ----------------
def dclass(g):
    for d in doms:
        if int(d["start_aa"]) <= g <= int(d["end_aa"]): return d
    return None

def plddt_strip(ax, y0, h, vals):
    """vals: array of per-residue pLDDT; AF colour bands as a heat strip + line"""
    cols = ["#FF7D45", "#FFDB13", "#65CBF3", "#0053D6"]
    from matplotlib.colors import ListedColormap, BoundaryNorm
    cm = ListedColormap(cols); nm = BoundaryNorm([0, 50, 70, 90, 100.01], 4)
    ax.imshow(vals[None, :], extent=(1, len(vals) + 1, y0, y0 + h * 0.35), aspect="auto", cmap=cm, norm=nm,
              interpolation="nearest", zorder=2)
    # 25-aa running mean line
    k = 25; sm = np.convolve(vals, np.ones(k) / k, mode="same")
    ax.plot(np.arange(1, len(vals) + 1), y0 + h * 0.4 + sm / 100 * h * 0.6, color="#333333", lw=0.45, zorder=3)
    ax.plot([1, len(vals)], [y0 + h * 0.4 + 0.5 * h * 0.6] * 2, color="#999999", lw=0.3, ls=":", zorder=1)

def bar(ax, y, H, n, doms_, tms_, x0=1):
    ax.add_patch(Rectangle((x0, y), n, H, fc="#E6E6E6", ec="#555555", lw=0.5, zorder=1))
    for d in doms_:
        a, b = int(d["start_aa"]), int(d["end_aa"])
        if a > n: continue
        ax.add_patch(Rectangle((a, y), b - a + 1, H, fc=COL[d["class"]], ec="k", lw=0.3,
                               alpha=0.45 if d["weak"] == "1" else 1, zorder=2))
    for t in tms_:
        a, b = int(t["start_aa"]), int(t["end_aa"])
        if a > n: continue
        ax.add_patch(Rectangle((a, y - 0.05 * H), max(b - a, 1), H * 1.1, fc="#111111", ec="#111111", lw=0.3, zorder=4))

# ---------------- figure ----------------
W = 7.2
fig = plt.figure(figsize=(W, 9.3))
gs = GridSpec(2, 1, figure=fig, height_ratios=[2.5, 8.3], hspace=0.06, left=0.075, right=0.985, top=0.965, bottom=0.125)
fig.text(0.02, 0.985, "susan2_1125_C g00802: AlphaFold3 segment models, reference vs DEL_64", fontsize=9.5, fontweight="bold", va="center")

# top: linear ref bar with pLDDT track and segment boundaries
ax = fig.add_subplot(gs[0]); ax.set_xlim(-250 - 1100, N + 250); ax.set_ylim(-1.7, 1.7); ax.axis("off")
H = 0.5
bar(ax, 0.6, H, N, doms, tms)
for r in reps[:0]: pass
rep_span = (5656, 7590)
ax.add_patch(Rectangle((rep_span[0], 0.6), rep_span[1] - rep_span[0], H, fc="#F2F2F2", ec="#666666", hatch="////", lw=0.3, zorder=2))
ax.text(-200, 0.85, "reference\n15,478 aa", ha="right", va="center", fontsize=7, fontweight="bold")
# domain labels (staggered above)
lab = {"SpoT-like HD": (600, 1.62), "LspA-like signal peptidase II": (2700, 1.62), "TPR": (3787, 1.38), "HD-GYP 1": (5000, 1.62),
       "sigma70-like (weak)": (8300, 1.62), "PHP": (9800, 1.38), "HD-GYP 2": (11300, 1.62), "TrmB-like MTase": (13500, 1.62), "Radical SAM": (15000, 1.38)}
for d in doms:
    a, b = int(d["start_aa"]), int(d["end_aa"]); x, y = lab[d["label"]]
    nm = d["label"].replace("LspA-like signal peptidase II", "LspA-like SPase II")
    ax.plot([(a + b) / 2, x], [1.1, y - 0.1], color="#777777", lw=0.35, zorder=1)
    ax.text(x, y, f"{nm}\n({a}-{b})", ha="center", va="bottom", fontsize=5.3, color="#555555" if d["weak"] == "1" else "k", linespacing=0.95)
# segment boundaries and pLDDT track
allv = np.zeros(N)
for s in segs:
    if s["allele"] != "ref": continue
    for r in byseg[s["seg"]]: allv[int(r["aa_in_allele_numbering"]) - 1] = float(r["plddt"])
plddt_strip(ax, -0.15, 0.7, allv)
ax.text(-200, 0.12, "pLDDT", ha="right", va="center", fontsize=6)
for s in segs:
    if s["allele"] != "ref": continue
    a, b = int(s["aa_start"]), int(s["aa_end"])
    ax.plot([a, a], [-0.2, 1.15], color="#444444", lw=0.35, ls="--", zorder=5)
    ax.text((a + b) / 2, -0.28, s["seg"], ha="center", va="top", fontsize=5.8, fontweight="bold",
            color="k" if s["retained_in_alt"] != "no" else "#888888")
ax.plot([N, N], [-0.2, 1.15], color="#444444", lw=0.35, ls="--")
# DEL_64 removal bracket + fade
x0 = 4141
ax.add_patch(Rectangle((x0, -0.2), N - x0, 1.35, fc="white", alpha=0.0, ec="none"))
ax.plot([x0, x0, N, N], [-0.62, -0.7, -0.7, -0.62], color="k", lw=0.8)
ax.text((x0 + N) / 2, -0.76, "removed by DEL_64: aa 4,141-15,205 deleted (33,194 bp), then 273 aa out of frame (15,206-15,478)",
        ha="center", va="top", fontsize=5.8)
ax.plot([1, 1, x0 - 1, x0 - 1], [-0.62, -0.7, -0.7, -0.62], color="#555555", lw=0.8)
ax.text(x0 / 2, -0.76, "retained aa 1-4,140", ha="center", va="top", fontsize=5.8, color="#333333")
# pLDDT legend + TM
ax.text(N + 200, 0.12, "", fontsize=5)
ax.text(-1300, -1.45, "pLDDT track: AF colour bands (<50 orange, 50-70 yellow, 70-90 light blue, >90 dark blue), "
        "line = 25-aa running mean (dotted = 50).\nBlack ticks = TM helices (tmhmm); hatched = internal repeat modules.", fontsize=5.3, color="#333333", va="center", linespacing=1.3)

# middle: segment grid (3 rows x 5 cols)
gm = gs[1].subgridspec(4, 5, height_ratios=[1, 1, 1, 1.28], hspace=0.55, wspace=0.10)
order = [s["seg"] for s in segs if s["allele"] == "ref"]
def panel(axp, name, seg, title, sub, removed=False, kept_note=None):
    axp.axis("off")
    im = mpimg.imread(f"{REN}/{name}.png")
    axp.imshow(im, alpha=0.30 if removed else 1.0, aspect="equal")
    axp.set_title(title, fontsize=5.8, fontweight="bold", pad=1.5, loc="left", color="#777777" if removed else "k")
    axp.text(0.0, -0.02, sub, transform=axp.transAxes, fontsize=5.3, va="top", ha="left", linespacing=0.98,
             color="#777777" if removed else "k")
    if removed:
        axp.text(0.5, 0.5, "removed\nby DEL_64", transform=axp.transAxes, ha="center", va="center", fontsize=6.0,
                 color="#B00000", fontweight="bold", alpha=0.85)
        for sp in axp.spines.values(): sp.set_visible(False)
def seg_domains(seg):
    s = seginfo[seg]; a, b = int(s["aa_start"]), int(s["aa_end"]); out = []
    for d in doms:
        da, db = int(d["start_aa"]), int(d["end_aa"])
        if da <= b and db >= a:
            v = [float(r["plddt"]) for r in byseg[seg] if da <= int(r["aa_in_allele_numbering"]) <= db]
            out.append(f"{d['label'].replace('LspA-like signal peptidase II','LspA-like')} {np.mean(v):.0f}")
    ntm = sum(1 for t in tms if int(t["start_aa"]) >= a and int(t["end_aa"]) <= b)
    if ntm: out.append(f"{ntm} TM")
    txt = ("domain pLDDT: " + "; ".join(out)) if any("TM" not in o for o in out) else ("no annotated domain; " + out[0] if out else "no annotated domain")
    return textwrap.fill(txt, 30)
for i, sg in enumerate(order):
    r, c = divmod(i, 5)
    axp = fig.add_subplot(gm[r, c]); s = seginfo[sg]
    removed = s["retained_in_alt"] == "no"
    tt = f"{sg} aa {int(s['aa_start']):,}-{int(s['aa_end']):,},\npLDDT {float(s['mean_plddt']):.0f}"
    sub = seg_domains(sg)
    if sg == "S04": sub += "\n(alt keeps aa 3,501-4,140)"
    panel(axp, sg, sg, tt, sub, removed)
    if not removed and sg != "S04":
        pass
# legend panel in the two spare cells of row 3
axl = fig.add_subplot(gm[2, 3:5]); axl.axis("off")
items = [("membrane enzyme", COL["membrane"]), ("regulatory (HD, HD-GYP)", COL["regulatory"]), ("enzyme", COL["enzyme"]),
         ("TPR", COL["tpr"]), ("TM helix", COL["tm"]), ("unassigned", COL["none"]), ("frameshift tail (alt)", COL["fs_tail"])]
for k, (t, c) in enumerate(items):
    y = 0.95 - (k % 4) * 0.13; xo = 0.0 if k < 4 else 0.5
    axl.add_patch(Rectangle((0.02 + xo, y - 0.04), 0.06, 0.09, fc=c, ec="k", lw=0.3, transform=axl.transAxes))
    axl.text(0.11 + xo, y, t, transform=axl.transAxes, fontsize=6, va="center")
axl.text(0.02, 0.02, "Structures: cartoon coloured by domain class;\nnothing trimmed (all residues drawn, incl. pLDDT < 50);\nper-segment views, scales differ.",
         transform=axl.transAxes, fontsize=5.3, va="bottom", color="#333333")

# bottom: DEL_64 bar + retained structures
axb = fig.add_subplot(gm[3, :]); axb.axis("off"); axb.set_xlim(0, 1); axb.set_ylim(0, 1)
axb.text(0.0, 1.0, "DEL_64 protein, 4,151 aa (retained segments; segment models, not a joint model)", fontsize=7, fontweight="bold", va="top",
         transform=axb.transAxes)
inset = axb.inset_axes([0.07, 0.70, 0.90, 0.11]); inset.set_xlim(-60, ND + 60); inset.set_ylim(-0.1, 1.2); inset.axis("off")
bar(inset, 0.5, 0.5, 4140, doms, tms)
inset.add_patch(Rectangle((4141, 0.5), 10, 0.5, fc=FS, ec=FS, zorder=5))
inset.plot([4146], [0.75], marker="8", ms=5, color=FS, zorder=6)
inset.text(4140, 1.1, "frameshift tail (11 aa) + stop", ha="right", va="bottom", fontsize=5.5, color=FS)
axb.text(0.065, 0.755, "after\nDEL_64", ha="right", va="center", fontsize=6.5, fontweight="bold", transform=axb.transAxes)
a01 = np.array([float(r["plddt"]) for r in byseg["A01"]])
for sg, (a, b) in {"S01": (1, 1250), "S02": (1251, 2250), "S03": (2251, 3500), "S04": (3501, 4140), "A01": (3400, 4151)}.items():
    pass
thumbs = [("S01", "S01", "S01 aa 1-1,250", seginfo["S01"]), ("S02", "S02", "S02 aa 1,251-2,250", seginfo["S02"]),
          ("S03", "S03", "S03 aa 2,251-3,500", seginfo["S03"]), ("S04kept", "S04", "S04 aa 3,501-4,140", seginfo["S04"]),
          ("A01", "A01", "A01 aa 3,400-4,151 (alt C-terminus)", seginfo["A01"])]
for k, (name, sg, t, s) in enumerate(thumbs):
    axt = axb.inset_axes([0.005 + k * 0.2, 0.0, 0.19, 0.46]); axt.axis("off")
    axt.imshow(mpimg.imread(f"{REN}/{name}.png"), aspect="equal")
    if name == "S04kept":
        v = np.mean([float(r["plddt"]) for r in byseg["S04"] if 3501 <= int(r["aa_in_allele_numbering"]) <= 4140])
        pl = f"pLDDT {v:.0f}"; sub = "TPR (3542-4032) " + f"{tpr['TPR in S04 (ref)']['mean_plddt']}"
    elif name == "A01":
        pl = f"pLDDT {float(s['mean_plddt']):.0f}"
        sub = f"TPR {tpr['TPR in A01 (alt numbering)']['mean_plddt']}; tail {tpr['frameshift tail (A01)']['mean_plddt']} (orange)"
    else:
        pl = f"pLDDT {float(s['mean_plddt']):.0f}"; sub = seg_domains(sg)
    axt.set_title(f"{t.split(' (')[0]},\n{pl}" if name != "A01" else f"A01 aa 3,400-4,151,\n{pl}", fontsize=5.4, fontweight="bold", pad=1.5, loc="left")
    axt.text(0.0, -0.01, sub, transform=axt.transAxes, fontsize=5.1, va="top", ha="left")
axb.text(0.0, -0.01, "", transform=axb.transAxes)

fig.text(0.02, 0.080,
         textwrap.fill("Segments were folded separately with AlphaFold3 (monomer, no membrane; the 15,478-aa chain cannot be folded as one chain); the inter-segment arrangement is unknown. "
         "Segment pLDDT 44-74 and pTM 0.26-0.59: segments are multi-domain or partly disordered, so judge folds per domain (domain pLDDT under each panel). "
         "Faded panels (S05-S13, and S04 beyond aa 4,140) are removed by DEL_64. TPR: 100-aa windows superpose between S04 and A01 within 0.3-1.5 A in 3 of 5 windows, "
         "but the whole-TPR fit is 16 A (see report). DEL_64 CREDIBLE, 2 molecules.", 150),
         fontsize=5.6, va="top", linespacing=1.25, color="#222222")
os.makedirs(OUT, exist_ok=True)
fig.savefig(OUT + "/omnitrophota_g00802_af3.pdf"); fig.savefig(OUT + "/omnitrophota_g00802_af3.png", dpi=300)
shutil.copy(OUT + "/omnitrophota_g00802_af3.pdf", REPO_COPY + "/")
shutil.copy(OUT + "/omnitrophota_g00802_af3.png", REPO_COPY + "/") if os.path.getsize(OUT + "/omnitrophota_g00802_af3.png") < 5e6 else None
print("figure:", OUT + "/omnitrophota_g00802_af3.png")
