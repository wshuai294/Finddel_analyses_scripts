"""Synteny of the empty site and the five element alleles (the last one, the 15.6 kb element alone, known from reads only) at tRNA-Glu(TTC) of Sacchari_3, with the copies of the tRNA 3' end at every unit end
(shuai 2026-11-10). Panel a: one track per allele on one scale, the site tRNA at x = 0 and the element to the right (drawn as the
reverse complement of Sacchari_3, so the tRNA reads 5' -> 3' from left to right); ribbons = nucleotide blocks between consecutive
tracks (blastn; cut at the element ends, host flank ribbons blue-grey, insertion ribbons grey), dashed outlines = gene pairs homologous at protein level only; triangles = copies of the tRNA 3' terminus.
Panel b: the junctions at base level, every unit end aligned on the tRNA's 3' end. A gene of a lower track that a >= 95 % nucleotide
block joins to the track above is not labelled again. Reads only the three source data CSVs written by bench/cpr_trna_glu_synteny.py.
usage: python bench/plot_cpr_trna_glu_synteny.py   (env sv_bench)"""
import collections, csv, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Patch
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cpr_gene_map_common import load, cat, label, spread, LSR, HYP, HOST, OTHER, CLASSES

FIG = "/groups/banfield/projects/multienv/findel/bench/figures/cpr_trna_glu_synteny"; SRC = f"{FIG}/cpr_trna_glu_synteny_source_data.csv"
R, MERGED = load(SRC); ORDER = list(dict.fromkeys(r["allele"] for r in R))
# Exact names of the conjugation genes of module A (shuai 2026-11-17: "we need the exact gene name"), keyed by the representative
# ORF(s) of the source data (column rep); evidence = CONJScan profile (bit score) ; Pfam 36 family (--cut_ga), from
# /groups/banfield/projects/multienv/findel/cpr_t4ss_lsr/2026-11-11/{conjscan,pfam_t4ss}.domtbl, contig RES_RHZ_22_06_09_W1_R3_MG_PACBIO_583_C
# (= Sacchari_3) genes 61-68 and 89; PrgI and CHAP from the Pfam names of the source data. VirB4 is two ORFs overlapping by 4 bp
# in all four assemblies that carry module A (profile positions 85-249 and 283-808 of 943), so both are drawn and named.
GENE = {"E001_11": ("VirB2 / TrbC pilin", "CONJScan T_virB2 (27.4); Pfam TrbC, T4SS_pilin"), "E001_12": ("VirB6", "CONJScan T_virB6 (33.2); Pfam T4SS_pilin"),
        "E001_13": ("PrgI", "Pfam PrgI"), "E001_14;E001_15;E001_16": ("VirB4, N-terminal ORF", "CONJScan FATA_trsD (34.7), virb4 (20.1); Pfam TraC_F_IV"),
        "E001_17;E001_18": ("VirB4 ATPase", "CONJScan virb4 (333.4); Pfam P-loop_TraG, AAA_10"), "E001_19": ("CHAP hydrolase (TrsG-like)", "CONJScan FATA_trsG (49.9), FATA_prgK (28.7); Pfam CHAP"),
        "E001_20": ("T4CP (VirD4 / TraD)", "CONJScan t4cp2 (36.6), t4cp1 (22.1); Pfam TrwB_AAD_bind, TraG-D_C"),
        "E001_21": ("CHAP C51 (PrgK-like)", "CONJScan FATA_prgK (38.1), FATA_trsG (31.7); Pfam CHAP"), "E001_43": ("MOBC relaxase", "CONJScan MOBC (23.5); Pfam Replic_Relax")}
GN = []
for r in R:
    if r["feature"] == "CDS" and r["rep"] in GENE:
        r["_label"] = GENE[r["rep"]][0]; GN.append(dict(allele=r["allele"], locus=r["locus"], start=r["start"], end=r["end"], strand=r["strand"], rep=r["rep"], gene_name=GENE[r["rep"]][0], evidence=GENE[r["rep"]][1]))
with open(f"{FIG}/cpr_trna_glu_synteny_conjugation_genes.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(GN[0])); w.writeheader(); w.writerows(GN)
LK = list(csv.DictReader(open(f"{FIG}/cpr_trna_glu_synteny_links.csv"))); AT = list(csv.DictReader(open(f"{FIG}/cpr_trna_glu_synteny_att_copies.csv")))
for l in LK:
    for k in ("upper_start", "upper_end", "lower_start", "lower_end"): l[k] = int(l[k])
    l["identity"] = float(l["identity"])
C5 = "#999933"; C3 = "#117733"                       # the tRNA's 5' half / its 3' half and every copy of the 3' terminus (Tol)
# The units are named module A, B, C, D in the order of their first appearance, top to bottom (shuai 2026-11-10: "按照出现的顺序编码");
# NOTE the former module A / module B of the other figures and reports are module B / module C here.
# The source data keeps the former names (this dict is the key between the two).
# The 1.2 kb segment that the empty site keeps gets no name and no band (shuai 2026-11-10: "empty 不用给名字"): it is drawn as host;
# the TCACCA copy at its outer end stays marked.
MOD = {"Cu-ICE core": "A", "module A": "B", "module B": "C", "15.6 kb element": "D"}; HOSTSEG = "1.2 kb segment"
def mod(n): return f"module {MOD[n]}" if n in MOD else "host" if n == HOSTSEG else n
SEGC = {"Cu-ICE core": "#FBE3D0", "module A": "#D6ECF7", "module B": "#DDF0D0", "15.6 kb element": "#F3E0F0", "1.2 kb segment": "#E6E6E6"}
HOSTRIB = "#BFD3E6"                                  # ribbons of the host flanks (all 100 % identical), apart from the insertion ribbons
NTBIN = [(99.0, "#8A8A8A", ">= 99 %"), (90.0, "#B5B5B5", "90-99 %"), (0.0, "#DCDCDC", "< 90 %")]
T = {}
for a in ORDER:
    rows = [r for r in R if r["allele"] == a]; x0 = rows[0]
    T[a] = dict(rows=rows, name=x0["name"], es=x0["el_start"], ee=x0["el_end"], anchor=x0["el_end"] + 1, W=x0["window_bp"], segs=x0["segments"])
def X(a, p): return (T[a]["anchor"] - p) / 1000.0     # kb from the tRNA's 3' end, the element to the right

xmin = min(X(a, T[a]["W"]) for a in ORDER); xmax = max(X(a, 1) for a in ORDER); n = len(ORDER)
Wmm = 183; Lmm = 5; TH = 36.0; U = 1 / TH; AX = 8.0 * U; GH = 2.6 * U; BH = 4.0 * U
uj = []                                               # panel b rows: the unique junctions (unit end | what follows), in the order of first appearance
for a in ORDER:
    rr = [r for r in AT if r["allele"] == a]
    for i, r in enumerate(rr):
        nxt = rr[i + 1]["unit"] if i + 1 < len(rr) else "host"; key = (r["unit"], nxt, r["seq"][-30:], r["following"])
        m = next((u for u in uj if u["key"] == key), None)
        if m: m["alleles"].append(a)
        else: uj.append(dict(key=key, unit=r["unit"], nxt=nxt, seq=r["seq"], fol=r["following"], exact=int(r["exact_suffix"]), id10=int(r["identical_last10"]), alleles=[a]))
uj.sort(key=lambda u: u["unit"] != "tRNA-Glu(TTC)")   # the three tRNA junctions first
ROWmm = 3.3; Bmm = 10 + ROWmm * (len(uj) + 1); LEGmm = 19; TOPmm = 3; GAPmm = 9; Hmm = TOPmm + TH * n + GAPmm + Bmm + LEGmm
fig = plt.figure(figsize=(Wmm / 25.4, Hmm / 25.4))
ax = fig.add_axes([Lmm / Wmm, (LEGmm + Bmm + GAPmm) / Hmm, (Wmm - 2 * Lmm) / Wmm, TH * n / Hmm])
ax.set_xlim(xmin - 0.3, xmax + 0.3); ax.set_ylim(0, n); ax.set_yticks([]); [ax.spines[s].set_visible(False) for s in ("left", "right", "top")]
ax.set_xlabel("kb from the 3' end of tRNA-Glu(TTC) (element to the right; host flanks 6 kb)", fontsize=6.5); ax.tick_params(axis="x", labelsize=6)
MMKB = (Wmm - 2 * Lmm) / (xmax - xmin + 0.6); ROT = 60; FS = 4.2; GAP = 2.05 / MMKB
Y = {a: n - 1 - i + AX for i, a in enumerate(ORDER)}

# ribbons between consecutive tracks
nsum = collections.OrderedDict(); npro = collections.Counter()
for l in LK:
    u, d = l["upper"], l["lower"]; yu, yd = Y[u] - BH, Y[d] + BH
    pts = [(X(u, l["upper_start"]), yu), (X(u, l["upper_end"]), yu), (X(d, l["lower_end"]), yd), (X(d, l["lower_start"]), yd)]
    if l["kind"] == "nucleotide":
        # one block runs through the host flank, the tRNA and the element: cut it at the element ends of both tracks, so that the host
        # ribbons and the insertion ribbons are separate shapes (shuai 2026-11-10); a piece is host only when it is host in BOTH tracks
        us, ue, ls, le = l["upper_start"], l["upper_end"], l["lower_start"], l["lower_end"]
        def lo2up(q): return us + (q - ls) * (ue - us) / (le - ls)
        cuts = sorted({us, ue} | {c for c in (T[u]["es"] - 0.5, T[u]["ee"] + 0.5) if us < c < ue} | {lo2up(c) for c in (T[d]["es"] - 0.5, T[d]["ee"] + 0.5) if us < lo2up(c) < ue})
        for c0, c1 in zip(cuts, cuts[1:]):
            d0, d1 = (ls + (c - us) * (le - ls) / (ue - us) for c in (c0, c1)); mu, md = (c0 + c1) / 2, (d0 + d1) / 2
            host = not (T[u]["es"] <= mu <= T[u]["ee"]) and not (T[d]["es"] <= md <= T[d]["ee"])
            col = HOSTRIB if host else next(c for t, c, _ in NTBIN if l["identity"] >= t)
            ax.add_patch(Polygon([(X(u, c0), yu), (X(u, c1), yu), (X(d, d1), yd), (X(d, d0), yd)], closed=True, fc=col, ec="white", lw=0.6, alpha=0.6 if host else 0.45, zorder=0.5))
        nsum.setdefault((u, d), []).append((int(l["length"]), l["identity"]))
    else:
        ax.add_patch(Polygon(pts, closed=True, fc="none", ec="#555555", lw=0.4, ls=(0, (3, 2)), zorder=0.6))
        f_ = 0.30 + 0.08 * npro[u]; npro[u] += 1          # the identity beside the outline, below the lower track's title, successive pairs one step lower
        xt = min((1 - f_) * p0[0] + f_ * p1[0] for p0, p1 in ((pts[0], pts[3]), (pts[1], pts[2]))) - 0.25    # left of the outline, over the host ribbon
        ax.text(xt, yu + f_ * (yd - yu), f"{label(next(r for r in R if r['locus'] == l['upper_locus'])) or 'ORF'}: {l['identity']:.0f} % aa", fontsize=4, color="#333333", ha="right", va="center", zorder=8,
                bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.8))

def inherited(a, r):
    """A gene of a lower track that a >= 95 % nucleotide block joins to the track above: labelled there."""
    mid = (r["start"] + r["end"]) / 2
    return any(l["lower"] == a and l["kind"] == "nucleotide" and l["identity"] >= 95 and min(l["lower_start"], l["lower_end"]) <= mid <= max(l["lower_start"], l["lower_end"]) for l in LK)

summary = []
for i, a in enumerate(ORDER):
    t = T[a]; y = Y[a]
    if i: ax.axhline(n - i, color="#BBBBBB", lw=0.3, ls=(0, (2, 3)), zorder=0.2)
    a0, a1 = sorted((X(a, 1), X(a, t["W"]))); ax.plot([a0, a1], [y, y], color="black", lw=0.5, zorder=1)
    for s in t["segs"].split(";"):
        nme, se = s.rsplit(":", 1)
        if nme == HOSTSEG: continue
        s0, s1 = sorted((X(a, int(se.split("-")[0]) - 0.5), X(a, int(se.split("-")[1]) + 0.5)))
        ax.add_patch(Rectangle((s0, y - BH), s1 - s0, 2 * BH, fc=SEGC.get(nme, "#FFF1C9"), ec="none", zorder=0.8))
        ax.text((s0 + s1) / 2, y - BH + 0.1 * U, mod(nme) if s1 - s0 > 3 else MOD.get(nme, nme), ha="center", va="bottom", fontsize=4.3, color="#555555", zorder=6)
    for xx in (X(a, t["es"] - 0.5), X(a, t["ee"] + 0.5)): ax.plot([xx, xx], [y - BH, y + BH], color="#D55E00", lw=0.7, zorder=2)
    us = [(sg.rsplit(":", 1)[0], [int(v) for v in sg.rsplit(":", 1)[1].split("-")]) for sg in t["segs"].split(";") if not sg.startswith(HOSTSEG)][::-1]      # from the tRNA outwards
    ttl = "module " + " + ".join(MOD[u] for u, _ in us) + f"  ({sum(b - a + 1 for _, (a, b) in us) / 1000:.1f} kb)" if us else t["name"]
    tt = ax.text(xmin - 0.2, n - i - 1.0 * U, ttl, ha="left", va="top", fontsize=6.5, fontweight="bold")
    if us: ax.annotate("  formerly: " + t["name"], xy=(1, 0), xycoords=tt, ha="left", va="bottom", fontsize=5, color="#666666")
    labs = []; nl = collections.Counter()
    for r in t["rows"]:
        x0, x1 = sorted((X(a, r["start"] - 0.5), X(a, r["end"] + 0.5))); fwd = r["strand"] == "-"; mid = (x0 + x1) / 2
        if r["feature"] == "CDS":
            nme, c = cat(r); nl[nme] += 1; hl = min(0.22, x1 - x0)
            pts = [(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if fwd else [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)]
            ax.add_patch(Polygon(pts, closed=True, fc=c, ec="black", lw=0.35, zorder=3)); lb = label(r)
            if lb and (nme == LSR[0] or not inherited(a, r)): labs.append((mid, lb, "#D55E00" if nme == LSR[0] else "#444444" if nme == HOST[0] else "black", nme == LSR[0]))
        elif r["feature"] == "LOOT":
            ax.add_patch(Rectangle((x0, y - 3.4 * U), x1 - x0, 6.8 * U, fc="#882255", ec="black", lw=0.4, zorder=4)); labs.append((mid, "LOOT RNA", "#882255", False)); nl["LOOT"] += 1
        else:                                             # the site tRNA: reads 5' -> 3' from left to right, its 3' end at x = 0
            ax.add_patch(Rectangle((min(x0, mid - 0.04), y - 3.4 * U), max(x1 - x0, 0.08), 6.8 * U, fc="black", ec="none", zorder=5))
            ax.text(x0 - 0.12, y - BH - 0.5 * U, "5'", ha="right", va="top", fontsize=5, color=C5, fontweight="bold", zorder=9)
            ax.text(x1 + 0.12, y - BH - 0.5 * U, "3'", ha="left", va="top", fontsize=5, color=C3, fontweight="bold", zorder=9)
            labs.append((mid, r["annotation"] + " = site", "black", True)); nl["tRNA"] += 1
    for r in AT:                                          # copies of the tRNA 3' terminus at the unit ends
        if r["allele"] != a or r["unit"].startswith("tRNA"): continue
        xc = X(a, int(r["copy_end"]) - 0.5); nl["3' end copies"] += 1
        ax.plot([xc], [y - BH - 1.0 * U], marker="^", ms=3.2, mfc=C3, mec="black", mew=0.25, zorder=9, clip_on=False)
        ax.plot([xc, xc], [y - BH, y + BH], color=C3, lw=0.6, zorder=4.5)
        ax.text(xc, y - BH - 1.9 * U, f"{r['identical_last10']}/10", ha="center", va="top", fontsize=3.8, color=C3, zorder=9,
                bbox=dict(fc="white", ec="none", pad=0.3, alpha=0.75))
    labs.sort(); top = y + BH
    for (mid, lb, col, bold), xl in zip(labs, spread([l[0] for l in labs], GAP)):
        ax.plot([mid, mid, xl, xl], [y + GH + 0.2 * U, top - 0.6 * U, top + 1.2 * U, top + 1.6 * U], color="#888888", lw=0.25, zorder=7)
        ax.text(xl - 0.25 / MMKB, top + 1.8 * U, lb, rotation=ROT, ha="left", va="bottom", rotation_mode="anchor", fontsize=FS, color=col, fontweight="bold" if bold else "normal", zorder=8)
    summary.append((a, t["name"], dict(nl)))
ax.text(-0.012, 1.0, "a", transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="top")

# panel b: the junctions at base level (mm coordinates), every unit end aligned on the tRNA's 3' end
bx = fig.add_axes([Lmm / Wmm, LEGmm / Hmm, (Wmm - 2 * Lmm) / Wmm, Bmm / Hmm]); bx.set_xlim(0, Wmm - 2 * Lmm); bx.set_ylim(0, Bmm); bx.axis("off")
CW = 1.03; MF = dict(family="DejaVu Sans Mono", fontsize=4.8, va="center", ha="center"); XJ = 50 + 75 * CW   # x of the junction (after the tRNA's last base)
trna = next(r["seq"] for r in AT if r["unit"].startswith("tRNA")); half = len(trna) // 2
bx.text(-2.2, Bmm, "b", fontsize=9, fontweight="bold", ha="right", va="top")
bx.text(0, Bmm - 1.5, "Every module ends with a copy of the tRNA's 3' terminus (read in the tRNA's orientation, 5' to 3', then on into the element)", fontsize=6, fontweight="bold", va="center")
y0 = Bmm - 8.0
bx.text(0, y0, "tRNA-Glu(TTC), 75 nt", fontsize=5.5, va="center", fontweight="bold")
for k, ch in enumerate(trna): bx.text(XJ - (len(trna) - k - 0.5) * CW, y0, ch, color=C5 if k < half else C3, fontweight="bold", **MF)
bx.text(XJ - len(trna) * CW - 0.8, y0, "5'", fontsize=5.5, ha="right", va="center", color=C5, fontweight="bold"); bx.text(XJ + 0.8, y0, "3'", fontsize=5.5, ha="left", va="center", color=C3, fontweight="bold")
for lo, hi, col, txt in ((0, half, C5, f"5' half (nt 1-{half}): no copy in any module"), (half, len(trna), C3, f"3' half (nt {half + 1}-{len(trna)})")):
    xa, xb = XJ - (len(trna) - lo) * CW + 0.15, XJ - (len(trna) - hi) * CW - 0.15
    bx.plot([xa, xb], [y0 + 1.7, y0 + 1.7], color=col, lw=1.0, solid_capstyle="butt"); bx.text((xa + xb) / 2, y0 + 3.0, txt, fontsize=5, color=col, ha="center", va="center")
bx.plot([XJ, XJ], [y0 - ROWmm * len(uj) - 1.2, y0 - 1.6], color="#D55E00", lw=0.6)
bx.text(XJ + 0.6 + 5 * CW, y0 + 3.0, "next 10 nt", fontsize=4.5, color="#777777", va="center", ha="center")
for k, u in enumerate(uj):
    yy = y0 - 3.0 - ROWmm * (k + 0.5) + 1.0
    bx.text(0, yy, f"{mod(u['unit']).replace('tRNA-Glu(TTC)', 'tRNA')} | {mod(u['nxt'])}" if u["unit"] != HOSTSEG else "host, 1.2 kb from the tRNA | host", fontsize=5.2, va="center"); bx.text(34, yy, ", ".join(u["alleles"]).replace("GLU_empty", "empty").replace("E004_noB", "15.6 kb alone"), fontsize=4.5, va="center", color="#666666")
    s30 = u["seq"][-30:]
    for j, ch in enumerate(s30):
        same = ch == trna[len(trna) - 30 + j]
        bx.text(XJ - (30 - j - 0.5) * CW, yy, ch, color=C3 if same else "#9A9A9A", fontweight="bold" if same else "normal", **MF)
    if u["exact"] < len(trna): bx.add_patch(Rectangle((XJ - u["exact"] * CW, yy - 1.45), u["exact"] * CW, 2.9, fc="#CFE8D5", ec="none", zorder=0))
    for j, ch in enumerate(u["fol"].lower()): bx.text(XJ + (j + 0.5) * CW + 0.6, yy, ch, color="#777777", **MF)
    bx.text(XJ + 10 * CW + 3, yy, "the tRNA itself" if u["exact"] == len(trna) else f"{u['exact']} nt exact, {u['id10']} of the last 10", fontsize=4.8, va="center", color="#333333")

h = [Patch(fc=LSR[1], ec="black", lw=0.35, label=LSR[0])] + [Patch(fc=c, ec="black", lw=0.35, label=nme) for nme, c in CLASSES] + \
    [Patch(fc=OTHER[1], ec="black", lw=0.35, label=OTHER[0]), Patch(fc=HYP[1], ec="black", lw=0.35, label="unknown"), Patch(fc=HOST[1], ec="black", lw=0.35, label=HOST[0]),
     Patch(fc="black", label="tRNA-Glu(TTC), the site (5' and 3' marked)"), Patch(fc="#882255", ec="black", lw=0.4, label="LOOT RNA (Rfam RF03000)"),
     Line2D([], [], marker="^", ls="none", ms=3.5, mfc=C3, mec="black", mew=0.25, label="tRNA 3' end copy at a unit end (identities, last 10 nt)")] + \
    [Patch(fc=HOSTRIB, ec="none", alpha=0.6, label="host flank: nucleotide block (100 %)")] + [Patch(fc=c, ec="none", alpha=0.45, label=f"insertion: nucleotide block, {txt}") for _, c, txt in NTBIN] + \
    [Patch(fc="none", ec="#555555", lw=0.4, ls=(0, (3, 2)), label="protein homology only (% aa identity)"),
     Patch(fc="#FFF1C9", ec="#D55E00", lw=0.7, label="modules: A = Cu-ICE core, B / C = former module A / B, D = 15.6 kb element")]
fig.legend(handles=h, fontsize=4.8, loc="lower left", bbox_to_anchor=(Lmm / Wmm, 0.002), frameon=False, ncol=3, handlelength=1.5, columnspacing=1.2, labelspacing=0.35)
for ext in ("pdf", "png"): fig.savefig(f"{FIG}/cpr_trna_glu_synteny.{ext}", dpi=300)
print("figure:", f"{FIG}/cpr_trna_glu_synteny.pdf", "/ .png"); print("source data:", SRC, "+ _links.csv, _att_copies.csv")
for s in summary: print(" ", *s)
for (u, d), v in nsum.items(): print(f"  {u} - {d}: {len(v)} nucleotide blocks, {sum(x[0] for x in v)} bp, identity {min(x[1] for x in v):.1f}-{max(x[1] for x in v):.1f} %")
for l in LK:
    if l["kind"] == "protein": print(f"  protein only: {l['upper_locus']} - {l['lower_locus']} {l['identity']:.1f} % aa")
for u in uj: print(f"  junction {u['unit']} | {u['nxt']} ({', '.join(u['alleles'])}): ...{u['seq'][-30:]} | {u['fol'].lower()}  exact {u['exact']} nt, {u['id10']}/10")
