"""Phage-satellite screen, step 7 figure: gene maps of the satellite candidates (plan 2026-11-09), one panel per
candidate cluster (the representative record), genes as arrows coloured by the marker category of
call_satellites.py (integrase, core markers, regulators, virion, conjugation, defense, other, hypothetical), the
satellite module as a shaded band, the bakta product (or the Pfam name) as the label, the host name in italics.

Layout (2026-11-09 rewrite): gene labels are horizontal and stacked into as many rows as a panel needs, each row
packed left to right so no two labels touch, with a leader line down to its arrow; every panel is given exactly the
height its own label block, title and axis need, so nothing overlaps anything. Only the informative genes are
labelled (every marker gene, every defense gene, then the longest named genes up to a budget); the unlabelled ones
stay as arrows and, like every arrow, carry their product in the source data CSV beside the PDF (the project rule
for figures): element, protein, start, end, strand, category, product, pfam, labelled.
Reads <root>/calls.tsv, <root>/satellite_candidates.tsv, <root>/elements/proteins.tsv, <root>/hmm/*.domtbl.
usage: python bench/satellite_screen/plot_satellite_maps.py [--root DIR] [--max 40]   (env sv_bench: matplotlib)
"""
import argparse, collections, csv, os, re
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyArrow, Patch

ap = argparse.ArgumentParser()
ap.add_argument("--root", default="/groups/banfield/projects/multienv/findel/satellites/2026-11-09")
ap.add_argument("--fig", default="/home/shuaiw/Finddel/bench/figures/satellite_maps")
ap.add_argument("--max", type=int, default=40)
a = ap.parse_args()
S = a.root
os.makedirs(a.fig, exist_ok=True)

COL = {"integrase": "#D55E00", "core marker": "#009E73", "regulator": "#E69F00", "virion": "#882255",
       "conjugation": "#0072B2", "defense": "#CC79A7", "other": "#FFFFFF", "hypothetical": "#DDDDDD"}
LEG = {"integrase": "integrase", "core marker": "satellite core marker", "regulator": "regulator",
       "virion": "virion (forbidden in a module)", "conjugation": "conjugation", "defense": "defense",
       "other": "other annotated", "hypothetical": "hypothetical / unknown"}
CAT = {"int_tyr": "integrase", "int_ser": "integrase", "regulator": "regulator", "t4ss": "conjugation", "relaxase": "conjugation",
       "terL": "virion", "portal": "virion", "headtail": "virion", "tail": "virion", "holin": "virion"}
CORE = ("alpA", "prirep", "terS", "psu", "ogr_delta", "ash", "sid", "capsid", "ta")
# bakta's origin-only products ("Phage protein", "Pathogenicity island protein"): annotated, but they name no function
GENERIC_RE = re.compile(r"^(\(pseudo\)\s+)?(phage|prophage|bacteriophage|pathogenicity island|cytoplasmic|dna-binding|"
                        r"membrane|lipoprotein|uncharacterized|spore coat)( protein)?$", re.I)
DEF_RE = re.compile(r"restriction|methyltransferase|methylase|CRISPR|\bCas\d|toxin|antitoxin|abortive|Abi", re.I)

# page and panel geometry, inches (183 mm double column; every panel gets the height its own labels need)
FIGW = 183 / 25.4
PAGEH_MAX = 9.6
M_LEFT, M_RIGHT, M_TOP, M_BOT = 0.30, 0.12, 0.34, 0.10
H_TITLE, H_MAP, H_AXIS, H_GAP = 0.30, 0.34, 0.20, 0.16
FS_T1, FS_T2, FS_LAB, FS_TICK, FS_LEG = 6.2, 5.6, 5.2, 5.5, 5.8
ROWH = (FS_LAB + 2.6) / 72.0          # one label row, inches
LAB_PAD = 4.0                          # minimum gap between two labels of a row, points
LAB_BASE = 3.5                         # first label row above the arrows, points
MAXLAB = 22                            # label budget per panel
AXW_PT = (FIGW - M_LEFT - M_RIGHT) * 72.0

_meas = plt.figure(figsize=(1, 1), dpi=72)
_rend = _meas.canvas.get_renderer()


def text_w(s, fs, bold=False, italic=False):
    """width of a string in points (the measuring figure is 72 dpi, so pixels are points)."""
    t = _meas.text(0, 0, s, fontsize=fs, fontweight="bold" if bold else "normal",
                   fontstyle="italic" if italic else "normal")
    w = t.get_window_extent(_rend).width
    t.remove()
    return w


def host_segments(lineage):
    """the host name split into (text, italic) pieces: Latin genus / species italic, GTDB placeholders roman."""
    name = lineage or ""
    for pref in ("s__", "g__", "f__", "o__", "c__", "p__"):
        for p in name.split(";"):
            if p.startswith(pref) and len(p) > 3:
                name = p[3:]
                break
        else:
            continue
        break
    out, toks = [], name.split()
    for i, tok in enumerate(toks):
        lat = (re.fullmatch(r"[A-Z][a-z]{3,}", tok) is not None) if i == 0 else (re.fullmatch(r"[a-z]{3,}", tok) is not None)
        out.append((tok, lat))
    return out or [(name[:40], False)]


def tidy(product):
    p = (product or "").strip()
    if not p or "hypothetical" in p.lower():
        return ""
    if GENERIC_RE.match(p):
        return ""
    p = re.sub(r"^putative\s+", "", p, flags=re.I)
    p = re.sub(r"\s+domain-containing protein$", "", p)
    p = re.sub(r"\s+family protein$", " family", p)
    p = re.sub(r"\s+protein$", "", p)
    return p.strip()


def shorten(s, n):
    return s if len(s) <= n else s[: n - 1].rstrip() + "…"


def gene_rows(call, genes, pf):
    """one dict per gene: category, label text, whether it is labelled."""
    marks = {m.split(":")[0]: m.split(":")[1].split("/") for m in call["marker_genes"].split(";") if m}
    out = []
    for g in genes:
        cats = marks.get(g["protein"], [])
        if any(x in CORE for x in cats):
            cat = "core marker"
        elif cats:
            cat = CAT.get(cats[0], "other")
        elif DEF_RE.search(g["product"] or ""):
            cat = "defense"
        elif not (g["product"] or "").strip() or "hypothetical" in g["product"].lower():
            cat = "hypothetical"
        else:
            cat = "other"
        prod = tidy(g["product"]) or ";".join(sorted(pf[g["protein"]]))
        if cats:
            label = "/".join(cats) + (f" ({shorten(prod, 22)})" if prod else "")
        else:
            label = shorten(prod, 30)
        out.append(dict(g=g, cat=cat, cats=cats, label=label,
                        prio=0 if cats else (1 if cat == "defense" else 2),
                        length=int(g["end"]) - int(g["start"])))
    keep = sorted(out, key=lambda r: (r["prio"], -r["length"]))
    for r in keep[:MAXLAB]:
        r["lab"] = bool(r["label"])
    for r in keep[MAXLAB:]:
        r["lab"] = False
    return out


def pack(rows, L):
    """place every label into the lowest row where it does not touch its neighbours; returns the row count."""
    labs = [r for r in rows if r["lab"]]
    for r in labs:
        r["w"] = text_w(r["label"], FS_LAB, bold=bool(r["cats"]))
        r["x"] = (int(r["g"]["start"]) + int(r["g"]["end"])) / 2 / L * AXW_PT
    labs.sort(key=lambda r: r["x"])
    rows_occ = []
    for r in labs:
        half = r["w"] / 2
        c = min(max(r["x"], half), max(half, AXW_PT - half))
        for ri, occ in enumerate(rows_occ):
            if all(c + half + LAB_PAD <= x0 or c - half - LAB_PAD >= x1 for x0, x1 in occ):
                occ.append((c - half, c + half)); r["row"] = ri; r["c"] = c
                break
        else:
            rows_occ.append([(c - half, c + half)]); r["row"] = len(rows_occ) - 1; r["c"] = c
    return len(rows_occ)


def draw_panel(fig, c, call, rows, nrows, top, L):
    """draw one candidate into the figure, the panel's top edge at `top` inches from the figure top."""
    H = fig.get_figheight()
    y_title = H - top - H_TITLE
    lab_h = nrows * ROWH + LAB_BASE / 72.0
    y_map = y_title - lab_h - H_MAP
    ax = fig.add_axes([M_LEFT / FIGW, (y_map - H_AXIS) / H, (FIGW - M_LEFT - M_RIGHT) / FIGW, (H_MAP + H_AXIS) / H])
    kb = L / 1000.0
    ax.set_xlim(-0.004 * kb, kb * 1.004)
    ax.set_ylim(-0.80, 0.30)
    ax.set_yticks([])
    ax.tick_params(axis="x", labelsize=FS_TICK, length=2, pad=1.5, width=0.5)
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.5)

    if call["module_span"]:
        # the module below the arrows: a shaded band behind its genes and a bracket under the backbone
        ms, me = (int(x) / 1000 for x in call["module_span"].split("-"))
        ax.fill_between([ms, me], -0.24, 0.24, color="#ECEAE2", lw=0, zorder=0)
        ax.plot([ms, ms, me, me], [-0.27, -0.33, -0.33, -0.27], color="0.4", lw=0.7, zorder=1)
        ax.text((ms + me) / 2, -0.38, "satellite module", ha="center", va="top", fontsize=4.8, color="0.3")

    ax.plot([0, kb], [0, 0], color="0.3", lw=0.6, zorder=1, solid_capstyle="butt")
    head = max(kb * 0.004, 0.02)
    for r in rows:
        g = r["g"]
        s, e = int(g["start"]) / 1000, int(g["end"]) / 1000
        w = e - s
        hl = min(head, w * 0.6)
        x0, dx = (s, w) if g["strand"] == "+" else (e, -w)
        ax.add_patch(FancyArrow(x0, 0, dx, 0, width=0.30, head_width=0.30, head_length=hl,
                                length_includes_head=True, fc=COL[r["cat"]], ec="black", lw=0.35, zorder=3))
        if r["lab"]:
            # leader lines first (an invisible copy of the label sets their end), then every label on a white
            # box above all leaders, so a leader from a high row never runs through a lower row's label
            kw = dict(xy=((s + e) / 2, 0.15), xycoords="data", textcoords="offset points",
                      xytext=(r["c"] - r["x"], LAB_BASE + r["row"] * ROWH * 72), ha="center", va="bottom",
                      fontsize=FS_LAB, fontweight="bold" if r["cats"] else "normal", annotation_clip=False)
            ax.annotate(r["label"], color="none", zorder=2,
                        arrowprops=dict(arrowstyle="-", lw=0.3, color="0.6", shrinkA=0, shrinkB=0.3), **kw)
            ax.annotate(r["label"], zorder=5, bbox=dict(fc="white", ec="none", pad=0.25), **kw)
    ax.text(kb * 1.004, -0.80, " kb", ha="left", va="center", fontsize=FS_TICK, color="0.3", clip_on=False)

    # two title lines above the label block
    x = M_LEFT / FIGW
    y1 = (y_title + 0.145) / H
    fig.text(x, y1, c["cluster"], fontsize=FS_T1, fontweight="bold", va="bottom", ha="left")
    dx = text_w(c["cluster"], FS_T1, bold=True) + 5
    l1 = (f"{call['genome_id'] or call['sample']}  {call['sv_id'].split('|')[-1]}  {L / 1000:.1f} kb  "
          f"{call['call'].replace('_', ' ')} ({call['family']}), {call['confidence']} confidence")
    fig.text(x + dx / 72 / FIGW, y1, l1, fontsize=FS_T1, va="bottom", ha="left")

    y2 = (y_title + 0.015) / H
    xp = x
    for tok, ital in host_segments(call["lineage"]):
        fig.text(xp, y2, tok, fontsize=FS_T2, va="bottom", ha="left", color="0.25",
                 fontstyle="italic" if ital else "normal")
        xp += (text_w(tok + " ", FS_T2, italic=ital)) / 72 / FIGW
    ngen = len(c["carriers"].split(";"))
    bits = [f"AF {call['af']}", f"{c['n_records']} record(s) in {ngen} genome(s)"]
    if c.get("att_repeat", "").split("/")[0] not in ("", "0"):
        bits.append(f"att repeat {c['att_repeat'].split('/')[0]} bp")
    if c.get("trna_at_edge"):
        bits.append("tRNA at the edge")
    cr = (c.get("circle_reads") or "").split("/")[0]
    if cr not in ("", "0"):
        bits.append(f"circle-junction reads {c['circle_reads']}")
    if call["satellitefinder"]:
        bits.append(f"SatelliteFinder {call['satellitefinder']}")
    fig.text(xp + 2 / 72 / FIGW, y2, ", ".join(bits), fontsize=FS_T2, va="bottom", ha="left", color="0.25")


def main():
    calls = {r["element"]: r for r in csv.DictReader(open(f"{S}/calls.tsv"), delimiter="\t")}
    cands = list(csv.DictReader(open(f"{S}/satellite_candidates.tsv"), delimiter="\t"))[: a.max]
    prots = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{S}/elements/proteins.tsv"), delimiter="\t"):
        prots[r["element"]].append(r)
    pf = collections.defaultdict(set)
    for p in (f"{S}/hmm/pfam36.domtbl",):
        for line in open(p):
            if line[0] != "#":
                f = line.split()
                if len(f) > 4:
                    pf[f[0]].add(f[3])

    panels, rows_src = [], []
    for c in cands:
        eid = c["representative"]; call = calls[eid]
        L = int(call["size"])
        genes = sorted(prots[eid], key=lambda r: int(r["start"]))
        rows = gene_rows(call, genes, pf)
        nrows = pack(rows, L)
        h = H_TITLE + nrows * ROWH + LAB_BASE / 72.0 + H_MAP + H_AXIS + H_GAP
        panels.append((c, call, rows, nrows, L, h))
        for r in rows:
            g = r["g"]
            rows_src.append((c["cluster"], eid, g["protein"], g["start"], g["end"], g["strand"], r["cat"],
                             "/".join(r["cats"]), g["product"], ";".join(sorted(pf[g["protein"]])),
                             "yes" if r["lab"] else "no"))

    pages, cur, curh = [], [], 0.0
    for p in panels:
        if cur and curh + p[5] > PAGEH_MAX - M_TOP - M_BOT:
            pages.append((cur, curh)); cur, curh = [], 0.0
        cur.append(p); curh += p[5]
    if cur:
        pages.append((cur, curh))

    with PdfPages(f"{a.fig}/satellite_maps.pdf") as pdf:
        for pi, (page, ph) in enumerate(pages):
            H = ph + M_TOP + M_BOT
            fig = plt.figure(figsize=(FIGW, H), dpi=72)
            fig.patch.set_facecolor("white")
            top = M_TOP
            for (c, call, rows, nrows, L, h) in page:
                draw_panel(fig, c, call, rows, nrows, top, L)
                top += h
            fig.legend(handles=[Patch(fc=COL[k], ec="black", lw=0.4, label=LEG[k]) for k in COL],
                       loc="upper left", bbox_to_anchor=(M_LEFT / FIGW, 1 - 0.035 / H), ncol=4,
                       fontsize=FS_LEG, frameon=False, handlelength=1.1, handleheight=0.8,
                       columnspacing=1.2, handletextpad=0.4, labelspacing=0.25)
            pdf.savefig(fig)
            fig.savefig(f"{a.fig}/satellite_maps_p{pi + 1}.png", dpi=300)
            plt.close(fig)

    with open(f"{a.fig}/satellite_maps_source_data.csv", "w") as fh:
        fh.write("cluster,element,protein,start,end,strand,category,markers,product,pfam,labelled\n")
        for r in rows_src:
            fh.write(",".join('"' + str(x).replace('"', "'") + '"' for x in r) + "\n")
    print(f"{len(cands)} panels on {len(pages)} page(s) -> {a.fig}/satellite_maps.pdf"
          f" (+ satellite_maps_p*.png, satellite_maps_source_data.csv, {len(rows_src)} genes)")


if __name__ == "__main__":
    main()
