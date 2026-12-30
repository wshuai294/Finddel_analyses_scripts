#!/usr/bin/env python
"""Gene map of two BPJI01 (Parcubacteria) genomes of one sample whose indels hold the same two blocks, each with a recombinase, in swapped order.
Drawn as panel d of Figure 5 (bench/plot_fig5_lsr_host.py, whose conventions and name placement are copied here): two tracks on one scale, both
in genome orientation, left indel boundaries aligned; two crossing grey bands (the blocks); dashed lines at the indel boundaries; slanted names
over the upper track and, for the lower track's genes outside both blocks and its recombinases, under the lower track. Reads only the CSVs of
bench/bpji01_swapped_lsr_gene_map_data.py. Third track (below): the insertion findel_INS_5 of sp. 1, its first base at the x of the first base of
the lower indel, a grey band to the homologous stretch; the lower track's names inside that stretch move under the insertion's own genes.

usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_bpji01_swapped_lsr_gene_map.py
"""
import csv
import math
import os
import shutil
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cpr_gene_map_common as GMC  # noqa: E402
import paper_fonts as PF  # noqa: E402

D = "/groups/banfield/projects/multienv/findel/bench/figures/bpji01_swapped_lsr_gene_map_2026-12-28"
REPO = f"{HERE}/figures/paper_final_v2/fig5_lsr_host"
NAME = "bpji01_swapped_lsr_gene_map"
PF.use_paper_font()
INK, MUTED, TRNA_C, GREY_LINE = "#222222", "#666666", "#117733", "#777777"
W, LX, GH, ANG, PITCH, RISE, GAP = 183.0, 0.5, 1.3, 45.0, 3.6, 2.2, 13.5
HT = PF.TEXT_PT * 0.3528
SIN, COS = math.sin(math.radians(ANG)), math.cos(math.radians(ANG))
CLS = {GMC.LSR[0]: ("large serine recombinase", GMC.LSR[1]), "other recombinase / transposase / IS": ("other recombinase / IS", GMC.CCOL["other recombinase / transposase / IS"]),
       "conjugation": ("conjugation", GMC.CCOL["conjugation"]), "defense / restriction-modification": ("defense", GMC.CCOL["defense / restriction-modification"]),
       "regulation": ("regulation", GMC.CCOL["regulation"]), "replication / repair / nucleic-acid enzyme": ("replication / repair", GMC.CCOL["replication / repair / nucleic-acid enzyme"]),
       "metal / stress / metabolism (host-benefit cargo)": ("metal / stress", GMC.CCOL["metal / stress / metabolism (host-benefit cargo)"]),
       "other annotated": ("other annotated", GMC.OTHER[1]), "unknown": ("unknown", GMC.HYP[1]), "flanking gene": ("flanking gene", GMC.HOST[1])}


def read(f):
    return list(csv.DictReader(open(f"{D}/{f}.csv")))


tracks = {t["track"]: t for t in read("tracks")}
genes = [g for g in read("genes") if g["drawn"] == "1"]
pieces = read("pieces")
ins_piece = next(p for p in pieces if p["piece"] == "INS")
pieces = [p for p in pieces if p["piece"] != "INS"]
ins_track = tracks.pop("ins")
assert len(pieces) == 2 and all(p["strand"] == "+" for p in pieces)

fig = plt.figure(figsize=(W / 25.4, 120 / 25.4))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(120, 0)
ax.axis("off")
REND = fig.canvas.get_renderer()
MM = 25.4 / fig.dpi


def put(x, y, s, **kw):
    return ax.text(x, y, s, fontsize=PF.TEXT_PT, **kw)


def tsize(s, **kw):
    t = put(0, 0, s, **kw)
    b = t.get_window_extent(REND)
    t.remove()
    return (b.x1 - b.x0) * MM, (b.y1 - b.y0) * MM


# one scale: indel position u (bp from the indel start, left edge of base b = b - 1); the left boundaries of both tracks at XB
drawn = {k: (int(t["draw_start"]) - int(t["indel_start"]), int(t["draw_end"]) - int(t["indel_start"]) + 1) for k, t in tracks.items()}
XO = LX + max(tsize(s)[0] for t in tracks.values() for s in (t["name"], t["sequence"])) + 1.8
LO_BP = min(v[0] for v in drawn.values())
SC = (W - 0.8 - XO) / (max(v[1] for v in drawn.values()) - LO_BP)


def X(u):
    return XO + (u - LO_BP) * SC


def arrow(x0, x1, y, strand, color):
    hl = min(1.1, 0.6 * (x1 - x0))
    pts = ([(x0, y - GH), (x1 - hl, y - GH), (x1, y), (x1 - hl, y + GH), (x0, y + GH)] if strand == "+" else
           [(x1, y - GH), (x0 + hl, y - GH), (x0, y), (x0 + hl, y + GH), (x1, y + GH)])
    ax.add_patch(Polygon(pts, closed=True, fc=color, ec="black", lw=0.35, zorder=3))


def span(g):
    if g["track"] == "ins":                               # genes drawn whole, the track itself only over the insertion
        return X(int(g["el_start"]) - 1), X(int(g["el_end"]))
    lo, hi = drawn[g["track"]]
    return X(max(int(g["el_start"]) - 1, lo)), X(min(int(g["el_end"]), hi))


def in_block(g):
    """more than half of the gene inside one of the two shared blocks of its track"""
    s, e = int(g["el_start"]), int(g["el_end"])
    return any(min(e, int(p[f"{g['track']}_el_end"])) - max(s, int(p[f"{g['track']}_el_start"])) + 1 > 0.5 * (e - s + 1) for p in pieces)


def names(track):
    out = []
    for g in genes:
        if g["track"] == track and g["feature"] == "CDS" and g["inside_indel"] == "yes" and g["label"]:
            lsr = g["class"] == GMC.LSR[0]
            mid = (int(g["el_start"]) + int(g["el_end"])) / 2
            if track == "lower" and ((not lsr and in_block(g)) or mid <= int(ins_piece["lower_el_end"])):
                continue                                  # inside the stretch the insertion covers: named under the insertion track
            if track == "ins" and not lsr and g["label"] not in moved:
                continue
            x0, x1 = span(g)
            w = tsize(g["label"], fontweight="bold" if lsr else "normal")[0]
            out.append(dict(g=g, x=(x0 + x1) / 2, lab=g["label"], lsr=lsr, w=w))
    out.sort(key=lambda c: c["x"])
    for c, xl in zip(out, GMC.spread([c["x"] for c in out], PITCH)):
        c["xl"] = xl
    # every name inside the page (upper names run right and up from the anchor, lower names left and down)
    for c in (out[::-1] if track == "upper" else out):
        if track == "upper":
            i = out.index(c)
            c["xl"] = min(c["xl"], W - 0.3 - COS * c["w"], out[i + 1]["xl"] - PITCH if i + 1 < len(out) else 1e9)
        else:
            i = out.index(c)
            c["xl"] = max(c["xl"], LX + COS * c["w"] + 0.3, out[i - 1]["xl"] + PITCH if i else -1e9)
    return out


# the lower track's names that would stand there without the insertion and lie in the stretch it covers
moved = {g["label"] for g in genes if g["track"] == "lower" and g["inside_indel"] == "yes" and g["label"] and not in_block(g)
         and (int(g["el_start"]) + int(g["el_end"])) / 2 <= int(ins_piece["lower_el_end"])}
up_names, lo_names, ins_names = names("upper"), names("lower"), names("ins")
YU = 0.8 + max(SIN * c["w"] + COS * HT for c in up_names) + RISE + GH
YL = YU + GAP
YI = YL + GAP
texts = []                                              # (Text, polygon in page mm)


def rect(t):
    b = t.get_window_extent(REND)
    inv = ax.transData.inverted()
    (x0, y1), (x1, y0) = inv.transform((b.x0, b.y0)), inv.transform((b.x1, b.y1))
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def flat(x, y, s, **kw):
    t = put(x, y, s, **kw)
    texts.append((s, rect(t)))


def slanted(c, track):
    base = {"upper": YU, "lower": YL, "ins": YI}[track]
    y = base - GH - RISE if track == "upper" else base + GH + RISE
    xa = c["xl"] - 0.4 if track == "upper" else c["xl"] + 0.4
    kw = dict(color=GMC.LSR[1] if c["lsr"] else INK, fontweight="bold" if c["lsr"] else "normal")
    put(xa, y, c["lab"], rotation=ANG, rotation_mode="anchor", ha="left" if track == "upper" else "right", va="bottom" if track == "upper" else "top", **kw)
    w, h = tsize(c["lab"], fontweight=kw["fontweight"])
    a, b = ((0, w), (0, h)) if track == "upper" else ((-w, 0), (-h, 0))          # box in the text frame (x along the text, y up)
    texts.append((c["lab"], [(xa + u * COS - v * SIN, y - (u * SIN + v * COS)) for u, v in ((a[0], b[0]), (a[1], b[0]), (a[1], b[1]), (a[0], b[1]))]))
    ax.plot([c["x"], xa], [YU - GH - 0.15, y] if track == "upper" else [base + GH + 0.15, y], color=MUTED, lw=0.3, zorder=2)


# ---- bands (the blocks) and their texts, as d_band_geom / d_place_text of Figure 5
def geom(p):
    return X(int(p["upper_el_start"]) - 1), X(int(p["upper_el_end"])), X(int(p["lower_el_start"]) - 1), X(int(p["lower_el_end"]))


def edges(p, t):
    a, b, c, d = geom(p)
    e1, e2 = a + (c - a) * t, b + (d - b) * t
    return min(e1, e2), max(e1, e2)


y0b, hband = YU + GH + 0.4, GAP - 2 * (GH + 0.4)
for p in pieces:
    a, b, c, d = geom(p)
    ax.add_patch(Polygon([(a, y0b), (b, y0b), (d, y0b + hband), (c, y0b + hband)], closed=True, fc="#4D4D4D", alpha=0.18, ec="none", zorder=1))


def place_band_text(p):
    other = [q for q in pieces if q is not p][0]
    kb, idt = f"{int(p['upper_len']) / 1000:.1f} kb", f"{100 * float(p['identity']):.1f}"
    forms = [[f"{kb}, {idt} % identical"], [kb, f"{idt} % identical"]]
    for want in ("own and clear", "own", "white"):
        for lines in forms:
            w = max(tsize(s, fontweight="bold")[0] for s in lines) + 1.4
            h = (HT * 1.1 if len(lines) == 1 else 3.0 + HT * 1.1) + 0.5
            if h > hband:
                continue
            for t in sorted((i / 100 for i in range(6, 95, 2)), key=lambda t: abs(t - 0.5)):
                t1, t2 = t - h / 2 / hband, t + h / 2 / hband
                if t1 < 0 or t2 > 1:
                    continue
                ts = [t1 + (t2 - t1) * i / 4 for i in range(5)]
                lo, hi = max(edges(p, q)[0] for q in ts), min(edges(p, q)[1] for q in ts)
                grid = lambda x0, x1: (x0 + w / 2 + i * 0.5 for i in range(max(0, int((x1 - x0 - w) / 0.5) + 1)))       # noqa: E731
                if want == "white":
                    cands, mid = grid(XO, W - 0.5), sum(geom(p)) / 4
                    blocked = [(min(edges(q, u)[0] for u in ts) - 0.6, max(edges(q, u)[1] for u in ts) + 0.6) for q in (p, other)]
                elif hi - lo < w:
                    continue
                else:
                    cands, mid = grid(lo, hi), (lo + hi) / 2
                    blocked = [(min(edges(other, u)[0] for u in ts) - 0.4, max(edges(other, u)[1] for u in ts) + 0.4)] if want == "own and clear" else []
                for x in sorted(cands, key=lambda x: abs(x - mid)):
                    if all(x + w / 2 <= b0 or x - w / 2 >= b1 for b0, b1 in blocked):
                        return lines, x, y0b + t * hband, want
    raise AssertionError(("no place for the band text", p["piece"]))


rows = []
for p in pieces:
    lines, x, y, where = place_band_text(p)
    for j, s in enumerate(lines):
        flat(x, y + (j - (len(lines) - 1) / 2) * 3.0, s, ha="center", va="center", fontweight="bold", color=INK)
    for k in ("upper", "lower"):
        rows.append(dict(track=k, sequence=tracks[k]["sequence"], feature=f"shared block {p['piece']} (grey band)", start=p[f"{k}_contig_start"], end=p[f"{k}_contig_end"], strand=p["strand"],
                         label=" | ".join(lines), label_drawn=1, length_bp=p[f"{k}_len"], identity=p["identity"], identity_gap_compressed=p["identity_gap_compressed"],
                         mlen=p["mlen"], blen=p["blen"], text_placed=where))

# ---- tracks
used = set()
for k, y in (("upper", YU), ("lower", YL)):
    t = tracks[k]
    ax.plot([X(drawn[k][0]), X(drawn[k][1])], [y, y], color=GREY_LINE, lw=0.6, zorder=2)
    flat(LX, y - 1.5, t["name"], ha="left", va="center", color=INK)
    flat(LX, y + 1.5, t["sequence"], ha="left", va="center", color=MUTED)
    for g in (g for g in genes if g["track"] == k):
        x0, x1 = span(g)
        nm = [c for c in (up_names if k == "upper" else lo_names) if c["g"] is g]
        if g["feature"] == "tRNA":
            ax.add_patch(Rectangle((x0, y - 2.0), max(x1 - x0, 0.55), 4.0, fc=TRNA_C, ec="none", zorder=2.5))
            # named left of the indel boundary, on the inner side of the track (white there)
            flat(X(0) - 0.8, y + 3.6 if k == "upper" else y - 3.6, g["label"], ha="right", va="center", color=TRNA_C, fontweight="bold")
        else:
            if x1 - x0 < 0.6:                                # the few bp of a gene cut at the window edge
                continue
            used.add(g["class"])
            arrow(x0, x1, y, g["strand"], CLS[g["class"]][1])
        rows.append(dict(track=k, sequence=t["sequence"], feature=g["feature"], start=g["contig_start"], end=g["contig_end"], strand=g["strand"], **{"class": g["class"]},
                         label=g["label"], label_drawn=int(bool(nm) or g["feature"] == "tRNA"), pfam=g["pfam"], bakta_product=g["bakta_product"],
                         inside_indel=g["inside_indel"], el_start=g["el_start"], el_end=g["el_end"], x_mm=round(x0, 3), x_end_mm=round(x1, 3)))
    for xb in (X(0), X(int(t["indel_bp"]))):
        ax.plot([xb, xb], [y - 2.6, y + 2.6], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt", zorder=8)
    rows.append(dict(track=k, sequence=t["sequence"], feature=f"indel boundaries (dashed lines), {t['record']}", start=t["indel_start"], end=t["indel_end"], length_bp=t["indel_bp"],
                     label="indel boundary", label_drawn=0))
for c in up_names:
    slanted(c, "upper")
for c in lo_names:
    slanted(c, "lower")

# ---- the insertion of sp. 1: band to the lower track, track, names
a_, b_ = X(int(ins_piece["lower_el_start"]) - 1), X(int(ins_piece["lower_el_end"]))
c_, d_ = X(int(ins_piece["ins_start"]) - 1), X(int(ins_piece["ins_end"]))
ax.add_patch(Polygon([(a_, YL + GH + 0.4), (b_, YL + GH + 0.4), (d_, YI - GH - 0.4), (c_, YI - GH - 0.4)], closed=True, fc="#4D4D4D", alpha=0.18, ec="none", zorder=1))
ibp = int(ins_track["indel_bp"])
ins_text = f"{int(ins_piece['ins_len']) / 1000:.1f} kb, {100 * float(ins_piece['identity']):.1f} % identical"
flat((a_ + b_ + c_ + d_) / 4, (YL + YI) / 2, ins_text, ha="center", va="center", fontweight="bold", color=INK)
assert tsize(ins_text, fontweight="bold")[0] + 1.4 < min(b_, d_) - max(a_, c_), "band text wider than the band"
ax.plot([X(0), X(ibp)], [YI, YI], color=GREY_LINE, lw=0.6, zorder=2)
flat(LX, YI - 1.5, ins_track["name"], ha="left", va="center", color=INK)
flat(LX, YI + 1.5, f"insertion ({ins_track['sv_id']})", ha="left", va="center", color=MUTED)
assert LX + tsize(f"insertion ({ins_track['sv_id']})")[0] + 1.0 < X(0), "track name reaches the insertion"
for g in (g for g in genes if g["track"] == "ins"):
    x0, x1 = span(g)
    used.add(g["class"])
    arrow(x0, x1, YI, g["strand"], CLS[g["class"]][1])
    rows.append(dict(track="ins", sequence=ins_track["sequence"], feature="CDS", strand=g["strand"], **{"class": g["class"]}, label=g["label"],
                     label_drawn=int(any(c["g"] is g for c in ins_names)), pfam=g["pfam"], bakta_product=g["bakta_product"], el_start=g["el_start"], el_end=g["el_end"],
                     x_mm=round(x0, 3), x_end_mm=round(x1, 3)))
for c in ins_names:
    slanted(c, "ins")
rows.append(dict(track="ins", sequence=ins_track["sequence"], feature=f"insertion, {ins_track['record']}", start=ins_track["insertion_after_base"], length_bp=ibp, label=f"insertion ({ins_track['sv_id']})",
                 label_drawn=1, allele_fraction=ins_track["allele_fraction"], support=ins_track["support"]))
rows.append(dict(track="between lower and ins", sequence=ins_track["sequence"], feature="shared stretch INS (grey band)", start=ins_piece["ins_start"], end=ins_piece["ins_end"],
                 lower_el_start=ins_piece["lower_el_start"], lower_el_end=ins_piece["lower_el_end"], start_lower_contig=ins_piece["lower_contig_start"], end_lower_contig=ins_piece["lower_contig_end"],
                 strand="+", label=ins_text, label_drawn=1, length_bp=ins_piece["ins_len"], identity=ins_piece["identity"], identity_gap_compressed=ins_piece["identity_gap_compressed"],
                 mlen=ins_piece["mlen"], blen=ins_piece["blen"]))
# the insertion point against the left indel boundary of sp. 1 and the end of its tRNA
point = int(ins_track["insertion_after_base"])
d_bound = int(tracks["upper"]["indel_start"]) - 1 - point
trna = next(g for g in genes if g["track"] == "upper" and g["feature"] == "tRNA" and abs(int(g["contig_end"]) - point) < 100)
d_trna = int(trna["contig_end"]) - point
assert abs(d_bound) <= 10 and abs(d_trna) <= 10, (d_bound, d_trna)
note = "inserted at the left indel boundary of sp. 1 (tRNA-Asn)"
flat(d_ + 3.0, YI, note, ha="left", va="center", color=INK)
rows.append(dict(track="ins", sequence=ins_track["sequence"], feature="note", label=note, label_drawn=1, bp_from_left_indel_boundary=d_bound, bp_from_trna_end=d_trna))
print(f"insertion point after base {point}: {d_bound} bp left of the indel boundary, {d_trna} bp left of the tRNA end")

# ---- key, one flowing line
y = max(max(py for _, pl in texts for _, py in pl), YI + 2.6) + 2.4
x = LX
for c in [c for c in CLS if c in used] + ["dash"]:
    lab = "indel boundary" if c == "dash" else CLS[c][0]
    wi = (1.0 if c == "dash" else 3.6) + 1.4 + tsize(lab)[0]
    if x + wi > W - 0.5:
        x, y = LX, y + 3.6
    if c == "dash":
        ax.plot([x + 0.5, x + 0.5], [y - 1.6, y + 1.6], color=INK, lw=0.7, dashes=(1.6, 1.2), dash_capstyle="butt")
        flat(x + 2.4, y, lab, ha="left", va="center")
    else:
        ax.add_patch(Rectangle((x, y - 1.2), 3.6, 2.4, fc=CLS[c][1], ec="black", lw=0.35))
        flat(x + 5.0, y, lab, ha="left", va="center")
    x += wi + 2.2
H = y + 1.9
# same page coordinates on the cropped page
fig.set_size_inches(W / 25.4, H / 25.4)
ax.set_ylim(H, 0)


def depth(p, q):
    """smallest overlap along the edge normals of two convex polygons (<= 0: separated)"""
    best = 1e9
    for poly in (p, q):
        for i in range(len(poly)):
            ex, ey = poly[(i + 1) % len(poly)][0] - poly[i][0], poly[(i + 1) % len(poly)][1] - poly[i][1]
            n = math.hypot(ex, ey)
            pa = [(-ey * a + ex * b) / n for a, b in p]
            qa = [(-ey * a + ex * b) / n for a, b in q]
            best = min(best, min(max(pa), max(qa)) - max(min(pa), min(qa)))
    return best


bad = [(a[0], b[0]) for i, a in enumerate(texts) for b in texts[i + 1:] if depth(a[1], b[1]) > 0.12]
assert not bad, ("overlapping texts", bad)
for s, pl in texts:
    assert min(p[0] for p in pl) >= -0.05 and max(p[0] for p in pl) <= W + 0.05 and min(p[1] for p in pl) >= -0.05 and max(p[1] for p in pl) <= H + 0.05, ("off the page", s)
PF.assert_text_sizes(fig, allowed=(PF.TEXT_PT,))
fig.savefig(f"{D}/{NAME}.pdf")
subprocess.run(["pdftoppm", "-r", "600", "-png", "-singlefile", f"{D}/{NAME}.pdf", f"{D}/{NAME}"], check=True)
with open(f"{D}/{NAME}_source_data.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
    w.writeheader()
    w.writerows(rows)
for suf in (".pdf", ".png", "_source_data.csv"):
    shutil.copy(f"{D}/{NAME}{suf}", f"{REPO}/draft_{NAME}{suf}")
print(f"page {W:.0f} x {H:.1f} mm, {SC * 1000:.2f} mm per kb")
print(f"figure {REPO}/draft_{NAME}.png (and .pdf)")
print(f"source data {REPO}/draft_{NAME}_source_data.csv")
print(f"INS: {ins_piece['ins_start']}-{ins_piece['ins_end']} = lower el {ins_piece['lower_el_start']}-{ins_piece['lower_el_end']}, {ins_piece['mlen']} / {ins_piece['blen']}, {100 * float(ins_piece['identity']):.2f} %")
for p in pieces:
    print(f"block {p['piece']}: {p['upper_len']} bp (upper) / {p['lower_len']} bp (lower), identity {100 * float(p['identity']):.2f} % (gap-compressed {100 * float(p['identity_gap_compressed']):.2f} %)")
for k, t in tracks.items():
    print(f"{k}: {t['record']}, indel {int(t['indel_bp']):,} bp")
