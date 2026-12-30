#!/usr/bin/env python
"""Gene maps of the four Micrarchaeales integrase elements found as Finddel InDels (DPANN, release 2026-11-16).

The four elements are small tRNA-integrated units whose only shared gene is a ~270 aa tyrosine integrase of a
Micrarchaeales-specific family (report ladder/reports/dpann_indels_2026-11-20.md). The tRNA-Val site is a REP record:
its two alleles (reference segment, alternative segment) are drawn as two tracks, so the figure has five tracks.

Two steps, one script:
  --build   read the mobility-gene release (context_genes.tsv, context_meta.tsv, records.tsv, empty_trna.tsv,
            context_proteins.faa), the release table (AF, support) and a Pfam 36 scan of the drawn proteins
            (hmmscan, domain E <= 1e-3, cached under the data folder), write the source data CSV (one row per drawn
            feature: element span, gene, tRNA)
  (plot)    read ONLY the source data CSV and draw one track per element

Coordinates: `start` / `end` are 1-based closed positions relative to the element (1 .. element_bp; the left flank is
<= 0, the right flank > element_bp), as in context_genes.tsv. `x_start` / `x_end` = position - element_bp, so every
track is aligned at the element's tRNA-side end (x = 0). A tRNA is placed from its tRNAscan-SE coordinates on the
+-300 bp empty-site window (junction between window positions 300 and 301); the part of a tRNA that the window puts
across the junction (3 bp at tRNA-Val, 6 bp of offset at tRNA-Ala) is clipped to the right flank.

Usage (env sv_bench; --build needs /shared/software/bin/hmmscan):
  python bench/plot_micrarchaeales_integrase_elements.py --build
  python bench/plot_micrarchaeales_integrase_elements.py
"""
import argparse
import collections
import csv
import os
import shutil
import subprocess

NAME = "micrarchaeales_integrase_elements"
MOB = "/groups/banfield/projects/multienv/findel/release/indel_mobility_gene_2026-11-16_sides"
RELEASE = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-16"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
HMMSCAN = "/shared/software/bin/hmmscan"
OUT_REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures", NAME)
OUT_DATA = f"/groups/banfield/projects/multienv/findel/bench/figures/{NAME}"
FLANK = 1500                 # bp of each flank drawn
# (rec of the mobility release, track label of the allele, host genus, habitat)
TRACKS = [
    ("R14854", "insertion", "JAGWGW01", "soil"),
    ("R14853", "insertion", "JAGWGW01", "soil"),
    ("R14864", "reference allele", "JAGWGW01", "soil"),
    ("R14863", "alternative allele", "JAGWGW01", "soil"),
    ("R02134", "insertion", "JAMCYW01", "mine"),
]
METHYLASE = {"N6_N4_Mtase", "UPF0020", "N6_Mtase", "MethyltransfD12", "Eco57I", "MTS", "DNA_methylase"}
COL = {"integrase": "#D55E00", "DNA methylase": "#0072B2", "restriction endonuclease": "#56B4E9",
       "element ORF": "#E69F00", "flank gene": "#BBBBBB", "tRNA": "#009E73"}          # Okabe-Ito
FIELDS = ["track", "rec", "record_uid", "allele", "host_genus", "habitat", "site_trna", "element_bp", "att_core_bp",
          "af", "support", "feature", "protein", "start", "end", "x_start", "x_end", "strand", "aa_len", "category",
          "pfam", "pfam_ievalue", "label"]


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build():
    os.makedirs(f"{OUT_DATA}/work", exist_ok=True)
    recs = {t[0] for t in TRACKS}
    meta = {r["rec"]: r for r in tsv(f"{MOB}/context_meta.tsv") if r["rec"] in recs}
    record = {r["rec"]: r for r in tsv(f"{MOB}/records.tsv") if r["rec"] in recs}
    table = {r["record_uid"]: r for r in tsv(f"{RELEASE}/complete_indels_ge500bp.tsv")
             if r["record_uid"] in {m["record_uid"] for m in meta.values()}}
    genes = collections.defaultdict(list)
    for g in tsv(f"{MOB}/context_genes.tsv"):
        if g["rec"] in recs:
            L = int(meta[g["rec"]]["element_len"])
            if int(g["end"]) > -FLANK and int(g["start"]) < L + FLANK:
                genes[g["rec"]].append(g)
    trnas = collections.defaultdict(list)
    for t in tsv(f"{MOB}/empty_trna.tsv"):
        if t["rec"] in recs:
            trnas[t["rec"]].append(t)
    # Pfam 36 on the drawn proteins (cached)
    keep = {g["protein"] for gs in genes.values() for g in gs}
    faa, dom = f"{OUT_DATA}/work/drawn_proteins.faa", f"{OUT_DATA}/work/drawn_proteins.pfam36.domtbl"
    with open(faa, "w") as o:
        w = False
        for line in open(f"{MOB}/context_proteins.faa"):
            if line.startswith(">"):
                w = line[1:].split()[0] in keep
            if w:
                o.write(line)
    if not os.path.exists(dom):
        subprocess.run([HMMSCAN, "--cpu", "8", "-E", "1e-3", "--domE", "1e-3", "--domtblout", dom + ".tmp", "-o",
                        "/dev/null", PFAM, faa], check=True)
        os.replace(dom + ".tmp", dom)
    pf = collections.defaultdict(list)                       # protein -> [(i-Evalue, name)]
    for line in open(dom):
        if not line.startswith("#"):
            f = line.split()
            pf[f[3]].append((float(f[12]), f[0]))
    rows = []
    for i, (rec, allele, genus, habitat) in enumerate(TRACKS, 1):
        m, r = meta[rec], record[rec]
        t = table[m["record_uid"]]
        L = int(m["element_len"])
        base = dict(track=i, rec=rec, record_uid=m["record_uid"], allele=allele, host_genus=genus, habitat=habitat,
                    site_trna=r["tRNA"], element_bp=L, att_core_bp=m["att_core"], af=t["af"], support=t["support"])
        rows.append(dict(base, feature="element", start=1, end=L, x_start=1 - L, x_end=0, category="element",
                         label=f"{L:,} bp"))
        for g in sorted(genes[rec], key=lambda g: int(g["start"])):
            s, e = int(g["start"]), int(g["end"])
            hits = sorted(pf.get(g["protein"], []))
            names = [n for _, n in hits]
            inside = g["class"] == "in_element"
            if "Phage_integrase" in names:
                cat, lab = "integrase", f"integrase, {g['aa_len']} aa"
            elif inside and METHYLASE & set(names):
                cat, lab = "DNA methylase", "DNA methylase"
            elif inside and any(n.startswith("RE_") for n in names):
                cat, lab = "restriction endonuclease", f"restriction endonuclease ({[n for n in names if n.startswith('RE_')][0][3:]})"
            elif inside:
                cat, lab = "element ORF", (f"{names[0]}, {g['aa_len']} aa" if names else f"{g['aa_len']} aa")
            else:
                cat, lab = "flank gene", (names[0] if names else "")
            rows.append(dict(base, feature="gene", protein=g["protein"], start=s, end=e, x_start=s - L, x_end=e - L,
                             strand=g["strand"], aa_len=g["aa_len"], category=cat, pfam=";".join(names),
                             pfam_ievalue=(f"{hits[0][0]:.2g}" if hits else ""), label=lab))
        for tr in trnas[rec]:
            b, e = int(tr["begin"]), int(tr["end"])
            lo, hi = min(b, e), max(b, e)                    # window coordinates, junction between 300 and 301
            s, e2 = max(lo, 301) - 300 + L, hi - 300 + L     # clipped to the right flank
            rows.append(dict(base, feature="tRNA", start=s, end=e2, x_start=s - L, x_end=e2 - L,
                             strand="-" if b > e else "+", category="tRNA",
                             label=f"tRNA-{tr['type']}({tr['anticodon']})"))
    for d in (OUT_DATA, OUT_REPO):
        os.makedirs(d, exist_ok=True)
    with open(f"{OUT_DATA}/{NAME}_source_data.csv", "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    shutil.copy(f"{OUT_DATA}/{NAME}_source_data.csv", f"{OUT_REPO}/{NAME}_source_data.csv")
    print(f"source data: {OUT_DATA}/{NAME}_source_data.csv ({len(rows)} features)")


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Rectangle

    plt.rcParams.update({"font.size": 6.5, "font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})
    with open(f"{OUT_REPO}/{NAME}_source_data.csv") as fh:
        rows = list(csv.DictReader(fh))
    tracks = collections.defaultdict(list)
    for r in rows:
        tracks[int(r["track"])].append(r)
    n = len(tracks)
    xmin = -max(int(r["element_bp"]) for r in rows) - FLANK
    xmax = FLANK
    W_MM, STEP = 183, 1.0
    fig, ax = plt.subplots(figsize=(W_MM / 25.4, (16 * n + 14) / 25.4))
    bp_per_pt = (xmax - xmin) / (W_MM / 25.4 * 72 * 0.97)
    H = 0.13                                                  # half height of a gene arrow

    def arrow(x0, x1, y, strand, color, clip_l, clip_r, h=H):
        x0c, x1c = max(x0, clip_l), min(x1, clip_r)
        head = min(110, (x1c - x0c) * 0.5)
        if strand == "+" and x1 <= clip_r:
            pts = [(x0c, y - h), (x1c - head, y - h), (x1c, y), (x1c - head, y + h), (x0c, y + h)]
        elif strand == "-" and x0 >= clip_l:
            pts = [(x1c, y - h), (x0c + head, y - h), (x0c, y), (x0c + head, y + h), (x1c, y + h)]
        else:
            pts = [(x0c, y - h), (x1c, y - h), (x1c, y + h), (x0c, y + h)]
        ax.add_patch(Polygon(pts, closed=True, facecolor=color, edgecolor="#333333", linewidth=0.4, zorder=3))

    for i in sorted(tracks):
        y = (n - i) * STEP
        feats = tracks[i]
        el = [r for r in feats if r["feature"] == "element"][0]
        L = int(el["element_bp"])
        left, right = -L - FLANK, FLANK
        ax.add_patch(Rectangle((-L, y - 0.21), L, 0.42, facecolor="#FFF4CC", edgecolor="none", zorder=1))
        ax.plot([left, right], [y, y], color="#555555", linewidth=0.6, zorder=2)
        for xb in (-L, 0):
            ax.plot([xb, xb], [y - 0.21, y + 0.21], color="#B8860B", linewidth=0.6, linestyle=(0, (2, 1.5)), zorder=2)
        what = (f"{el['allele']} {L:,} bp" if el["allele"] == "insertion" else f"{el['allele']}, segment {L:,} bp")
        title = (f"{el['site_trna']} site, {el['host_genus']} ({el['habitat']}): {what}, att core {el['att_core_bp']} bp"
                 + (f", AF {float(el['af']):.2f} ({el['support']} reads)" if el["allele"] != "reference allele" else ""))
        ax.text(xmin, y + 0.47, title, ha="left", va="bottom", fontsize=6.5, fontweight="bold")
        last_end = {0: -1e9, 1: -1e9}                         # right edge (bp) of the last label on each level
        for r in feats:
            if r["feature"] == "element":
                continue
            x0, x1 = int(r["x_start"]) - 1, int(r["x_end"])
            if r["feature"] == "tRNA":
                arrow(x0, x1, y, r["strand"], COL["tRNA"], left, right, h=H * 0.8)
                if r["label"].replace("tRNA-", "").split("(")[0] in el["site_trna"]:
                    ax.text(x0 + 10, y + 0.17, r["label"], ha="left", va="bottom", fontsize=5.5, color=COL["tRNA"],
                            fontweight="bold")
                else:
                    ax.text((x0 + x1) / 2, y - 0.17, r["label"], ha="center", va="top", fontsize=5, color=COL["tRNA"])
                continue
            arrow(x0, x1, y, r["strand"], COL[r["category"]], left, right)
            xm = (max(x0, left) + min(x1, right)) / 2
            if r["category"] == "flank gene":
                if r["label"] and min(x1, right) - max(x0, left) > 250:
                    ax.text(xm, y - 0.17, r["label"], ha="center", va="top", fontsize=5, color="#666666")
                continue
            half = len(r["label"]) * 5.5 * 0.5 * bp_per_pt / 2
            lev = 0 if xm - half > last_end[0] else 1
            last_end[lev] = xm + half
            ax.text(xm, y + 0.17 + 0.13 * lev, r["label"], ha="center", va="bottom", fontsize=5.5,
                    color=COL[r["category"]] if r["category"] == "integrase" else "#222222")
    # scale bar and legend
    yb = -0.62
    ax.plot([xmin, xmin + 1000], [yb, yb], color="black", linewidth=1.0)
    ax.text(xmin + 500, yb - 0.06, "1 kb", ha="center", va="top", fontsize=6)
    x = xmin + 1300
    for lab in ["integrase", "DNA methylase", "restriction endonuclease", "element ORF", "flank gene", "tRNA"]:
        ax.add_patch(Rectangle((x, yb - 0.07), 150, 0.14, facecolor=COL[lab], edgecolor="#333333", linewidth=0.4))
        ax.text(x + 200, yb, lab, ha="left", va="center", fontsize=6)
        x += 200 + (len(lab) * 6 * 0.5 + 8) * bp_per_pt
    ax.add_patch(Rectangle((x, yb - 0.07), 150, 0.14, facecolor="#FFF4CC", edgecolor="#B8860B", linewidth=0.4,
                           linestyle=(0, (2, 1.5))))
    ax.text(x + 200, yb, "element (InDel segment)", ha="left", va="center", fontsize=6)
    ax.set_xlim(xmin - 30, xmax + 30)
    ax.set_ylim(-0.95, (n - 1) * STEP + 0.75)
    ax.axis("off")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    for d in (OUT_REPO, OUT_DATA):
        os.makedirs(d, exist_ok=True)
        fig.savefig(f"{d}/{NAME}.pdf")
        fig.savefig(f"{d}/{NAME}.png", dpi=300)
    print(f"figure:      {OUT_REPO}/{NAME}.pdf / .png (copy in {OUT_DATA})")
    print(f"source data: {OUT_REPO}/{NAME}_source_data.csv")
    for i in sorted(tracks):
        el = [r for r in tracks[i] if r["feature"] == "element"][0]
        ints = [r for r in tracks[i] if r["category"] == "integrase"]
        ng = sum(1 for r in tracks[i] if r["category"] in ("element ORF", "DNA methylase", "restriction endonuclease"))
        print(f"  track {i}: {el['record_uid']} {el['allele']}, {el['site_trna']}, element {int(el['element_bp']):,} bp, "
              f"att core {el['att_core_bp']} bp, AF {el['af']}, {el['support']} reads, integrase "
              f"{'/'.join(r['aa_len'] for r in ints)} aa at {ints[0]['start']}..{ints[0]['end']} ({ints[0]['strand']}), "
              f"{ng} other element genes")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="rebuild the source data CSV before plotting")
    a = ap.parse_args()
    if a.build:
        build()
    plot()
