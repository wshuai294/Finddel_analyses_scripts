#!/usr/bin/env python
"""Heatmap of the pairwise protein identity of the eight LSR genes of Figure 4 (the four modules A to D at tRNA-Glu(TTC) of
Sacchari_3 in their five arrangements; shuai 2026-12-09: "check all the eight LSR similarity", "maybe a heatmap?").

  --build   the LSR genes = the LSR rows of the tracks of Figure 4 (cpr_trna_glu_synteny_source_data.csv, read with
            bench/cpr_gene_map_common.py; module = the segment that holds the gene's start, named as in Figure 4), cut from the
            track sequences (<summary>/trna_glu_synteny/<allele>.fna, window coordinates, + strand) and translated. A gene
            whose translation has internal stops is compared at nucleotide level with the intact copy of the same module; when
            the two differ by ONE inserted base only (asserted), that base is removed before translation and the gene is
            flagged (frameshift_fixed = 1). Every pair: MAFFT L-INS-i (--localpair --maxiterate 1000) of the two proteins,
            identity = identical residues / alignment columns without a gap; the same for the genes' nucleotides
            (--nuc); the length of the identical prefix. Writes <out>/trna_glu_lsr_identity_genes.csv, _pairs.csv, _proteins.faa.
  (plot)    reads ONLY the two csv files; <out>/trna_glu_lsr_identity.pdf / .png (89 mm wide) and _matrix.csv (the drawn matrix).

The genes are numbered per module in the order of the tracks of Figure 4, top to bottom (shuai 2026-12-09): A1 (A alone), A2 (in
B + A), A3 (in C + A), B1, C1 (in C + A), C2 (in C + D), D1 (in C + D), D2 (D alone). Rows and columns follow that order, so the
copies of one module form a block; the cells hold the identity, the row labels the number and the arrangement.
Usage (env sv_bench, from /home/shuaiw/Findel):
  python bench/plot_trna_glu_lsr_identity.py --build
  python bench/plot_trna_glu_lsr_identity.py
"""
import argparse, itertools, os, subprocess, sys, tempfile
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--build", action="store_true")
ap.add_argument("--tracks", default=f"{F}/bench/figures/cpr_trna_glu_synteny/cpr_trna_glu_synteny_source_data.csv")
ap.add_argument("--seqs", default=f"{F}/curated_cpr/summary/2026-11-06_50c1fe7/trna_glu_synteny")
ap.add_argument("--mafft", default="/shared/software/bin/mafft")
ap.add_argument("--out", default=f"{F}/bench/figures/trna_glu_lsr_identity")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
NAME = "trna_glu_lsr_identity"
MODN = {"Cu-ICE core": "A", "module A": "B", "module B": "C", "15.6 kb element": "D"}        # the module names of Figure 4
MODCOL = {"A": "#FBE3D0", "B": "#D6ECF7", "C": "#DDF0D0", "D": "#F3E0F0"}                    # the module shades of Figure 4


def fasta(p):
    d, n = {}, None
    for l in open(p):
        if l[0] == ">":
            n = l[1:].split()[0]; d[n] = ""
        else:
            d[n] += l.strip().upper()
    return d


if a.build:
    import cpr_gene_map_common as GM
    CODON = {x + y + z: aa for (x, y, z), aa in zip(itertools.product("TCAG", repeat=3), "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
    tr = lambda s: "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
    R, _ = GM.load(a.tracks)
    genes = []; order = list(dict.fromkeys(r["allele"] for r in R))          # the tracks of Figure 4, top to bottom
    for r in R:
        if not (r["feature"] == "CDS" and GM.is_lsr(r) and not r["where"].startswith("host")):
            continue
        assert r["strand"] == "+", r["locus"]
        segs = [(n, *map(int, se.split("-"))) for n, se in (s.rsplit(":", 1) for s in r["segments"].split(";") if s)]
        mods = [MODN[n] for n, _, _ in segs if n in MODN]                       # in window order; the tRNA is right of the last one
        track = " + ".join(mods[::-1])                                         # from the tRNA outwards, as Figure 4 names the tracks
        mod = next(MODN[n] for n, s, e in segs if n in MODN and s <= r["start"] <= e)
        w = fasta(f"{a.seqs}/{r['allele']}.fna"); assert len(w) == 1
        nt = next(iter(w.values()))[r["start"] - 1:r["end"]]
        genes.append(dict(module=mod, track=track, allele=r["allele"], locus=r["locus"], start=r["start"], end=r["end"], nt=nt))
    genes.sort(key=lambda g: (g["module"], order.index(g["allele"])))
    cnt = {}
    for g in genes:
        cnt[g["module"]] = cnt.get(g["module"], 0) + 1
        g["name"] = f"{g['module']}{cnt[g['module']]}"                                      # A1, A2, A3, B1, C1, C2, D1, D2
        g["arrangement"] = "alone" if g["track"] == g["module"] else f"in {g['track']}"
        p = tr(g["nt"]); g["frameshift_fixed"] = 0; g["note"] = ""
        if "*" in p[:-1]:                                                      # not an open frame: one inserted base against the intact copy?
            ref = next(h for h in genes if h["module"] == g["module"] and h is not g and "*" not in tr(h["nt"])[:-1])
            k = next(i for i, (x, y) in enumerate(zip(g["nt"], ref["nt"])) if x != y)
            fixed = g["nt"][:k] + g["nt"][k + 1:]
            assert fixed[:len(ref["nt"])] == ref["nt"][:len(fixed)], f"{g['locus']}: not one inserted base against {ref['locus']}"
            g["frameshift_fixed"] = 1; g["note"] = f"one extra base at position {k + 1} of the gene (frameshift) removed before translation; then identical to {ref['name']}"
            g["nt_fixed"] = fixed; p = tr(fixed)
            assert "*" not in p[:-1]
        g["aa"] = p.rstrip("*"); g["gene_bp"], g["protein_aa"] = len(g["nt"]), len(g["aa"])
    assert len(genes) == 8 and len({g["name"] for g in genes}) == 8, [g["name"] for g in genes]

    def identity(x, y, nuc):
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
            fh.write(f">a\n{x}\n>b\n{y}\n")
        o = subprocess.run([a.mafft, "--localpair", "--maxiterate", "1000", "--quiet", "--nuc" if nuc else "--amino", fh.name], capture_output=True, text=True, check=True).stdout
        os.unlink(fh.name)
        p, q = ["".join(z.split("\n")[1:]).upper() for z in o.split(">")[1:]]
        return sum(u == v and u != "-" for u, v in zip(p, q)), sum(u != "-" and v != "-" for u, v in zip(p, q))
    prefix = lambda x, y: next((i for i, (u, v) in enumerate(zip(x, y)) if u != v), min(len(x), len(y)))
    pairs = []
    for g, h in itertools.combinations(genes, 2):
        i, n = identity(g["aa"], h["aa"], False); j, m = identity(g["nt"], h["nt"], True)
        pairs.append(dict(gene_1=g["name"], gene_2=h["name"], module_1=g["module"], module_2=h["module"], same_module=int(g["module"] == h["module"]),
                          protein_identical=i, protein_aligned_columns=n, protein_identity_percent=round(100 * i / n, 2),
                          nucleotide_identical=j, nucleotide_aligned_columns=m, nucleotide_identity_percent=round(100 * j / m, 2),
                          identical_protein_prefix_aa=prefix(g["aa"], h["aa"]), identical_gene_prefix_nt=prefix(g["nt"], h["nt"])))
    cols = ["name", "module", "arrangement", "track", "allele", "locus", "start", "end", "gene_bp", "protein_aa", "frameshift_fixed", "note"]
    pd.DataFrame(genes)[cols].to_csv(f"{a.out}/{NAME}_genes.csv", index=False)
    pd.DataFrame(pairs).to_csv(f"{a.out}/{NAME}_pairs.csv", index=False)
    with open(f"{a.out}/{NAME}_proteins.faa", "w") as fo:
        for g in genes:
            fo.write(f">{g['name']} {g['locus']} module {g['module']} {g['arrangement']}{' (frameshift fixed)' if g['frameshift_fixed'] else ''}\n{g['aa']}\n")
    print(pd.DataFrame(genes)[cols[:-1]].to_string(index=False))
    print("written:", f"{a.out}/{NAME}_genes.csv", f"{a.out}/{NAME}_pairs.csv", f"{a.out}/{NAME}_proteins.faa")
    sys.exit(0)

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
import numpy as np  # noqa: E402

plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5})
INK, MUTED = "#222222", "#666666"
G = pd.read_csv(f"{a.out}/{NAME}_genes.csv").fillna(""); P = pd.read_csv(f"{a.out}/{NAME}_pairs.csv")
names = list(G.name); n = len(names); ix = {x: i for i, x in enumerate(names)}
M = np.full((n, n), np.nan)
for r in P.itertuples():
    M[ix[r.gene_1], ix[r.gene_2]] = M[ix[r.gene_2], ix[r.gene_1]] = r.protein_identity_percent
lab = list(G.name)                             # the number only; the frameshift of C2 is not marked on the figure (shuai 2026-12-09), it is in _genes.csv
ylab = [f"{y}   {x}" for x, y in zip(lab, G.arrangement)]                                            # rows: arrangement, then the number
pd.DataFrame(M, index=names, columns=names).round(1).to_csv(f"{a.out}/{NAME}_matrix.csv")

MM = 1 / 25.4; W, H = 66.0, 59.0
CELL = 6.2; L, T = 12.0, 3.0                                   # cell size, left and top margins, mm
# HALF of the matrix (shuai 2026-12-09: "use half of the heatmap"): the lower triangle, every pair once; the diagonal is a grey
# cell, so each gene keeps its row (arrangement + number) and its column (number, under the matrix)
fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([L / W, 1 - (T + n * CELL) / H, n * CELL / W, n * CELL / H])
LOW = np.where(np.tril(np.ones((n, n), bool), -1), M, np.nan)
im = ax.imshow(LOW, cmap="Blues", vmin=0, vmax=100, aspect="equal")
for i in range(n):
    ax.add_patch(Rectangle((i - 0.5, i - 0.5), 1, 1, fc="#EEEEEE", ec="none"))
    for j in range(i):
        ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=6, color="white" if M[i, j] >= 60 else INK)
ax.set_xticks(range(n)); ax.set_yticks(range(n))
ax.set_yticklabels(lab, fontsize=6.5, color=INK); ax.set_xticklabels(lab, fontsize=6.5, color=INK)
ax.tick_params(length=0, pad=4.0)
for sp in ax.spines.values():
    sp.set_visible(False)
for i in range(n):                                               # white lines between the drawn cells only
    ax.plot([-0.5, i + 0.5], [i + 0.5, i + 0.5], color="white", lw=0.8, zorder=3); ax.plot([i + 0.5, i + 0.5], [i - 0.5, n - 0.5], color="white", lw=0.8, zorder=3)
SW = 1.4 / CELL                                                  # module strips (the shades of Figure 4) between the labels and the matrix
for i, m in enumerate(G.module):
    for xy, wh in (((-0.5 - SW - 0.12, i - 0.5), (SW, 1)), ((i - 0.5, n - 0.5 + 0.12), (1, SW))):
        ax.add_patch(Rectangle(xy, *wh, fc=MODCOL[m], ec="#999999", lw=0.3, clip_on=False))
for m in dict.fromkeys(G.module):                                # heavier outline around the copies of one module (their part of the triangle)
    k = [i for i, x in enumerate(G.module) if x == m]; a0, a1 = k[0] - 0.5, k[-1] + 0.5
    xs, ys = [a0, a0], [a0, a1]
    for i in k[::-1]:                                             # along the bottom, then the stair of the diagonal back up
        xs += [i + 0.5, i + 0.5]; ys += [i + 0.5, i - 0.5]
    ax.plot(xs + [a0], ys + [a0], color=INK, lw=0.7, zorder=5, clip_on=False, solid_joinstyle="miter")
cax = fig.add_axes([(L + (n - 3.2) * CELL) / W, 1 - (T + 0.2 * CELL + 2.2) / H, 3.0 * CELL / W, 2.2 / H])     # in the empty upper right
cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.outline.set_linewidth(0.4); cb.set_ticks([0, 25, 50, 75, 100]); cb.ax.tick_params(labelsize=6, length=2, width=0.4)
cb.set_label("protein identity (%)", fontsize=6.5, color=INK, labelpad=2)
fig.savefig(f"{a.out}/{NAME}.pdf"); fig.savefig(f"{a.out}/{NAME}.png", dpi=300)
same, diff = P[P.same_module == 1], P[P.same_module == 0]
print(f"figure {W:.0f} x {H:.0f} mm; {n} LSR genes, {len(P)} pairs")
print(f"copies of one module ({len(same)} pairs): protein identity {same.protein_identity_percent.min():.1f}-{same.protein_identity_percent.max():.1f} %")
print(f"different modules ({len(diff)} pairs): {diff.protein_identity_percent.min():.1f}-{diff.protein_identity_percent.max():.1f} %")
print(diff.groupby(["module_1", "module_2"]).protein_identity_percent.agg(["min", "max"]).round(1).to_string())
print(f"{a.out}/{NAME}.png", f"{a.out}/{NAME}_pairs.csv", f"{a.out}/{NAME}_genes.csv", sep="\n")
