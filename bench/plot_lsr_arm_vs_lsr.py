#!/usr/bin/env python
"""The inverted repeat of the LSR unit follows the LSR (elements share that arm only when their LSRs are close relatives);
the inverted repeat of the cargo unit does not (shared by a quarter of close relatives and by some unrelated LSRs).

Elements: the CPR LSR elements with the two-unit inverted-repeat layout  s . U1 . rc(s) | rc(e) . U2 . e  (strict
end-based call of bench/lsr_inverted_junction.py, R/inverted_junction/arch_elements.tsv, 87 elements). The arm of the
LSR unit is the repeat that bounds the unit holding the LSR gene (s when lsr_unit = 1, e when lsr_unit = 2; elements
whose LSR unit is not known are left out, as are the three hand-corrected elements, which have no arm coordinates).

The arm of the cargo unit is the other repeat. Pairs: every pair of different elements that both have an LSR-unit arm
(and, separately, every pair that both have a cargo-unit arm).
  LSR identity  amino-acid identity of the two LSR proteins (the longest in-element LSR gene of each element), from the
                mmseqs all-vs-all of the earlier round (R/inverted_junction/lsr_allvsall.m8: --min-seq-id 0.3 -c 0.5);
                a pair without a hit is in the last bin.
  same arm      blastn (word 7, both strands, e <= 1e-3) of the inner copies of the two arms: best HSP with identity
                >= 80 % over >= 50 % of the shorter arm.
The outer copy of the arm is compared with the LSR CDS (lsr_elem of arch_elements.tsv): overlap >= 30 nt = the arm is
part of the 3' end of the LSR gene.

usage (env sv_bench):
  python bench/plot_lsr_arm_vs_lsr.py --build   # source data (blastn), then the figure
  python bench/plot_lsr_arm_vs_lsr.py           # the figure from the source data
"""
import argparse, itertools, os, re, shutil, subprocess, tempfile
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow, Polygon
from Bio import SeqIO

R = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
OUT = "/groups/banfield/projects/multienv/findel/bench/figures/lsr_arm_vs_lsr_2026-11-19"
REPO = "/home/shuaiw/Finddel/bench/figures/lsr_arm_vs_lsr"
BLAST = "/home/shuaiw/miniconda3/envs/bakta_env/bin/"
BINS = [(">=95", 0.95, 9), ("80-95", 0.80, 0.95), ("60-80", 0.60, 0.80), ("40-60", 0.40, 0.60), ("<40 or no hit", -1, 0.40)]
MIN_PID, MIN_COV = 80.0, 0.5
BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#555555"


def build():
    S = OUT + "/source_data"
    os.makedirs(S, exist_ok=True)
    ar = pd.read_csv(R + "/inverted_junction/arch_elements.tsv", sep="\t", keep_default_na=False)
    ar = ar[(ar.strict_call != "none") & (ar.lsr_unit != "")]
    seq = {s.id: str(s.seq).upper() for s in SeqIO.parse(R + "/input/elements_only.fna", "fasta")}
    lg = pd.read_csv(R + "/input/lsr_genes.tsv", sep="\t")
    lg = lg[lg.place == "in_element"].sort_values(["rec", "aa_len"], ascending=[True, False]).drop_duplicates("rec")
    prot = dict(zip(lg.rec, lg.protein))
    rows = []
    for r in ar.itertuples():
        for w, unit in (("s", "1"), ("e", "2")):
            ln = getattr(r, f"strict_{w}_arm_len")
            if ln == "":
                continue                                    # this arm was not called
            ln = int(ln); L = len(seq[r.rec])
            i1, i2 = int(getattr(r, f"strict_rc{w}_elem1")), int(getattr(r, f"strict_rc{w}_elem2"))
            o1, o2 = (1, ln) if w == "s" else (L - ln + 1, L)
            m = re.match(r"(-?\d+)-(-?\d+)\(", r.lsr_elem)
            ov = max(0, min(int(m.group(2)), o2) - max(int(m.group(1)), o1) + 1) if m else ""
            rows.append(dict(id=f"{r.rec}|{w}", rec=r.rec, unit="LSR" if r.lsr_unit == unit else "cargo", genome_id=r.genome_id,
                             tRNA=r.tRNA, arm=w, arm_len=ln, inner_start=i1, inner_end=i2,
                             outer_start=o1, outer_end=o2, lsr_gene=r.lsr_elem, outer_copy_nt_in_lsr_cds=ov,
                             lsr_protein=prot.get(r.rec, ""), inner_copy_seq=seq[r.rec][i1 - 1:i2]))
    A = pd.DataFrame(rows)
    A.to_csv(S + "/arms.csv", index=False)
    with tempfile.TemporaryDirectory() as tmp:
        with open(tmp + "/arms.fna", "w") as o:
            for r in A.itertuples():
                o.write(f">{r.id}\n{r.inner_copy_seq}\n")
        subprocess.run(f"{BLAST}makeblastdb -in {tmp}/arms.fna -dbtype nucl -out {tmp}/db > /dev/null && {BLAST}blastn "
                       f"-query {tmp}/arms.fna -db {tmp}/db -word_size 7 -evalue 1e-3 -dust no -max_target_seqs 1000 "
                       f"-outfmt '6 qseqid sseqid pident length qlen slen bitscore' > {tmp}/arms.m8", shell=True, check=True)
        m = pd.read_csv(tmp + "/arms.m8", sep="\t", header=None, names="q s pid len qlen slen bits".split())
    m = m[m.q != m.s].sort_values("bits", ascending=False)
    hit = {}
    for r in m.itertuples():
        hit.setdefault(tuple(sorted((r.q, r.s))), (r.pid, r.len / min(r.qlen, r.slen)))
    lid = {}
    for ln in open(R + "/inverted_junction/lsr_allvsall.m8"):
        f = ln.split("\t")
        k = tuple(sorted(f[:2])); lid[k] = max(lid.get(k, 0), float(f[2]))
    out = []
    for unit in ("LSR", "cargo"):                       # arms of the same kind, in two different elements
        U = A[(A.unit == unit) & (A.lsr_protein != "")]
        for (a, ra), (b, rb) in itertools.combinations(zip(U.id, U.rec), 2):
            v = lid.get(tuple(sorted((prot[ra], prot[rb]))), 0.0)
            h = hit.get(tuple(sorted((a, b))))
            bn = next(n for n, lo, hi in BINS if lo <= v < hi)
            out.append(dict(unit=unit, arm_a=a, arm_b=b, lsr_aa_identity=v if v else "", lsr_identity_bin=bn,
                            arm_identity=h[0] if h else "", arm_cov_of_shorter=round(h[1], 3) if h else "",
                            same_arm=int(bool(h) and h[0] >= MIN_PID and h[1] >= MIN_COV)))
    P = pd.DataFrame(out)
    P.to_csv(S + "/pairs.csv", index=False)
    g = P.groupby(["unit", "lsr_identity_bin"]).same_arm.agg(["size", "sum"]).reindex(
        [(u, b[0]) for u in ("LSR", "cargo") for b in BINS])
    g.columns = ["pairs", "pairs_same_arm"]
    g["percent_same_arm"] = (100 * g.pairs_same_arm / g.pairs).round(2)
    g.to_csv(S + "/bins.csv")
    A, Aall = A[A.unit == "LSR"], A
    ov = A[A.outer_copy_nt_in_lsr_cds != ""].outer_copy_nt_in_lsr_cds.astype(int)
    pd.DataFrame([("lsr_unit_arms", len(A)), ("cargo_unit_arms", int((Aall.unit == "cargo").sum())),
                  ("arms_in_pairs", int((A.lsr_protein != "").sum())), ("pairs", int((P.unit == "LSR").sum())),
                  ("pairs_cargo", int((P.unit == "cargo").sum())),
                  ("outer_copy_in_lsr_cds_ge30nt", int((ov >= 30).sum())), ("outer_copy_tested", len(ov)),
                  ("outer_copy_overlap_median_nt", float(ov.median())), ("arm_len_median", float(A.arm_len.median()))],
                 columns=["item", "value"]).to_csv(S + "/summary.csv", index=False)
    print(g.to_string()); print(open(S + "/summary.csv").read())


def plot():
    S = OUT + "/source_data"
    G = pd.read_csv(S + "/bins.csv")
    g, c = (G[G.unit == u].set_index("lsr_identity_bin") for u in ("LSR", "cargo"))
    T = dict(pd.read_csv(S + "/summary.csv").values)
    plt.rcParams.update({"font.size": 6.5, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    fig = plt.figure(figsize=(89 / 25.4, 78 / 25.4))
    # a: where the arm is
    ax = fig.add_axes([0.03, 0.80, 0.94, 0.19]); ax.set_xlim(0, 100); ax.set_ylim(0, 10); ax.axis("off")
    ax.plot([1, 60], [4, 4], color=GREY, lw=0.8); ax.plot([60, 96], [4, 4], color=GREY, lw=0.8, ls=(0, (2, 2)))
    ax.add_patch(FancyArrow(50, 4, -47, 0, width=2.2, head_width=2.2, head_length=4, length_includes_head=True,
                            fc="#D55E00", ec="none"))
    ax.text(28, 4, "LSR gene", ha="center", va="center", color="w", fontsize=6)
    for x, d in ((6, 1), (58, -1)):                      # the two copies of the arm, inverted
        ax.add_patch(Polygon([[x, 6.3], [x, 9.3], [x + 6 * d, 7.8]] if d == 1 else [[x + 6, 6.3], [x + 6, 9.3], [x, 7.8]],
                             fc=BLUE, ec="none"))
    for x0, d in ((65, 1), (90, -1)):                   # the cargo unit's own arm, a different sequence
        ax.add_patch(Polygon([[x0, 6.3], [x0, 9.3], [x0 + 6, 7.8]] if d == 1 else [[x0 + 6, 6.3], [x0 + 6, 9.3], [x0, 7.8]],
                             fc=ORANGE, ec="none"))
    ax.plot([64.5, 64.5], [2, 6], color="k", lw=0.8)
    ax.text(3, 0.3, "arm, outer copy:\ninside the 3' end of the LSR gene", ha="left", va="top", fontsize=5.5, color=BLUE)
    ax.text(64.5, 1.6, "internal site", ha="center", va="top", fontsize=5.5)
    ax.text(81, 4.6, "cargo unit", ha="center", va="bottom", fontsize=5.5, color=GREY)
    ax.text(81, 0.3, "its own arm", ha="center", va="top", fontsize=5.5, color=ORANGE)
    # b: same arm vs LSR identity
    bx = fig.add_axes([0.16, 0.16, 0.81, 0.47])
    x = range(len(g))
    for d, k, col, lab in ((-0.2, g, BLUE, "arm of the LSR unit"), (0.2, c, ORANGE, "arm of the cargo unit")):
        bx.bar([i + d for i in x], k.percent_same_arm, color=col, width=0.38, label=lab)
        for i, r in enumerate(k.itertuples()):
            bx.text(i + d, r.percent_same_arm + 2, f"{r.pairs_same_arm:,}/\n{r.pairs:,}", ha="center", va="bottom",
                    fontsize=5, color=col, linespacing=0.95)
    bx.legend(frameon=False, fontsize=6, loc="upper right", handlelength=1, borderpad=0)
    bx.set_xticks(list(x)); bx.set_xticklabels(["≥ 95", "80-95", "60-80", "40-60", "< 40 or\nno homology"])
    bx.set_xlabel("Amino-acid identity of the two LSRs (%)")
    bx.set_ylabel("Pairs of elements with\nthe same arm (%)")
    bx.set_ylim(0, 112); bx.set_yticks([0, 25, 50, 75, 100])
    for s in ("top", "right"):
        bx.spines[s].set_visible(False)
    bx.tick_params(length=2, width=0.5)
    fig.text(0.03, 0.985, "a", fontsize=8, fontweight="bold", va="top")
    fig.text(0.03, 0.68, "b", fontsize=8, fontweight="bold", va="top")
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/Fig_lsr_arm_vs_lsr.{ext}", dpi=300)
    open(OUT + "/README.md", "w").write(f"""# The inverted repeat of the LSR unit follows the LSR, that of the cargo unit does not

Caption: a, A two-unit element: each unit is bounded by its own inverted repeat (arm; LSR unit blue, cargo unit orange).
The outer copy of the LSR unit's arm lies inside the 3' end of the LSR gene ({int(T['outer_copy_in_lsr_cds_ge30nt'])} of {int(T['outer_copy_tested'])} elements, median overlap {T['outer_copy_overlap_median_nt']:.0f} nt of a
median arm of {T['arm_len_median']:.0f} bp), the inner copy is its reverse complement at the internal site. b, Share of
element pairs whose arms of the same kind are the same sequence (blastn identity >= {MIN_PID:.0f} % over >= {MIN_COV:.0%} of the shorter
arm), by the amino-acid identity of their LSRs; numbers = pairs with the same arm / pairs (LSR unit: {int(T['pairs']):,} pairs of
{int(T['arms_in_pairs'])} arms; cargo unit: {int(T['pairs_cargo']):,} pairs of {int(T['cargo_unit_arms'])} arms). Pairs are not independent observations (one element is in many pairs): no test is given.

Elements: {int(T['lsr_unit_arms'])} elements with a called LSR-unit arm, {int(T['cargo_unit_arms'])} with a called cargo-unit arm (strict call, LSR unit known); the three
hand-corrected elements have no arm coordinates and are not included.
Source data: source_data/arms.csv (one row per arm, with its sequence), pairs.csv (one row per pair), bins.csv (the bars),
summary.csv. Script: bench/plot_lsr_arm_vs_lsr.py (definitions in its docstring). Command: COMMAND.txt.
""")
    open(OUT + "/COMMAND.txt", "w").write("/home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_lsr_arm_vs_lsr.py --build\n")
    os.makedirs(REPO + "/source_data", exist_ok=True)
    for f in ("Fig_lsr_arm_vs_lsr.pdf", "Fig_lsr_arm_vs_lsr.png", "README.md", "COMMAND.txt"):
        shutil.copy(f"{OUT}/{f}", REPO)
    for f in os.listdir(S):
        shutil.copy(f"{S}/{f}", REPO + "/source_data")
    print("saved", OUT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true")
    a = ap.parse_args()
    if a.build:
        build()
    plot()
