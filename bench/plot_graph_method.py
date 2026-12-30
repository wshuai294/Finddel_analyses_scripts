"""The read-threaded junction graph (finddel/graph.py): a flowchart of the method (graph_method.pdf, the pipeline of
six steps with a small illustration beside each) and the method on two worked sites (graph_method_example.pdf).

`--build` (env finddel) simulates the two sites, maps the reads, runs the graph's own candidate builder, fit matrix
and exact selection, and writes the source data; the default run (env sv_bench) reads ONLY the source data and
draws the figure. Site 1 is M72's geometry (4_C DEL_188): an IS copy of the host inserted at X, read either as the
insertion of the IS at X or as a deletion from X to the IS copy. Site 2 is M78's (258_L): two deletions A and B
carried together by a relative haplotype, B also carried alone.

Usage: python bench/plot_graph_method.py --build --out-dir /groups/banfield/projects/multienv/findel/bench/figures/graph_method
       python bench/plot_graph_method.py --out-dir /groups/banfield/projects/multienv/findel/bench/figures/graph_method
"""
from __future__ import annotations

import argparse
import csv
import os
import random
import subprocess
import tempfile

FINDDEL = "#0072B2"     # Finddel's fixed colour (Okabe-Ito blue)
OKABE = dict(orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442", blue="#0072B2", verm="#D55E00",
             purple="#CC79A7", black="#000000", grey="#999999")


# ------------------------------------------------------------------------------------------------------ build
def _rand(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _err(seq, rng, n=4):
    s = list(seq)
    for _ in range(n):
        i = rng.randrange(len(s))
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def _reads_of(hap, around, rng, n, prefix, length):
    out = {}
    for k in range(n):
        st = max(around - 1500 - rng.randrange(length - 3000), 0)
        out[f"{prefix}{k}"] = _err(hap[st:st + length], rng)
    return out


def _mapped(d, ref, reads):
    import pysam
    with open(os.path.join(d, "ref.fa"), "w") as fh:
        fh.write(">c1\n" + "\n".join(ref[i:i + 80] for i in range(0, len(ref), 80)) + "\n")
    pysam.faidx(os.path.join(d, "ref.fa"))
    with open(os.path.join(d, "reads.fa"), "w") as fh:
        fh.write("".join(f">{k}\n{v}\n" for k, v in reads.items()))
    p1 = subprocess.run(["minimap2", "-ax", "map-hifi", "-Y", "--MD", os.path.join(d, "ref.fa"), os.path.join(d, "reads.fa")],
                        capture_output=True, check=True)
    subprocess.run(["samtools", "sort", "-o", os.path.join(d, "reads.bam"), "-"], input=p1.stdout, capture_output=True, check=True)
    pysam.index(os.path.join(d, "reads.bam"))
    return os.path.join(d, "ref.fa"), os.path.join(d, "reads.bam")


def _row(**kw):
    base = dict(contig="c1", type="DEL", start=0, end=0, size=0, ins_size=0, support=2, support_l=1, support_r=1,
                reads="", id_median=0.999, id_min=0.995, refine_status="unique", refine_note="", refine_tail="", alt_seq="", edge=0)
    base.update(kw)
    return base


def _site_block(d):
    """Site 1 (M72): the host carries one IS copy at 50001-51500; the donor has the same IS inserted after X = 20000."""
    from finddel.vcf_out import _seq_id
    rng = random.Random(6)
    ref = _rand(70000, rng)
    is_seq = _rand(1500, rng)
    ref = ref[:50000] + is_seq + ref[50000:]
    X = 20000
    donor = ref[:X] + is_seq + ref[X:]
    reads = _reads_of(donor, X + 750, rng, 6, "car", 6000)
    for k in range(3):                                                    # reads that END inside the IS: fit both readings
        reads[f"tie{k}"] = _err(donor[X - 2500 - 300 * k: X + 900 + 100 * k], rng)
    reads.update(_reads_of(ref, X, rng, 4, "ref", 6000))
    ref_fa, bam = _mapped(d, ref, reads)
    ins = os.path.join(d, "ins.fa")
    open(ins, "w").write(f">c1:{X}-{X} INS\n{is_seq}\n")
    car = ",".join(k for k in reads if k.startswith("car"))
    rows = [_row(type="INS", start=X, end=X, size=1500, ins_size=1500, support=8, alt_seq=_seq_id(is_seq), reads=car),
            _row(type="DEL", start=X + 1, end=50000, size=50000 - X, support=3, reads=car)]
    geometry = dict(X=X, block_start=50001, block_end=51500, block_len=1500, contig_len=len(ref))
    return ref_fa, bam, [ins], rows, geometry, {"INS": "INS", "DEL": "DEL"}


def _site_compound(d):
    """Site 2 (M78): deletions A (30001-30200) and B (33001-33300) on one relative haplotype; B alone on another."""
    rng = random.Random(5)
    ref = _rand(80000, rng)
    hapAB = ref[:30000] + ref[30200:33000] + ref[33300:]
    hapB = ref[:33000] + ref[33300:]
    reads = _reads_of(hapAB, 31500, rng, 3, "ab", 9000)
    reads.update(_reads_of(hapB, 33000, rng, 6, "b", 8000))
    reads.update(_reads_of(ref, 31500, rng, 4, "ref", 9000))
    ref_fa, bam = _mapped(d, ref, reads)
    ab = ",".join(k for k in reads if k.startswith("ab"))
    b = ",".join(k for k in reads if k.startswith("b"))
    rows = [_row(type="DEL", start=30001, end=30200, size=200, support=3, reads=ab),
            _row(type="DEL", start=33001, end=33300, size=300, support=9, reads=ab + "," + b)]
    geometry = dict(A=(30001, 30200), B=(33001, 33300), contig_len=len(ref))
    return ref_fa, bam, None, rows, geometry, {"A": "A", "B": "B"}


def build(out_dir: str):
    import numpy as np
    import pandas as pd
    import pysam
    from finddel.graph import (MARGIN, _any_cross, build_candidates, evaluate_choice, fetch_reads, fit_matrix, select,
                              _tails_resolver, _row_junctions)
    from finddel.refine import _ins_resolver
    from finddel.vcf_out import _seqs_from_fasta
    os.makedirs(out_dir, exist_ok=True)
    fits_rows, walk_rows, read_rows, choice_rows = [], [], [], []
    for site, builder in (("block", _site_block), ("compound", _site_compound)):
        with tempfile.TemporaryDirectory() as d:
            ref_fa, bam_path, ins_fastas, rows, geometry, labels = builder(d)
            df = pd.DataFrame(rows)
            fa = pysam.FastaFile(ref_fa)
            bam = pysam.AlignmentFile(bam_path)
            clen = {c: fa.get_reference_length(c) for c in fa.references}
            reach = 9000
            F = reach + MARGIN
            ins_of = _ins_resolver(df, ins_fastas)
            _, partial, _ = _seqs_from_fasta(ins_fastas) if ins_fastas else ({}, {}, {})
            tails_of = _tails_resolver(df, partial, bam, clen)
            comp = list(df.index)
            cands, untested, _ = build_candidates(df, comp, fa, "c1", clen["c1"], F, ins_of, tails_of, 2, bam=bam)
            assert not untested, untested
            row_j = {i: _row_junctions(str(df.at[i, "type"]), int(df.at[i, "start"]), int(df.at[i, "end"])) for i in comp}
            junctions = sorted({p for v in row_j.values() for p in v})
            reads = fetch_reads(bam, "c1", junctions, clen["c1"])
            names, E, D, XJ, cross_ids, _marks = fit_matrix(cands, reads)
            informative = np.array([any((ri, ci) in cross_ids for ci in range(len(cands))) for ri in range(len(names))])
            keep = np.where(informative & np.isfinite(D).any(axis=1))[0]
            E, D = E[keep], D[keep]
            XJ = [x[keep] for x in XJ]
            X = _any_cross(XJ, len(keep))
            weights = np.array([c.weight for c in cands])
            chosen, support, proven = select(E, D, XJ, weights, 2)
            walk_label = {}
            for ci, c in enumerate(cands):
                if c.ref:
                    walk_label[ci] = "reference"
                else:
                    walk_label[ci] = " + ".join(labels[str(df.at[r, "type"])] if site == "block" else labels["A" if r == 0 else "B"]
                                                for r in c.rows)
            for ci, c in enumerate(cands):
                walk_rows.append(dict(site=site, walk=walk_label[ci], column=ci, rows=";".join(str(r) for r in c.rows),
                                      n_ops=c.n_ops, weight=round(c.weight, 3), chosen=int(ci in chosen),
                                      exclusive_support=support.get(ci, 0) if ci in chosen else ""))
            for k_, ri in enumerate(keep):
                a = reads[names[ri]][0]                  # the primary
                # the read's segments in read coordinates: host (aligned), ins (CIGAR insertion >= 50 bp or soft clip)
                segs, q = [], 0
                for op, ln in a.cigartuples:
                    if op in (0, 7, 8):
                        segs.append((q, q + ln, "host")); q += ln
                    elif op == 1:
                        segs.append((q, q + ln, "ins" if ln >= 50 else "host")); q += ln
                    elif op == 4:
                        segs.append((q, q + ln, "ins")); q += ln
                merged = []
                for st, en, kind in segs:
                    if merged and merged[-1][2] == kind:
                        merged[-1] = (merged[-1][0], en, kind)
                    else:
                        merged.append((st, en, kind))
                read_rows.append(dict(site=site, read=names[ri], ref_start=a.reference_start + 1, ref_end=a.reference_end,
                                      segments=";".join(f"{st}-{en}:{kind}" for st, en, kind in merged), length=a.query_length))
                for ci in range(len(cands)):
                    fits_rows.append(dict(site=site, read=names[ri], walk=walk_label[ci], column=ci,
                                          fits=int(np.isfinite(D[k_, ci])), explained=int(E[k_, ci]) if np.isfinite(D[k_, ci]) else "",
                                          edits=int(D[k_, ci]) if np.isfinite(D[k_, ci]) else "", crosses=int(X[k_, ci])))
            # every choice of walks, for the objective panel
            import itertools
            C = len(cands)
            for k in range(C):
                for comb in itertools.combinations(range(1, C), k):
                    S = [0] + list(comb)
                    cost, feas, sup = evaluate_choice(S, E, D, XJ, weights, 2)
                    choice_rows.append(dict(site=site, choice=" , ".join(walk_label[c] for c in S), columns=";".join(map(str, S)),
                                            cost=round(cost, 4), feasible=int(feas), chosen=int(sorted(S) == sorted(chosen)),
                                            supports=";".join(f"{walk_label[c]}={sup[c]}" for c in S if c != 0)))
            for k, v in geometry.items():
                walk_rows.append(dict(site=site, walk=f"geometry:{k}", column="", rows="", n_ops="", weight="", chosen="",
                                      exclusive_support=str(v)))
    for name, rows_ in (("graph_method_source_data.csv", fits_rows), ("graph_method_walks.csv", walk_rows),
                        ("graph_method_reads.csv", read_rows), ("graph_method_choices.csv", choice_rows)):
        with open(os.path.join(out_dir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows_[0].keys()))
            w.writeheader(); w.writerows(rows_)
    print("source data:", os.path.join(out_dir, "graph_method_source_data.csv"))


# ------------------------------------------------------------------------------------------------------- plot
def _read_csv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def plot_example(out_dir: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"})
    fits = _read_csv(os.path.join(out_dir, "graph_method_source_data.csv"))
    walks = _read_csv(os.path.join(out_dir, "graph_method_walks.csv"))
    reads = _read_csv(os.path.join(out_dir, "graph_method_reads.csv"))
    choices = _read_csv(os.path.join(out_dir, "graph_method_choices.csv"))
    geo = {(r["site"], r["walk"][9:]): r["exclusive_support"] for r in walks if r["walk"].startswith("geometry:")}
    walks = [r for r in walks if not r["walk"].startswith("geometry:")]

    fig = plt.figure(figsize=(183 / 25.4, 165 / 25.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 1.0], hspace=0.6, wspace=0.45)
    ax_a = fig.add_subplot(gs[0, 0]); ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0]); ax_d = fig.add_subplot(gs[1, 1])
    ax_e = fig.add_subplot(gs[2, 0]); ax_f = fig.add_subplot(gs[2, 1])
    host_c, is_c, ref_c = OKABE["grey"], OKABE["orange"], OKABE["sky"]

    # ---- a: the junction graph of site 1
    ax = ax_a
    ax.set_xlim(0, 10); ax.set_ylim(0, 6); ax.axis("off")
    ax.set_title("a  The junction graph of one site (M72 geometry)", loc="left")
    X = int(geo[("block", "X")]); bs, be = int(geo[("block", "block_start")]), int(geo[("block", "block_end")])
    # reference segments: host left (ends at X), host middle (X+1 .. block start - 1), the IS block, host right
    segs = [(0.3, 2.4, host_c, f"host ..{X:,}"), (3.0, 5.4, host_c, f"host {X + 1:,}.."),
            (6.0, 7.6, is_c, "IS copy"), (8.2, 9.7, host_c, "host")]
    for x0, x1, col, lab in segs:
        ax.add_patch(FancyBboxPatch((x0, 1.6), x1 - x0, 0.7, boxstyle="round,pad=0.02", fc=col, ec="black", lw=0.6, alpha=0.9))
        ax.text((x0 + x1) / 2, 1.95, lab, ha="center", va="center", fontsize=5.2)
    # reference adjacencies
    for (x0, x1, _, _), (y0, y1, _, _) in zip(segs, segs[1:]):
        ax.annotate("", xy=(y0, 1.95), xytext=(x1, 1.95), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="black"))
    ax.text(5.0, 1.15, "reference adjacencies (default edges)", ha="center", fontsize=6, color="black")
    # variant edges: X -> IS start (shared by both readings), IS end -> X + 1 (insertion reading only)
    ax.add_patch(FancyArrowPatch((2.4, 2.3), (6.0, 2.3), connectionstyle="arc3,rad=-0.45", arrowstyle="-|>", lw=1.1,
                                 color=FINDDEL, mutation_scale=8))
    ax.text(4.2, 3.35, f"J1: host {X:,} | IS start", ha="center", fontsize=6, color=FINDDEL)
    ax.add_patch(FancyArrowPatch((7.6, 1.6), (3.0, 1.6), connectionstyle="arc3,rad=-0.4", arrowstyle="-|>", lw=1.1,
                                 color=OKABE["verm"], mutation_scale=8, linestyle="--"))
    ax.text(5.3, 0.25, f"J2: IS end | host {X + 1:,}  (the reads that return to the host)", ha="center", fontsize=6, color=OKABE["verm"])
    ax.text(0.3, 5.8, "nodes: reference segments and inserted sequence;\nedges: junctions, each with its reads.", fontsize=5.6, va="top")
    ax.text(0.3, 4.95, "Two walks explain J1:  DEL = host..X, IS copy, host after it;\nINS = host..X, IS, host X+1 (J1 then J2). A read is a path;\nthe chosen walks are the fewest that explain every read's path.",
            fontsize=5.6, va="top")

    # ---- b: reads as paths on the two walks of site 1
    ax = ax_b
    ax.set_title("b  Reads as paths: who fits which walk", loc="left")
    rr = [r for r in reads if r["site"] == "block"]
    fb = {(r["read"], r["walk"]): r for r in fits if r["site"] == "block"}
    wl = sorted({r["walk"] for r in fits if r["site"] == "block"}, key=lambda w: (w != "reference", len(w), w))
    order = {"car": 0, "tie": 1, "ref": 2}
    rr.sort(key=lambda r: (order[r["read"][:3]], r["read"]))
    y = 0
    L_max = max(int(r["length"]) for r in rr)
    x_grid = L_max + 900
    for r in rr:
        for seg in r["segments"].split(";"):
            rng_, kind = seg.split(":")
            st, en = (int(v) for v in rng_.split("-"))
            ax.add_patch(Rectangle((st, y - 0.32), en - st, 0.64, fc=is_c if kind == "ins" else host_c, ec="none"))
        ax.text(-150, y, r["read"], ha="right", va="center", fontsize=4.8)
        for j, w in enumerate(wl):
            f = fb[(r["read"], w)]
            x = x_grid + j * 1900
            if f["fits"] == "1" and f["crosses"] == "1":
                ax.plot(x, y, "o", ms=4, color=FINDDEL, mec="black", mew=0.3)
            elif f["fits"] == "1":
                ax.plot(x, y, "o", ms=4, mfc="white", mec=FINDDEL, mew=0.8)
            else:
                ax.plot(x, y, ".", ms=2.5, color=OKABE["grey"])
        y += 1
    for j, w in enumerate(wl):
        ax.text(x_grid + j * 1900, -0.9, "ref" if w == "reference" else w.replace(" + ", "+"), ha="center", va="bottom", fontsize=5.5, rotation=0)
    ax.set_ylim(y - 0.4, -1.3); ax.set_xlim(-2600, x_grid + len(wl) * 1900)
    ax.set_yticks([]); ax.set_xticks([0, 2000, 4000, 6000]); ax.set_xticklabels(["0", "2", "4", "6 kb"], fontsize=5.5)
    ax.set_xlabel("read coordinate; grey = host, orange = the IS\nfilled = fits and crosses a junction, open = fits, dot = no fit", fontsize=5.2, loc="left")
    for s_ in ("top", "right", "left"):
        ax.spines[s_].set_visible(False)

    # ---- c: the fit matrix of site 1
    def matrix(ax, site, title):
        fs = [r for r in fits if r["site"] == site]
        wl = sorted({r["walk"] for r in fs}, key=lambda w: (w != "reference", len(w), w))
        rl = sorted({r["read"] for r in fs}, key=lambda n: (n[:2], n))
        import numpy as np
        M = np.full((len(rl), len(wl)), np.nan)
        for r in fs:
            if r["fits"] == "1":
                M[rl.index(r["read"]), wl.index(r["walk"])] = float(r["edits"]) + (0 if r["crosses"] == "1" else 0.5)
        # colour: fits and crosses = Finddel blue, fits without crossing = light, no fit = white
        img = np.zeros(M.shape + (3,)) + 1.0
        for i in range(len(rl)):
            for j in range(len(wl)):
                if not np.isnan(M[i, j]):
                    img[i, j] = (0.33, 0.55, 0.8) if M[i, j] % 1 == 0 else (0.82, 0.88, 0.95)
        ax.imshow(img, aspect="auto", interpolation="nearest")
        for i in range(len(rl)):
            for j in range(len(wl)):
                if not np.isnan(M[i, j]):
                    ax.text(j, i, f"{int(M[i, j])}", ha="center", va="center", fontsize=5,
                            color="white" if M[i, j] % 1 == 0 else "black")
        ax.set_xticks(range(len(wl))); ax.set_xticklabels([w.replace(" + ", "\n+ ") for w in wl], fontsize=5.5)
        ax.set_yticks(range(len(rl))); ax.set_yticklabels(rl, fontsize=4.8)
        ax.set_title(title, loc="left")
        ws = [r for r in walks if r["site"] == site]
        for j, w in enumerate(wl):
            row = next(r for r in ws if r["walk"] == w)
            lab = "chosen" if row["chosen"] == "1" else "not chosen"
            sup = f"\nexclusive {row['exclusive_support']}" if row["chosen"] == "1" and row["walk"] != "reference" else ""
            ax.text(j, len(rl) - 0.3, lab + sup, ha="center", va="top", fontsize=5.5,
                    color=FINDDEL if row["chosen"] == "1" else OKABE["verm"], fontweight="bold")
        ax.set_ylim(len(rl) + 0.9, -0.6)
        ax.tick_params(length=0)
    matrix(ax_c, "block", "c  Site 1: edits per read and walk")
    matrix(ax_e, "compound", "e  Site 2 (M78): A and B on one haplotype")

    # ---- d / f: the objective over every choice
    def objective(ax, site, title):
        ch = [r for r in choices if r["site"] == site]
        ch.sort(key=lambda r: float(r["cost"]))
        labels = [r["choice"].replace("reference , ", "").replace("reference", "(reference only)") for r in ch]
        costs = [float(r["cost"]) for r in ch]
        cols = [FINDDEL if r["chosen"] == "1" else (OKABE["grey"] if r["feasible"] == "1" else "white") for r in ch]
        ax.barh(range(len(ch)), costs, color=cols, edgecolor="black", lw=0.5)
        for i, r in enumerate(ch):
            ax.text(costs[i] + 0.05, i, ("chosen; " if r["chosen"] == "1" else "") + ("feasible" if r["feasible"] == "1" else "infeasible") +
                    (f"; support {r['supports'].replace(';', ', ')}" if r["supports"] else ""), va="center", fontsize=4.8)
        ax.set_yticks(range(len(ch))); ax.set_yticklabels([l.replace(" , ", " ; ") for l in labels], fontsize=5)
        ax.invert_yaxis(); ax.set_xlabel("objective = walks + (1/min support + 0.02) per unexplained read\n+ 1e-6 per edit or unexplained base (dark cells: the read crosses a junction)", fontsize=5.2)
        ax.set_xlim(0, max(costs) * 2.4)
        ax.set_title(title, loc="left")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    objective(ax_d, "block", "d  Site 1: every choice of walks, its cost")
    objective(ax_f, "compound", "f  Site 2: the compound walk and B alone")
    fig.text(0.01, 0.005, "Generators (big-events clusters, extend walks, translocation pass, M78 groups) propose the walks; "
                          "the graph decides. Walk weight 1 + 0.001 per operation; min support 2.", fontsize=5.5)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"graph_method_example.{ext}"), dpi=300, bbox_inches="tight")
    print("figure:", os.path.join(out_dir, "graph_method_example.pdf"))
    for site in ("block", "compound"):
        ws = [r for r in walks if r["site"] == site and r["chosen"] == "1" and r["walk"] != "reference"]
        print(f"  {site}: chosen walks", "; ".join(f"{r['walk']} (exclusive {r['exclusive_support']})" for r in ws))


# -------------------------------------------------------------------------------------------------- flowchart
STEPS = [
    ("1  Input", "candidate records of a contig",
     "rows from the generators (big-events clusters, extend walks,\nthe translocation pass, M78 groups): DEL / INS / REP / INV /\nDUP, pairs and one-sided clips; the reference; the inserted\nsequences; the BAM",
     "finddel refine (finddel/graph.py)"),
    ("2  Components", "rows a read can connect",
     "two rows are linked when a junction of one lies within one\nread's reach of a junction of the other (99th percentile read\nlength); a component wider than 30 rows is cut at its widest\ngaps; components are decided independently",
     "graph.components"),
    ("3  Graph and walks", "nodes, edges, candidate walks",
     "nodes = reference segments and inserted sequences, edges =\njunctions; walks = the reference, every row's own walk (full\nallele, junction forms beyond 2F, one-sided forms from tails),\ncompound walks named by the reads' own paths, by shared reads\nand by M78 groups; identical strings collapse",
     "graph.build_candidates"),
    ("4  Reads as paths", "every read against every walk",
     "reads at a junction +- 200 bp (<= 500 per junction) fitted to\nevery walk within reach: edlib within the read's own error\nbudget, minimap2 rescue (an indel run >= 50 bp away from every\njunction is another event); every unaligned base counts; a fit\ncounts only where the read crosses a junction of the walk",
     "graph.fit_matrix"),
    ("5  Exact selection", "the fewest walks that explain the reads",
     "objective = walks (+ 0.001 per operation) + (1 / min support\n+ 0.02) per unexplained read + 1e-6 per edit; constraint: every\nchosen walk has >= min support crossing reads (a read tied between\nwalks counts for each junction all the tied walks hold, else for\nnone); branch\nand bound from a greedy start, exact within the node budget",
     "graph.select"),
    ("6  Output", "one decision per record",
     "selected / duplicate (reads went to a chosen walk of the same\nkind at the same junctions) / unsupported; HAP groups from the\nchosen compound walks; INFO GRAPH_SUPPORT / GRAPH_REF /\nGRAPH_OTHER / GRAPH_AF / GRAPH_STATUS; unsupported and\nduplicate records leave the VCF",
     "graph.decide_table, vcf_out"),
]


def plot_flowchart(out_dir: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle, Circle
    plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"})
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "graph_method_steps.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["step", "title", "subtitle", "what", "code"])
        for t, sub, what, code in STEPS:
            w.writerow([t.split()[0], t[3:], sub, what.replace("\n", " "), code])
    fig = plt.figure(figsize=(183 / 25.4, 240 / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
    n = len(STEPS)
    top, bottom = 97, 3
    h = (top - bottom) / n
    box_x, box_w = 2, 55
    ill_x, ill_w = 61, 37
    grey, orange, blue, verm, green = OKABE["grey"], OKABE["orange"], FINDDEL, OKABE["verm"], OKABE["green"]
    for k, (title, sub, what, code) in enumerate(STEPS):
        y1 = top - k * h; y0 = y1 - h + 1.6
        ax.add_patch(FancyBboxPatch((box_x, y0), box_w, y1 - y0, boxstyle="round,pad=0,rounding_size=1.2",
                                    fc="#F3F6FA" if k % 2 == 0 else "white", ec=blue, lw=1.0))
        ax.text(box_x + 1.5, y1 - 1.4, title, fontsize=8.5, fontweight="bold", color=blue, va="top")
        ax.text(box_x + 1.5, y1 - 3.9, sub, fontsize=7, style="italic", va="top")
        ax.text(box_x + 1.5, y1 - 6.1, what, fontsize=6.2, va="top", linespacing=1.25)
        ax.text(box_x + box_w - 1.2, y0 + 0.8, code, fontsize=5.5, color=grey, ha="right", va="bottom", family="monospace")
        if k < n - 1:
            ax.add_patch(FancyArrowPatch((box_x + box_w / 2, y0), (box_x + box_w / 2, y0 - 1.6 + 0.15),
                                         arrowstyle="-|>", mutation_scale=9, lw=1.0, color=blue))

    def panel(k):
        y1 = top - k * h; y0 = y1 - h + 1.6
        return y0 + 1.0, y1 - 1.0

    # 1: the records table
    y0, y1 = panel(0)
    rows = [("DEL", "x..y", grey), ("INS", "x | seq", orange), ("REP", "x..y | seq", orange), ("BND", "x | tail", grey)]
    for i, (t, c, col) in enumerate(rows):
        yy = y1 - 1.1 - i * 2.0
        ax.add_patch(Rectangle((ill_x, yy - 0.75), 6, 1.6, fc=col, ec="none", alpha=0.85))
        ax.text(ill_x + 0.5, yy, t, fontsize=5.5, va="center", color="white" if col == grey else "black")
        ax.text(ill_x + 7, yy, c, fontsize=5.5, va="center", family="monospace")
    ax.text(ill_x + 20, y1 - 1.1, "+ reference\n+ inserted sequences\n+ reads (BAM)", fontsize=5.8, va="top", linespacing=1.3)
    ax.text(ill_x, y0 + 0.2, "every record is a hypothesis; none is believed yet", fontsize=5.5, color=grey)

    # 2: junctions on a line, bracketed into components
    y0, y1 = panel(1)
    yl = (y0 + y1) / 2 + 1.2
    ax.plot([ill_x, ill_x + ill_w], [yl, yl], color="black", lw=0.8)
    js = [2, 5, 7, 16, 19, 29, 31, 34]
    comps = [(0, 3), (3, 5), (5, 8)]
    for j in js:
        ax.plot([ill_x + j, ill_x + j], [yl - 0.8, yl + 0.8], color=verm, lw=1.2)
    for a_, b_ in comps:
        xa, xb = ill_x + js[a_] - 1, ill_x + js[b_ - 1] + 1
        ax.plot([xa, xa, xb, xb], [yl + 2.0, yl + 2.7, yl + 2.7, yl + 2.0], color=blue, lw=0.9)
    ax.text(ill_x + 10, yl + 3.1, "component", fontsize=5.5, color=blue, ha="center")
    ax.annotate("", (ill_x + 16, yl - 1.7), (ill_x + 7, yl - 1.7), arrowprops=dict(arrowstyle="<->", lw=0.7, color=grey))
    ax.text(ill_x + 11.5, yl - 2.4, "> one read's reach: cut", fontsize=5.3, ha="center", va="top", color=grey)
    ax.text(ill_x, y0 + 0.2, "junction (red); rows closer than a read link", fontsize=5.5, color=grey)

    # 3: the graph of one site
    y0, y1 = panel(2)
    yg = y1 - 4.6
    nodes = [("host ..X", grey, ill_x, 8.5), ("host X+1..", grey, ill_x + 10, 8.5), ("IS copy", orange, ill_x + 20, 7), ("host", grey, ill_x + 28.5, 6)]
    for lab, col, xx, ww in nodes:
        ax.add_patch(Rectangle((xx, yg - 1.1), ww, 2.2, fc=col, ec="black", lw=0.6, alpha=0.9))
        ax.text(xx + ww / 2, yg, lab, fontsize=5.4, ha="center", va="center")
    for xx, ww in [(ill_x, 8.5), (ill_x + 10, 8.5), (ill_x + 20, 7)]:
        ax.add_patch(FancyArrowPatch((xx + ww, yg), (xx + ww + 1.5, yg), arrowstyle="-|>", mutation_scale=6, lw=0.6, color="black"))
    ax.add_patch(FancyArrowPatch((ill_x + 8.5, yg + 1.1), (ill_x + 20.5, yg + 1.1), connectionstyle="arc3,rad=-0.4",
                                 arrowstyle="-|>", mutation_scale=7, lw=1.1, color=blue))
    ax.text(ill_x + 14.5, yg + 3.6, "J1: host X | IS start", fontsize=5.3, color=blue, ha="center")
    ax.add_patch(FancyArrowPatch((ill_x + 26.5, yg - 1.1), (ill_x + 10.5, yg - 1.1), connectionstyle="arc3,rad=-0.4",
                                 arrowstyle="-|>", mutation_scale=7, lw=1.1, color=verm, ls="--"))
    ax.text(ill_x + 18.5, yg - 2.9, "J2: IS end | host X+1", fontsize=5.3, color=verm, ha="center", va="top")
    ax.text(ill_x, y0 + 1.3, "walks: reference; DEL = J1 then host after the copy; INS = J1 then J2;\ncompound = the operations of two rows on one path",
            fontsize=5.3, va="bottom", linespacing=1.2)
    ax.text(ill_x, y0 + 0.2, "nodes = segments, edges = junctions with their reads", fontsize=5.5, color=grey)

    # 4: the fit matrix
    y0, y1 = panel(3)
    walks4 = ["ref", "DEL", "INS", "INS+DEL"]
    reads4 = [("carrier", (0, 0, 1, 0)), ("tie", (0, 1, 1, 1)), ("reference", (2, 0, 0, 0)), ("other event", (0, 0, 0, 0))]
    x0 = ill_x + 10
    for c, wlab in enumerate(walks4):
        ax.text(x0 + c * 5.5, y1 - 0.3, wlab, fontsize=5.3, ha="center", va="top")
    for r, (rl, cells) in enumerate(reads4):
        yy = y1 - 2.4 - r * 1.8
        ax.text(x0 - 1.5, yy, rl, fontsize=5.3, ha="right", va="center")
        for c, v in enumerate(cells):
            xx = x0 + c * 5.5
            if v == 1:
                ax.add_patch(Circle((xx, yy), 0.65, fc=blue, ec="none"))
            elif v == 2:
                ax.add_patch(Circle((xx, yy), 0.65, fc="white", ec=blue, lw=0.9))
            else:
                ax.add_patch(Circle((xx, yy), 0.28, fc=grey, ec="none"))
    ax.text(ill_x, y0 + 1.3, "filled = fits and crosses a junction; open = fits, crosses none (silent);\ndot = no fit within the read's budget",
            fontsize=5.3, va="bottom", linespacing=1.2)
    ax.text(ill_x, y0 + 0.2, "a tie between two walks counts for neither", fontsize=5.5, color=grey)

    # 5: the objective over choices
    y0, y1 = panel(4)
    choices = [("INS", 1.0, True, "support 9"), ("DEL", 4.1, False, "support 3"), ("INS ; DEL", 2.0, None, "DEL 0: infeasible"),
               ("reference only", 4.7, False, "9 reads unexplained")]
    bx = ill_x + 13; bw_max = 16
    for i, (lab, val, ok, note) in enumerate(choices):
        yy = y1 - 1.3 - i * 2.1
        fc = blue if ok else ("white" if ok is None else grey)
        ax.add_patch(Rectangle((bx, yy - 0.75), val / 6 * bw_max, 1.5, fc=fc, ec="black" if ok is None else "none", lw=0.5))
        ax.text(bx - 0.8, yy, lab, fontsize=5.3, ha="right", va="center")
        ax.text(bx + val / 6 * bw_max + 0.6, yy, note, fontsize=5, va="center", color=grey)
    ax.text(ill_x, y0 + 1.6, "every choice of walks has a cost; infeasible = a chosen walk below min support", fontsize=5.3, va="bottom")
    ax.text(ill_x, y0 + 0.2, "the chosen set is the minimum (blue)", fontsize=5.5, color=grey)

    # 6: the output
    y0, y1 = panel(5)
    outs = [("INS  x", "selected", blue), ("DEL  x..y", "unsupported: reads went to INS", verm), ("INS  x (2nd row)", "duplicate: same walk", grey),
            ("DEL A + DEL B", "selected, HAP=H1", green)]
    for i, (rec, st, col) in enumerate(outs):
        yy = y1 - 1.3 - i * 2.2
        ax.add_patch(Rectangle((ill_x, yy - 0.8), 11, 1.7, fc="white", ec=col, lw=0.9))
        ax.text(ill_x + 0.5, yy, rec, fontsize=5.3, va="center", family="monospace")
        ax.text(ill_x + 12, yy, st, fontsize=5.3, va="center", color=col)
    ax.text(ill_x, y0 + 0.2, "VCF: INFO GRAPH_*; unsupported / duplicate rows dropped", fontsize=5.5, color=grey)

    fig.text(0.02, 0.008, "The read-threaded junction graph: generators propose, the graph decides. Walk weight 1 + 0.001 per operation; "
                          "min support 2; a hub longer than every read cuts a component (no read crosses it).", fontsize=5.5)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"graph_method_flowchart.{ext}"), dpi=300, bbox_inches="tight")
    print("flowchart:", os.path.join(out_dir, "graph_method_flowchart.pdf"), "steps:", os.path.join(out_dir, "graph_method_steps.csv"))


# ------------------------------------------------------------------------------------------------------ graph
# The worked locus of graph_method.pdf: four breakpoints cut a contig into five segments S1-S5, the clipped tails
# add one novel segment N; the reads are the edges. Every table below is written as source data.
NODES = [("S1", "reference", 0, 20), ("S2", "reference", 20, 40), ("S3", "reference", 40, 60), ("S4", "reference", 60, 80),
         ("S5", "reference", 80, 100), ("N", "novel (clipped tails)", -1, -1)]
EDGES = [  # (from, to, reads, kind); "S4-" is S4 read on the minus strand
    ("S1", "S2", 10, "reference"), ("S2", "S3", 7, "reference"), ("S3", "S4", 9, "reference"), ("S4", "S5", 10, "reference"),
    ("S1", "S3", 5, "junction"), ("S1", "N", 4, "junction"), ("N", "S2", 4, "junction"),
    ("S3", "S4-", 3, "junction"), ("S4-", "S5", 3, "junction"), ("S4", "S4", 2, "junction")]
WALKS = [  # (label, path, type read off the walk)
    ("W0", "S1 S2 S3 S4 S5", "reference"), ("W1", "S1 S3 S4 S5", "DEL S2"), ("W2", "S1 N S2 S3 S4 S5", "INS N"),
    ("W3", "S1 S2 S3 S4- S5", "INV S4"), ("W4", "S1 S2 S3 S4 S4 S5", "DUP S4"), ("W5", "S1 S3 S4- S5", "DEL S2 + INV S4")]
READ_PATHS = [  # (path, reads): a read is a path; it fits a walk when its path is a sub-path of the walk
    ("S1 S2", 10), ("S2 S3", 7), ("S3 S4", 9), ("S4 S5", 10),
    ("S1 S3", 5), ("S1 N S2", 4), ("S3 S4- S5", 3), ("S4 S4 S5", 2), ("S1 S3 S4", 1)]
CHOSEN = {"W0", "W1", "W2", "W3", "W4"}
MU_EPS_FIG = 0.02
OPS = {"W1": 1, "W2": 1, "W3": 1, "W4": 1, "W5": 2}     # operations per walk (weight 1 + 0.001 per operation)


def _subpath(path: str, walk: str) -> bool:
    p, w = path.split(), walk.split()
    return any(w[i:i + len(p)] == p for i in range(len(w) - len(p) + 1))


def plot_graph(out_dir: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle, Circle, Arc
    plt.rcParams.update({"font.size": 7, "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"})
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "graph_method_graph_nodes.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["node", "kind", "ref_start", "ref_end"]); w.writerows(NODES)
    with open(os.path.join(out_dir, "graph_method_graph_edges.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["from", "to", "reads", "kind"]); w.writerows(EDGES)
    with open(os.path.join(out_dir, "graph_method_graph_walks.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["walk", "path", "type", "chosen", "exclusive_reads"])
        for lab, path, t in WALKS:
            excl = sum(n for rp, n in READ_PATHS if _subpath(rp, path) and
                       sum(1 for l2, p2, _ in WALKS if l2 in CHOSEN | {lab} and _subpath(rp, p2)) == 1)
            w.writerow([lab, path, t, int(lab in CHOSEN), excl])
    with open(os.path.join(out_dir, "graph_method_graph_reads.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["read_path", "reads"] + [l for l, _, _ in WALKS])
        for rp, n in READ_PATHS:
            w.writerow([rp, n] + [int(_subpath(rp, p)) for _, p, _ in WALKS])

    col = {"S1": "#999999", "S2": OKABE["sky"], "S3": "#999999", "S4": OKABE["green"], "S5": "#999999", "N": OKABE["orange"]}
    blue, verm, grey = FINDDEL, OKABE["verm"], "#999999"
    kind_col = {"DEL S2": blue, "INS N": OKABE["orange"], "INV S4": verm, "DUP S4": OKABE["green"], "reference": "black",
                "DEL S2 + INV S4": OKABE["purple"]}
    fig = plt.figure(figsize=(183 / 25.4, 140 / 25.4))
    gs = fig.add_gridspec(2, 2, left=0.03, right=0.99, top=0.95, bottom=0.03, hspace=0.3, wspace=0.12, height_ratios=[1, 1])

    def title(ax, t):
        ax.set_title(t, loc="left", fontsize=8, fontweight="bold")

    # a: breakpoints and segments
    ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(-6, 106); ax.set_ylim(-9, 16); ax.axis("off")
    title(ax, "a  Breakpoints cut the contig into segments")
    bps = [20, 40, 60, 80]
    ax.add_patch(Rectangle((0, 0), 100, 1.6, fc="#DDDDDD", ec="black", lw=0.5))
    ax.text(-1, 0.8, "contig", ha="right", va="center", fontsize=6.5)
    for b in bps:
        ax.plot([b, b], [-0.8, 14.5], color=verm, lw=0.8, ls=(0, (3, 2)))
        ax.text(b, 15.2, "b" + str(bps.index(b) + 1), ha="center", fontsize=6, color=verm)
    # reads above: clip, split, gap, reads through
    def bar(x0, x1, y, c="black", lw=1.6):
        ax.plot([x0, x1], [y, y], color=c, lw=lw, solid_capstyle="butt")
    bar(5, 20, 12.5); ax.plot([20, 24], [12.5, 12.5], color=OKABE["orange"], lw=1.6, ls=(0, (1, 1)))     # right clip, novel tail
    bar(15, 20, 10.5); bar(40, 52, 10.5); ax.plot([20, 40], [10.5, 10.5], color=grey, lw=0.5)            # split read over S2
    bar(10, 20, 8.5); ax.plot([20, 40], [8.5, 8.5], color="black", lw=0.5, ls=(0, (2, 2))); bar(40, 48, 8.5)   # CIGAR gap
    bar(50, 60, 6.5); bar(60, 70, 6.5, c=verm)                                                             # split read, partner on minus
    bar(63, 80, 4.5); bar(80, 83, 4.5, c=OKABE["green"]); ax.plot([80, 83], [4.5, 4.5], color=grey, lw=0.5)  # split back to S4 start
    bar(30, 55, 2.9, c=grey, lw=1.2)                                                                        # read through b2
    ax.text(103, 12.5, "clip", fontsize=5.5, va="center"); ax.text(103, 10.5, "split", fontsize=5.5, va="center")
    ax.text(103, 8.5, "gap", fontsize=5.5, va="center"); ax.text(103, 6.5, "split (-)", fontsize=5.5, va="center")
    ax.text(103, 4.5, "split", fontsize=5.5, va="center"); ax.text(103, 2.9, "through", fontsize=5.5, va="center", color=grey)
    # segments below
    edges = [0] + bps + [100]
    for k in range(5):
        n = f"S{k + 1}"
        ax.add_patch(Rectangle((edges[k] + 0.4, -5), edges[k + 1] - edges[k] - 0.8, 2.8, fc=col[n], ec="black", lw=0.5))
        ax.text((edges[k] + edges[k + 1]) / 2, -3.6, n, ha="center", va="center", fontsize=7, fontweight="bold")
    ax.add_patch(Rectangle((14, -8.6), 12, 2.8, fc=col["N"], ec="black", lw=0.5))
    ax.text(20, -7.2, "N", ha="center", va="center", fontsize=7, fontweight="bold")
    ax.text(27, -7.2, "novel, from the clipped tails", fontsize=5.5, va="center")
    ax.text(-1, -3.6, "segments", ha="right", va="center", fontsize=6.5)

    # b: the graph
    ax = fig.add_subplot(gs[0, 1]); ax.set_xlim(-4, 104); ax.set_ylim(-26, 30); ax.axis("off")
    title(ax, "b  The graph: nodes = segments, edges = reads")
    X = {"S1": 8, "S2": 29, "S3": 50, "S4": 71, "S5": 92, "N": 18.5}
    Y = {k: 0 for k in X}; Y["N"] = 16
    W, H = 12, 7
    for n in X:
        ax.add_patch(FancyBboxPatch((X[n] - W / 2, Y[n] - H / 2), W, H, boxstyle="round,pad=0,rounding_size=1.5", fc=col[n], ec="black", lw=0.6))
        ax.text(X[n], Y[n], n, ha="center", va="center", fontsize=7, fontweight="bold")
    def edge(a, b, n, c, rad=0.0, y_off=0.0, side=1):
        xa, xb = X[a] + W / 2 if side == 1 else X[a], X[b] - W / 2 if side == 1 else X[b]
        ya = Y[a] + y_off; yb = Y[b] + y_off
        ax.add_patch(FancyArrowPatch((xa, ya), (xb, yb), connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>",
                                     mutation_scale=7, lw=0.5 + 0.28 * n, color=c, shrinkA=0, shrinkB=0))
    # reference adjacencies
    for a, b, n, k in EDGES:
        if k == "reference":
            edge(a, b, n, "black")
            ax.text((X[a] + X[b]) / 2, 1.6, str(n), ha="center", va="bottom", fontsize=5.5)
    # junction edges: below the row for a deletion and an inversion, above for the insertion and the duplication
    lw = lambda n: 0.5 + 0.28 * n
    ax.add_patch(FancyArrowPatch((X["S1"] + 3, -H / 2), (X["S3"] - 3, -H / 2), connectionstyle="arc3,rad=0.45",
                                 arrowstyle="-|>", mutation_scale=7, lw=lw(5), color=blue))
    ax.text((X["S1"] + X["S3"]) / 2, -15.5, "5", color=blue, fontsize=5.5, ha="center", va="top")
    ax.add_patch(FancyArrowPatch((X["S1"] + 2, H / 2), (X["N"] - 2, Y["N"] - H / 2), arrowstyle="-|>", mutation_scale=7, lw=lw(4), color=OKABE["orange"]))
    ax.add_patch(FancyArrowPatch((X["N"] + 2, Y["N"] - H / 2), (X["S2"] - 2, H / 2), arrowstyle="-|>", mutation_scale=7, lw=lw(4), color=OKABE["orange"]))
    ax.text(9.5, 9.5, "4", color=OKABE["orange"], fontsize=5.5); ax.text(27, 9.5, "4", color=OKABE["orange"], fontsize=5.5)
    # inversion: S3's end joins S4's END (S4 read backwards), S4's START joins S5
    ax.add_patch(FancyArrowPatch((X["S3"] + 3, -H / 2), (X["S4"] + W / 2 - 1.5, -H / 2), connectionstyle="arc3,rad=0.4",
                                 arrowstyle="-|>", mutation_scale=7, lw=lw(3), color=verm))
    ax.add_patch(FancyArrowPatch((X["S4"] - W / 2 + 1.5, -H / 2), (X["S5"] - 3, -H / 2), connectionstyle="arc3,rad=0.4",
                                 arrowstyle="-|>", mutation_scale=7, lw=lw(3), color=verm))
    ax.text(62, -10.5, "3", color=verm, fontsize=5.5, ha="center", va="top"); ax.text(82, -10.5, "3", color=verm, fontsize=5.5, ha="center", va="top")
    ax.text(71, -16.5, "S4 entered at its end, left at its start: minus strand", color=verm, fontsize=5.3, ha="center", va="top")
    # duplication: S4's end joins S4's own start
    ax.add_patch(Arc((X["S4"], H / 2), 9, 9, theta1=0, theta2=180, color=OKABE["green"], lw=lw(2)))
    ax.add_patch(FancyArrowPatch((X["S4"] - 4.5, H / 2 + 1.5), (X["S4"] - 4.5, H / 2 - 0.2), arrowstyle="-|>", mutation_scale=7, lw=lw(2), color=OKABE["green"]))
    ax.text(X["S4"], H / 2 + 5.3, "2", color=OKABE["green"], fontsize=5.5, ha="center", va="bottom")
    ax.text(-3, -24, "edge width = reads; black = reads running through a breakpoint", fontsize=5.5, color=grey)

    # c: walks
    ax = fig.add_subplot(gs[1, 0]); ax.set_xlim(-2, 104); ax.set_ylim(-22, 7 * len(WALKS) + 1); ax.axis("off")
    title(ax, "c  A walk through the graph is a candidate variant")
    bw, bh = 9, 4.2
    for r, (lab, path, t) in enumerate(WALKS):
        y = 7 * (len(WALKS) - 1 - r) + 2
        ax.text(0, y + bh / 2, lab, fontsize=6.5, va="center", fontweight="bold")
        x = 8
        for node in path.split():
            n = node.rstrip("-")
            ax.add_patch(Rectangle((x, y), bw, bh, fc=col[n], ec="black", lw=0.5, hatch="///" if node.endswith("-") else None))
            ax.text(x + bw / 2, y + bh / 2, node.replace("-", "−"), ha="center", va="center", fontsize=6)
            x += bw + 1.2
        ax.text(x + 1, y + bh / 2, t, fontsize=6.3, va="center", color=kind_col[t], fontweight="bold" if lab in CHOSEN else "normal")
    ax.text(0, -1.5, "hatched = segment read on the minus strand; the type is read off the walk, never assumed", fontsize=5.5, color=grey, va="top")

    # d: reads as paths against the walks; the objective over choices; the chosen set and its records
    MU = 1 / 2 + MU_EPS_FIG
    def score(S):
        """(objective, feasible, unexplained, exclusive per walk) of a choice S of walks (W0 always in)."""
        S = ["W0"] + [w for w in S if w != "W0"]
        paths = {lab: p for lab, p, _ in WALKS}
        unexpl, excl = 0, {w: 0 for w in S}
        for rp, n in READ_PATHS:
            fits = [w for w in S if _subpath(rp, paths[w])]
            if not fits:
                unexpl += n
            elif len(fits) == 1:
                excl[fits[0]] += n
        walks = sum(1 + 0.001 * OPS[w] for w in S if w != "W0")
        obj = walks + MU * unexpl
        feasible = all(excl[w] >= 2 for w in S if w != "W0")
        return obj, feasible, unexpl, excl
    SUBSETS = [["W1", "W2", "W3", "W4"], ["W1", "W2", "W3"], ["W1", "W2"], ["W1"], [], ["W2", "W3", "W4", "W5"], ["W1", "W2", "W3", "W4", "W5"]]
    with open(os.path.join(out_dir, "graph_method_graph_choices.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["choice", "objective", "feasible", "unexplained_reads", "exclusive_reads_per_walk"])
        for S in SUBSETS:
            obj, ok, un, ex = score(S)
            w.writerow(["W0 " + " ".join(S), round(obj, 3), int(ok), un, " ".join(f"{k}:{v}" for k, v in ex.items() if k != "W0")])

    # the branch-and-bound tree on this site, traced by the same rules as graph.select: candidates in order of
    # their own reads, include first, bound = walks so far + mu x reads no available candidate explains
    paths = {lab: p for lab, p, _ in WALKS}
    # a compound walk is a candidate only with >= min support reads that fit it better than every member alone
    # (graph.decide_component); W5 has none (its reads are W1's and W3's) and leaves before the search
    order = ["W1", "W2", "W3", "W4"]
    def explained_by(S):
        return sum(n for rp, n in READ_PATHS if any(_subpath(rp, paths[w]) for w in S))
    total = sum(n for _, n in READ_PATHS)
    # greedy start = the incumbent
    inc, inc_cost = [], score([])[0]
    while True:
        best = None
        for w in order:
            if w in inc:
                continue
            c, ok, _, _ = score(inc + [w])
            if ok and c < inc_cost - 1e-9 and (best is None or c < best[0]):
                best = (c, w)
        if best is None:
            break
        inc, inc_cost = inc + [best[1]], best[0]
    events = []            # (depth, bits, kind, value, text)
    found = [None]
    def dfs(k, S, bits):
        rest = order[k:]
        bound = len(S) + MU * (total - explained_by(["W0"] + S + rest))
        if bound >= inc_cost - 1e-9:
            if k == len(order) and set(S) == set(inc):
                events.append((k, bits, "leaf", bound, "feasible", True)); found[0] = S
            else:
                events.append((k, bits, "prune", bound, ""))
            return
        if k == len(order):
            c, ok, un, _ = score(S)
            opt = ok and abs(c - inc_cost) < 1e-9 and found[0] is None
            if opt:
                found[0] = S
            events.append((k, bits, "leaf", c, "feasible" if ok else "infeasible", ) + ((opt,)))
            return
        events.append((k, bits, "node", bound, ""))
        dfs(k + 1, S + [order[k]], bits + "1")
        dfs(k + 1, S, bits + "0")
    dfs(0, [], "")
    with open(os.path.join(out_dir, "graph_method_graph_tree.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["depth", "decisions", "kind", "bound_or_cost", "note"])
        for ev in events:
            w.writerow([ev[0], ev[1], ev[2], round(ev[3], 3), ev[4] if len(ev) > 4 else ""])

    ax = fig.add_subplot(gs[1, 1]); ax.set_xlim(-2, 104); ax.set_ylim(-9, 62); ax.axis("off")
    title(ax, "d  Which walks to keep: an exact search (branch and bound)")
    ax.text(0, 60.5, "minimise  |W| + \u03bc \u00d7 (reads no walk in W explains),  \u03bc = 0.52;  each walk >= 2 own reads",
            fontsize=5.9, va="top")
    ax.text(0, 56.8, f"greedy start W1 W2 W3 W4, cost {inc_cost:.2f} = the incumbent. Left branch = walk in, right = out;\n"
                     "a node shows its lower bound; a branch whose bound reaches the incumbent is cut (x).",
            fontsize=5.6, va="top", color=grey, linespacing=1.25)
    # layout: terminals (cut branches and leaves) spread evenly in search order, inner nodes above their children
    top_y, dy = 46.5, 9.6
    kinds = {ev[1]: ev[2] for ev in events}
    terminals = [ev[1] for ev in events if ev[2] != "node"]
    xs = {}
    step = 92.0 / max(len(terminals) - 1, 1)
    for k, bits in enumerate(terminals):
        xs[bits] = 4.0 + k * step
    for bits in sorted(kinds, key=len, reverse=True):
        if kinds[bits] == "node":
            kids = [b for b in (bits + "1", bits + "0") if b in xs]
            xs[bits] = sum(xs[b] for b in kids) / len(kids)
    def pos(bits):
        return xs[bits], top_y - len(bits) * dy
    for ev in events:
        depth, bits, kind, val = ev[:4]
        x, y = pos(bits)
        if bits:
            px, py = pos(bits[:-1])
            ax.plot([px, x], [py - 1.4, y + 1.4], color="black", lw=0.6, zorder=1)
            lab = order[depth - 1]
            mid_x, mid_y = (px + x) / 2, (py + y) / 2
            ax.text(mid_x + (-1.0 if bits[-1] == "1" else 1.0), mid_y + 0.6, lab, fontsize=4.8,
                    ha="right" if bits[-1] == "1" else "left", va="center", color=blue if bits[-1] == "1" else grey)
        if kind == "node":
            ax.add_patch(Circle((x, y), 1.4, fc="white", ec="black", lw=0.6, zorder=2))
            ax.text(x + 2.0, y, f"{val:.2f}", fontsize=4.8, ha="left", va="center", color="black")
        elif kind == "prune":
            ax.plot([x - 1.3, x + 1.3], [y - 1.3, y + 1.3], color=verm, lw=0.9, zorder=2)
            ax.plot([x - 1.3, x + 1.3], [y + 1.3, y - 1.3], color=verm, lw=0.9, zorder=2)
            ax.text(x, y - 2.3, f"{val:.2f}", fontsize=4.8, ha="center", va="top", color=verm)
        else:
            feas, opt = ev[4] == "feasible", ev[5]
            ax.add_patch(Circle((x, y), 1.6, fc=blue if opt else ("white" if feas else "#F2DCD3"), ec=blue if opt else verm, lw=0.8, zorder=2))
            ax.text(x, y - 2.4, f"{val:.2f}" + (" optimum" if opt else ("" if feas else " infeasible")), fontsize=4.8,
                    ha="center", va="top", color=blue if opt else (verm if not feas else "black"))
    n_leaves = sum(1 for ev in events if ev[2] == "leaf"); n_prune = sum(1 for ev in events if ev[2] == "prune")
    ax.text(0, -4.0, f"{n_leaves} of 16 subsets reached, {n_prune} branches cut: the incumbent W1 W2 W3 W4 is the global minimum.",
            fontsize=5.6, va="bottom")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(out_dir, f"graph_method.{ext}"), dpi=300, bbox_inches="tight")
    print("graph figure:", os.path.join(out_dir, "graph_method.pdf"), "(nodes / edges / walks / reads CSVs beside it)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="/groups/banfield/projects/multienv/findel/bench/figures/graph_method")
    ap.add_argument("--build", action="store_true")
    a = ap.parse_args()
    if a.build:
        build(a.out_dir)
    else:
        plot_graph(a.out_dir)
        plot_flowchart(a.out_dir)
        plot_example(a.out_dir)
