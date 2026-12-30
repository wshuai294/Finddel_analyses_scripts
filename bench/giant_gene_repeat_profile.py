#!/usr/bin/env python3
"""Internal repeat content of giant genes vs the rest of a genome (the context of bench/run_giant_gene_is_sim.sh).

Every 1 kb window (step 1 kb) of the backbone is aligned to the backbone itself (mappy asm20, up to 10 chains); the window is `repeated`
when some alignment that is not its own placement covers >= --min-cov of it at identity >= --min-id. Reports, per genome and per
giant gene, the share of repeated windows inside genes >= 2,000 aa (and >= 5,000 / >= 10,000) and outside them.
Usage: python bench/giant_gene_repeat_profile.py --genome-fa G.fa --contig-in HEADER --name ID --genes genes_ID.tsv --out DIR [--min-id 0.95 --min-cov 0.8]
Writes DIR/<ID>_windows.tsv (one row per window: start, end, in_giant, gene_aa, best non-self identity / coverage) and DIR/<ID>_summary.tsv."""
import argparse
import os

import mappy


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-fa", required=True); ap.add_argument("--contig-in", required=True); ap.add_argument("--name", required=True)
    ap.add_argument("--genes", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--win", type=int, default=1000); ap.add_argument("--min-id", type=float, default=0.95); ap.add_argument("--min-cov", type=float, default=0.8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    seq, name = [], None
    for l in open(a.genome_fa):
        if l.startswith(">"):
            name = l[1:].split()[0]
        elif name == a.contig_in:
            seq.append(l.strip())
    seq = "".join(seq).upper()
    genes = [(int(f[1]), int(f[2]), int(f[4]), f[0]) for f in (l.rstrip("\n").split("\t") for i, l in enumerate(open(a.genes)) if i)]
    giant = [g for g in genes if g[2] >= 2000]
    idx = mappy.Aligner(seq=seq, preset="asm20", best_n=10)
    rows = []
    for s in range(0, len(seq) - a.win + 1, a.win):
        q = seq[s:s + a.win]
        best = (0.0, 0.0)
        for h in idx.map(q):
            if abs(h.r_st - s) < 50 and abs(h.q_st) < 50:
                continue                              # the window's own placement
            if h.r_st < s + a.win and h.r_en > s and abs(h.r_st - (s + h.q_st)) < 50:
                continue
            idn = h.mlen / max(1, h.blen); cov = (h.q_en - h.q_st) / a.win
            if idn >= a.min_id and cov > best[1]:
                best = (idn, cov)
        mid = s + a.win // 2
        g = next((g for g in giant if g[0] <= mid <= g[1]), None)
        rows.append((s + 1, s + a.win, int(g is not None), g[2] if g else 0, g[3] if g else ".", best[0], best[1], int(best[1] >= a.min_cov)))
    with open(f"{a.out}/{a.name}_windows.tsv", "w") as fh:
        fh.write("start\tend\tin_giant\tgene_aa\tgene\tbest_nonself_identity\tbest_nonself_cov\trepeated\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    def frac(sel):
        sel = list(sel)
        return (sum(r[7] for r in sel), len(sel))
    out = [("all windows", frac(rows)), ("outside giant genes", frac(r for r in rows if not r[2])), ("giant >= 2,000 aa", frac(r for r in rows if r[2])),
           ("giant >= 5,000 aa", frac(r for r in rows if r[3] >= 5000)), ("giant >= 10,000 aa", frac(r for r in rows if r[3] >= 10000))]
    out += [(f"gene {g[3]} ({g[2]} aa)", frac(r for r in rows if r[4] == g[3])) for g in giant]
    with open(f"{a.out}/{a.name}_summary.tsv", "w") as fh:
        fh.write("group\trepeated_windows\twindows\tshare\n")
        for lab, (k, n) in out:
            fh.write(f"{lab}\t{k}\t{n}\t{k / max(1, n):.3f}\n"); print(f"{a.name}\t{lab}\t{k}/{n} = {k / max(1, n):.3f}")


if __name__ == "__main__":
    main()
