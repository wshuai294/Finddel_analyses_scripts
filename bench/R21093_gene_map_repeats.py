#!/usr/bin/env python
"""Inverted repeats of the element R21093 on both copies (CPR allele INS_16_a2 and the Acidimicrobiia partner copy), as a
source table for bench/plot_R21093_gene_map_simple.py.

The two repeat pairs of the CPR record come from the inverted-repeat table of Fig 3 (columns start_arm / end_arm of
fig3_panel_e_inverted_repeat_elements.csv, "outer arm | inner copy | identity"): the cargo unit (outer arm at the element
start) and the LSR unit (outer arm at the element end), inner copies abutting. Here each pair is (1) re-measured on the a2
sequence (edlib global alignment of the reverse complement of the outer arm against the inner copy) and (2) located on
the partner copy: the outer arm by infix alignment of the a2 arm, the inner copy by infix alignment of the reverse
complement of the partner's OWN outer arm (the arm itself masked), so the partner's pair identity is the partner's own.
Coordinates are 1-based closed element positions (the x axis of the gene map).

usage: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/R21093_gene_map_repeats.py --out <figure data dir>
       [--table bench/figures/paper_final_v2/fig3_cpr_indels/source_data/fig3_panel_e_inverted_repeat_elements.csv]
reads <out>/work/element_a2.fa and <out>/work/element_partner.fa (written by bench/R21093_gene_map_data.py);
writes <out>/R21093_gene_map_repeats.csv
"""
import argparse
import csv
import os

import edlib

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fa(path):
    return "".join(x.strip() for x in open(path) if not x.startswith(">")).upper()


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--table", default=f"{here}/figures/paper_final_v2/fig3_cpr_indels/source_data/fig3_panel_e_inverted_repeat_elements.csv")
    a = ap.parse_args()
    a2, pc = read_fa(f"{a.out}/work/element_a2.fa"), read_fa(f"{a.out}/work/element_partner.fa")
    row = [r for r in csv.DictReader(open(a.table)) if r["element"] == "R21093"]
    assert len(row) == 1, "R21093 not found once in the inverted-repeat table"
    row = row[0]
    assert int(float(row["element_len"])) == len(a2), "the table's element length is not the a2 sequence"
    out = []
    for unit, col in (("cargo unit", "start_arm"), ("LSR unit", "end_arm")):
        outer, inner, _ = row[col].split("|")
        (o0, o1), (i0, i1) = (tuple(int(x) for x in s.split("-")) for s in (outer, inner))
        # (1) the CPR allele: the pair as the table has it, identity re-measured here
        ed = edlib.align(rc(a2[o0 - 1:o1]), a2[i0 - 1:i1], mode="NW")["editDistance"]
        n = max(o1 - o0 + 1, i1 - i0 + 1)
        basis = f"arms of {os.path.basename(a.table)} ({col}); edlib NW, reverse complement of the outer arm vs the inner copy"
        out.append(("cpr_a2", unit, "outer arm", o0, o1, n, ed, round(100 * (1 - ed / n), 2), basis))
        out.append(("cpr_a2", unit, "inner copy (inverted)", i0, i1, n, ed, round(100 * (1 - ed / n), 2), basis))
        # (2) the partner copy: outer arm by the a2 arm, inner copy by the partner's own arm
        r = edlib.align(a2[o0 - 1:o1], pc, mode="HW", task="locations")
        assert len(r["locations"]) == 1 and r["editDistance"] <= 0.05 * n, f"{unit}: outer arm not found once on the partner copy"
        s, e = r["locations"][0]
        masked = pc[:s] + "N" * (e + 1 - s) + pc[e + 1:]
        r2 = edlib.align(rc(pc[s:e + 1]), masked, mode="HW", task="locations")
        assert len(r2["locations"]) == 1 and r2["editDistance"] <= 0.05 * n, f"{unit}: inverted inner copy not found once on the partner copy"
        s2, e2 = r2["locations"][0]
        n2 = max(e - s + 1, e2 - s2 + 1)
        basis = (f"outer arm = edlib HW of the a2 arm on the partner copy ({r['editDistance']} edits to a2); inner copy = edlib HW of the reverse "
                 "complement of the partner's own outer arm (arm masked)")
        out.append(("partner", unit, "outer arm", s + 1, e + 1, n2, r2["editDistance"], round(100 * (1 - r2["editDistance"] / n2), 2), basis))
        out.append(("partner", unit, "inner copy (inverted)", s2 + 1, e2 + 1, n2, r2["editDistance"], round(100 * (1 - r2["editDistance"] / n2), 2), basis))
    with open(f"{a.out}/R21093_gene_map_repeats.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["track", "unit", "copy", "el_start", "el_end", "repeat_bp", "pair_edit_distance", "pair_identity_pct", "basis"])
        w.writerows(out)
    for r in out:
        print(*r[:8], sep="\t")
    print(f"{a.out}/R21093_gene_map_repeats.csv")


if __name__ == "__main__":
    main()
