#!/usr/bin/env python3
"""Probes for the free-circle test of the three phage elements of the jumbo-phage round (2026-11-23).

Is any of them present as a FREE CIRCLE, beside the integrated copy? The assembly says no (no circular contig is
the phage; the only circular hit is susan2_163_C, a complete 2.2 Mb Omnitrophota genome that CARRIES one of them),
so the question goes to the reads, with the acceptance rule of the CPR LSR scan
(bench/element_circle_junction_scan.py, ladder/reports/lsr_element_circle_junctions_all_2026-11-16.md): three probes
per element, <id>|E3 (element x3: a read continuous across a copy boundary is a head-to-tail junction = a circle),
<id>|INT (flank + element + flank = the integrated form) and <id>|EMPTY (flank + flank = the site without it).
This script only BUILDS the probes in that script's format (its own `build` reads the mobility-gene release, which
holds no record above 100 kb); mapping and classify are that script's and its wrapper's.

The three elements, and how well each is delimited (this decides what a negative result means):
  ph40_163C   the prophage as it sits in susan2_163_C, a CLOSED CIRCULAR genome: 2,191,908..end + 1..29,503 (it
              spans the contig's coordinate origin), 2 kb of real host genome on each side. BOTH ends are real, so
              a head-to-tail read is a circle and its absence is evidence.
  ph1713      geNomad's provirus inside susan2_1713_L findel_INS_2's walk_L (22,455-58,224). The far end is 509 bp
              from the walk's end (geNomad: in_seq_edge), i.e. the phage may continue into the part the walk never
              assembled: absence of a head-to-tail read says little.
  ph1904      the same for susan2_1904_L findel_INS_22 walk_L (52,062-123,777), 70 bp from the walk's end.
Usage (env finddel):
  python bench/jumbo_phage_circle_probes.py <out dir> [--jumbo-dir DIR]
  sbatch --exclude=node-64-768g-26 scripts/run_circle_junction_scan_slurm.sh <out>/probes.fa <reads.fq.gz> <out>/susan2.paf
  python bench/element_circle_junction_scan.py classify <out dir> susan2=<out>/susan2.paf controls=<out>/controls.paf
"""
from __future__ import annotations

import argparse
import os
import random
import sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix

ROOT = "/groups/banfield/projects/multienv/findel"
C163 = os.path.join(ROOT, "batch/mine/genomes/susan2_163_C/susan2_163_C.fa")
FLANK = 2000


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def mutate(seq: str, rng: random.Random, sub: float = 0.004, dele: float = 0.002) -> str:
    """A HiFi-like read of a probe: the control reads must pass the same acceptance rule as real reads."""
    out = []
    for b in seq:
        r = rng.random()
        if r < dele:
            continue
        if r < dele + sub:
            out.append(rng.choice([x for x in "ACGT" if x != b]))
        else:
            out.append(b)
    return "".join(out)


def build(out: str, jumbo: str) -> None:
    import pysam

    os.makedirs(out, exist_ok=True)
    walks = pysam.FastaFile(os.path.join(jumbo, "screen", annotation_prefix(os.path.join(jumbo, "screen")) + ".fna"))
    c163 = pysam.FastaFile(C163)
    ctg = c163.references[0]
    n163 = c163.get_reference_length(ctg)

    elems = []
    # ph40: the prophage of the closed circular genome, across its coordinate origin, with real host flanks
    el = c163.fetch(ctg, 2_191_908 - 1, n163) + c163.fetch(ctg, 0, 29_503)
    left = c163.fetch(ctg, 2_191_908 - 1 - FLANK, 2_191_908 - 1)
    right = c163.fetch(ctg, 29_503, 29_503 + FLANK)
    elems.append(("ph40_163C", "susan2_163_C|findel_DEL_1", el, left, right,
                  "prophage of the closed circular genome susan2_163_C, both ends real"))
    # ph1713 / ph1904: geNomad's provirus inside the walk, flanks = whatever the walk has beside it
    for tag, seq_name, s, e, note in (
        ("ph1713", "susan2_1713_L__findel_INS_2__insert_walk_L", 22_455, 58_224,
         "provirus in the walk; far end 509 bp from the walk end (may continue)"),
        ("ph1904", "susan2_1904_L__findel_INS_22__insert_walk_L", 52_062, 123_777,
         "provirus in the walk; far end 70 bp from the walk end (may continue)"),
    ):
        wl = walks.get_reference_length(seq_name)
        el = walks.fetch(seq_name, s - 1, e)
        left = walks.fetch(seq_name, max(0, s - 1 - FLANK), s - 1)
        right = walks.fetch(seq_name, e, min(wl, e + FLANK))
        uid = seq_name.split("__")[0] + "|" + seq_name.split("__")[1]
        elems.append((tag, uid, el, left, right, note))

    rng = random.Random(1723)
    with open(os.path.join(out, "probes.fa"), "w") as fa, open(os.path.join(out, "probes.tsv"), "w") as tb, \
            open(os.path.join(out, "control_reads.fa"), "w") as ctl, \
            open(os.path.join(out, "elements.tsv"), "w") as meta:
        tb.write("id\trec\trecord_uid\tside\telement_bp\tS\n")
        meta.write("id\trecord_uid\telement_bp\tleft_flank_bp\tright_flank_bp\tS\tdelimitation\n")
        for tag, uid, el, left, right, note in elems:
            L = len(el)
            S = min(1000, L // 2 - 20)
            fa.write(f">{tag}|E3\n{el * 3}\n>{tag}|INT\n{left + el + right}\n>{tag}|EMPTY\n{left + right}\n")
            tb.write(f"{tag}\t{tag}\t{uid}\t-\t{L}\t{S}\n")
            meta.write(f"{tag}\t{uid}\t{L}\t{len(left)}\t{len(right)}\t{S}\t{note}\n")
            # control reads: a circle (the element rotated, 1 and 1.6 copies), the integrated form, the empty site
            for k, (tag2, seq) in enumerate((
                ("circle_1x", (lambda r=rng.randrange(L): (el * 3)[r:r + L])()),
                ("circle_1.6x", (lambda r=rng.randrange(L): (el * 3)[r:r + int(L * 1.6)])()),
                ("integrated_L", (left + el)[max(0, len(left) - 8000):len(left) + 8000]),
                ("integrated_R", (el + right)[max(0, L - 8000):L + 8000],),
                ("empty", (left + right)[max(0, len(left) - 8000):len(left) + 8000]),
            )):
                s = mutate(seq, rng)
                ctl.write(f">ctl|{tag}|{tag2}\n{revcomp(s) if k % 2 else s}\n")
    walks.close()
    c163.close()
    sys.stderr.write(f"[jumbo] probes: {os.path.join(out, 'probes.fa')} ({len(elems)} elements x 3)\n")
    for tag, uid, el, left, right, note in elems:
        sys.stderr.write(f"         {tag:11} {uid:30} element {len(el):>7} bp  flanks {len(left)}/{len(right)} bp  "
                         f"S={min(1000, len(el) // 2 - 20)}  {note}\n")
    sys.stderr.write(f"[jumbo] control reads: {os.path.join(out, 'control_reads.fa')}\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", help="probe folder")
    ap.add_argument("--jumbo-dir", default=os.path.join(ROOT, "jumbo_phage/2026-11-23"))
    a = ap.parse_args()
    build(a.out, a.jumbo_dir)


if __name__ == "__main__":
    main()
