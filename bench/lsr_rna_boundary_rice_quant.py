#!/usr/bin/env python
"""Thin driver of bench/lsr_rna_boundary_quant.py for the rice (RES) arm (shuai 2026-11-22): same read-out, same columns.

Usage (env finddel):
  python bench/lsr_rna_boundary_rice_quant.py --root /groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-22_rice \\
      --bam-dir <dir with <run>.bam> --mode local --out <outdir> [--threads 6] [--library auto|forward|reverse] [--runs R1,R2]
      [--no-controls]
All options of the quant script apply; `--study` defaults to `rice` (the study column of the loci.tsv / controls.tsv); the aspo arm passes `--study aspo`. The
quant script hard-codes the two public studies in two places, both patched here and nowhere else: the `--study` choices and
fasta_paths() (the genome FASTA of every locus genome = <root>/ref/rep_fa/<genome>.fa, used by the clip placement). Read-out
definitions: docstring of bench/lsr_rna_boundary_quant.py; loci: docstring of bench/lsr_rna_boundary_loci.py and
bench/lsr_rna_boundary_rice.py.
"""
import argparse
import os
import sys
import types

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lsr_rna_boundary_quant as Q  # noqa: E402


class _AP(argparse.ArgumentParser):
    def add_argument(self, *a, **k):
        if a and a[0] == "--study":
            k.pop("choices", None)
        return super().add_argument(*a, **k)


def main():
    argv = sys.argv[1:]
    root = argv[argv.index("--root") + 1]
    Q.argparse = types.SimpleNamespace(ArgumentParser=_AP)
    Q.fasta_paths = lambda: _paths(root)
    sys.argv = [sys.argv[0]] + argv + ([] if "--study" in argv else ["--study", "rice"])
    Q.main()


def _paths(root):
    import csv
    return {r["genome"]: f"{root}/ref/rep_fa/{r['genome']}.fa"
            for r in csv.DictReader(open(f"{root}/loci.tsv"), delimiter="\t")}


if __name__ == "__main__":
    main()
