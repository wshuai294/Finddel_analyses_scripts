#!/usr/bin/env python
"""Where does the LSR reading frame stop relative to the boundary tRNA?

For the 74 CPR elements with a called LSR-unit inverted repeat (rows with unit == "LSR" of
arms.csv of bench/plot_lsr_arm_vs_lsr.py) this script takes the pyrodigal LSR gene in the context
sequence (5 kb left flank + element + 5 kb right flank), measures how far the gene runs beyond the
element end on the LSR side (the "overhang"), calls tRNAs on the 74 contexts with aragorn and
tRNAscan-SE, picks the tRNA at the element end and classifies where the stop codon lies.

Inputs (R = /groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16):
  R/input/elements.tsv, R/input/elements_ctx.fna, R/inverted_junction/arch_elements.tsv,
  bench/figures/lsr_arm_vs_lsr_2026-11-19/source_data/arms.csv
Outputs (OUTDIR, default R/stop_vs_trna):
  ctx74.fna            the 74 context sequences
  aragorn.txt          raw aragorn output (aragorn -t -gcbact -w)
  trnascan.out         raw tRNAscan-SE output (-B, bacterial)
  lsr_stop_vs_tRNA.tsv one row per element (see columns below)
  trnas_all.tsv        every tRNA call of both callers: rec, caller, ctx_start, ctx_end, strand,
                       name, score, pseudo
Definitions (all coordinates 1-based closed, context coordinates unless stated):
  lsr_ctx          pyrodigal LSR gene "a-b(strand)", stop codon included
  element_end_ctx  element end on the LSR side (el_ctx_start if lsr_unit == 1, else el_ctx_end)
  overhang_nt      length of the LSR gene beyond element_end_ctx (0 = stop codon inside the element)
  tRNA*            the called tRNA nearest to element_end_ctx (ties: tRNAscan-SE before aragorn;
                   aragorn contributes only its nearest call per element)
  where            "stop codon inside the tRNA" | "stop codon straddles the tRNA 5' end" |
                   "ORF runs through the whole tRNA and beyond" | "stop codon inside the element" | no tRNA classes
  overhang_in_tRNA_nt / overhang_past_tRNA_5p_nt  overhang bases inside the tRNA / beyond its 5' end
Usage:
  /home/shuaiw/miniconda3/envs/finddel/bin/python bench/lsr_stop_vs_trna.py [OUTDIR]
Needs aragorn (bakta_env) and tRNAscan-SE on PATH or in the finddel env (about 2 min, 8 threads).
Pitfall: tRNAscan-SE prompts forever when its output file exists, so the file is deleted first and
stdin is /dev/null.
"""
import collections
import os
import re
import subprocess
import sys

import pandas as pd
import pyrodigal
import pysam

R = "/groups/banfield/projects/multienv/findel/lsr_rna_scar/2026-11-16"
ARMS = "/groups/banfield/projects/multienv/findel/bench/figures/lsr_arm_vs_lsr_2026-11-19/source_data/arms.csv"
ARAGORN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/aragorn"
OUT = sys.argv[1] if len(sys.argv) > 1 else R + "/stop_vs_trna"
os.makedirs(OUT, exist_ok=True)
P = lambda f: os.path.join(OUT, f)

A = pd.read_csv(ARMS)
recs = A[A.unit == "LSR"].rec.tolist()
ar = pd.read_csv(R + "/inverted_junction/arch_elements.tsv", sep="\t", keep_default_na=False).set_index("rec")
el = pd.read_csv(R + "/input/elements.tsv", sep="\t", keep_default_na=False).set_index("rec")
fa = pysam.FastaFile(R + "/input/elements_ctx.fna")
with open(P("ctx74.fna"), "w") as o:
    for r in recs:
        o.write(f">{r}\n{fa.fetch(r).upper()}\n")

# ---- tRNA calls
subprocess.run(f"{ARAGORN} -t -gcbact -w -o {P('aragorn.txt')} {P('ctx74.fna')}", shell=True, check=True)
for f in ("trnascan.out", "trnascan.log"):
    if os.path.exists(P(f)):
        os.remove(P(f))
env_bin = os.path.dirname(sys.executable)
subprocess.run(f"PATH={env_bin}:$PATH tRNAscan-SE -B -q --thread 8 -o {P('trnascan.out')} {P('ctx74.fna')} < /dev/null",
               shell=True, check=True)

calls = []  # (rec, caller, s, e, strand, name, score, pseudo)
cur = None
for ln in open(P("aragorn.txt")):
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        continue
    m = re.match(r"\s*\d+\s+(tRNA-\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", ln)
    if m:
        calls.append((cur, "aragorn", int(m[3]), int(m[4]), "-" if m[2] else "+", f"{m[1]}({m[5].upper()})", "", 0))
for ln in open(P("trnascan.out")).read().splitlines()[3:]:
    f = [x.strip() for x in ln.split("\t")]
    b, e = int(f[2]), int(f[3])
    calls.append((f[0], "tRNAscan-SE", min(b, e), max(b, e), "+" if b < e else "-", f"tRNA-{f[4]}({f[5]})",
                  float(f[8]), int("pseudo" in f[-1])))
pd.DataFrame(calls, columns=["rec", "caller", "ctx_start", "ctx_end", "strand", "name", "score", "pseudo"]
             ).to_csv(P("trnas_all.tsv"), sep="\t", index=False)
ara = collections.defaultdict(list)
scan = collections.defaultdict(list)
for c in calls:
    (ara if c[1] == "aragorn" else scan)[c[0]].append(c)

# ---- LSR gene, overhang, tRNA at the boundary
comp = str.maketrans("ACGT", "TGCA")
gf = pyrodigal.GeneFinder(meta=True)
rows = []
for r in recs:
    seq = fa.fetch(r).upper()
    e1, e2 = int(el.loc[r, "el_ctx_start"]), int(el.loc[r, "el_ctx_end"])
    m = re.match(r"(-?\d+)-(-?\d+)\(([+-])\)", ar.loc[r, "lsr_elem"])
    a, b, st = int(m[1]) + e1 - 1, int(m[2]) + e1 - 1, m[3]
    unit = str(ar.loc[r, "lsr_unit"])
    tt = ""
    for g in gf.find_genes(seq.encode()):
        if g.begin == a and g.end == b:
            tt = g.translation_table
    cds = seq[a - 1:b]
    if st == "-":
        cds = cds.translate(comp)[::-1]
    stop = cds[-3:]
    if unit == "1":
        over = (a, e1 - 1) if a < e1 else None
        bnd = e1
    else:
        over = (e2 + 1, b) if b > e2 else None
        bnd = e2
    over_nt = (over[1] - over[0] + 1) if over else 0
    # aragorn's nearest call (first on ties), as in the original two-step analysis
    cand = [(x[2], x[3], x[4], x[5], "", "aragorn") for x in sorted(ara[r], key=lambda x: max(0, x[2] - bnd, bnd - x[3]))[:1]]
    cand += [(x[2], x[3], x[4], x[5], x[6], "tRNAscan") for x in scan[r]]
    cand = sorted(cand, key=lambda t: (max(0, t[0] - bnd, bnd - t[1]), t[5] != "tRNAscan"))
    d = dict(rec=r, genome=el.loc[r, "genome_id"], tax_class=el.loc[r, "tax_class"], tRNA_release=el.loc[r, "tRNA"],
             lsr_ctx=f"{a}-{b}({st})", element_end_ctx=bnd, transl_table=tt, stop_codon=stop, overhang_nt=over_nt)
    if cand:
        s, e, ts, nm, sc, src = cand[0]
        dist = max(0, s - bnd, bnd - e)
        d.update(tRNA=nm, tRNA_ctx=f"{s}-{e}({ts})", tRNA_len=e - s + 1, tRNA_score=sc, tRNA_caller=src,
                 tRNA_to_boundary=dist, tRNA_antisense_to_LSR=int(ts != st))
        if over and dist <= 25:
            ov = max(0, min(over[1], e) - max(over[0], s) + 1)
            stp = (a, a + 2) if st == "-" else (b - 2, b)
            inside = stp[0] >= s and stp[1] <= e
            d.update(overhang_in_tRNA_nt=ov, overhang_past_tRNA_5p_nt=over_nt - ov,
                     where="stop codon inside the tRNA" if inside else (
                         "stop codon straddles the tRNA 5' end" if (stp[1] >= s and stp[0] <= e)
                         else "ORF runs through the whole tRNA and beyond"),
                     stop_pos_in_tRNA=(f"{stp[0]-s+1}-{stp[1]-s+1}" if ts == "+" else f"{e-stp[1]+1}-{e-stp[0]+1}") if inside else "")
        elif over:
            d["where"] = "no tRNA at the boundary (nearest %d bp away)" % dist
    elif over:
        d["where"] = "no tRNA called"
    if not over:
        d["where"] = "stop codon inside the element"
    rows.append(d)
cols = ["rec", "genome", "tax_class", "tRNA_release", "lsr_ctx", "element_end_ctx", "transl_table", "stop_codon",
        "overhang_nt", "tRNA", "tRNA_ctx", "tRNA_len", "tRNA_score", "tRNA_caller", "tRNA_to_boundary",
        "tRNA_antisense_to_LSR", "overhang_in_tRNA_nt", "overhang_past_tRNA_5p_nt", "where", "stop_pos_in_tRNA"]
T = pd.DataFrame(rows).reindex(columns=cols).fillna("")
T.to_csv(P("lsr_stop_vs_tRNA.tsv"), sep="\t", index=False)
print(T["where"].value_counts().to_string())
x = T[T["where"] == "ORF runs through the whole tRNA and beyond"]
print("past the tRNA 5' end nt:", pd.to_numeric(x.overhang_past_tRNA_5p_nt).describe().round(0).to_dict())
print("written", P("lsr_stop_vs_tRNA.tsv"))
