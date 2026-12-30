"""Step 2a-2: tRNAscan-SE (bacterial, -B) on 700 bp windows centred on both element boundaries of every element context.
Window names: <element>|L|<ctx_start0> / <element>|R|<ctx_start0>; element boundaries are a = left flank length, b = a + element length
(0-based half-open in context coordinates, see context_meta.tsv).
Usage: python pattern_trna.py PATTERN_DIR   (needs tRNAscan-SE on PATH, env bakta_env)
"""
import sys, csv, subprocess, os
P = sys.argv[1]
W = 350
meta = list(csv.DictReader(open(f"{P}/context_meta.tsv"), delimiter="\t"))
seq = {}
n = None
for l in open(f"{P}/context.fna"):
    if l[0] == ">":
        n = l[1:].strip(); seq[n] = []
    else:
        seq[n].append(l.strip())
seq = {k: "".join(v) for k, v in seq.items()}
with open(f"{P}/trna_windows.fna", "w") as o:
    for m in meta:
        e = m["element"]; a = int(m["left_flank"]); b = a + int(m["element_len"])
        for side, c in (("L", a), ("R", b)):
            s = max(0, c - W); t = min(len(seq[e]), c + W)
            o.write(f">{e}|{side}|{s}\n{seq[e][s:t]}\n")
subprocess.run(["tRNAscan-SE", "-B", "-q", "--thread", "2", "-o", f"{P}/trna_windows.out", "-f", f"{P}/trna_windows.ss", f"{P}/trna_windows.fna"], check=True)
