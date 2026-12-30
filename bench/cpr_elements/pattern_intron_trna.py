"""Step 2a-9: tRNAscan-SE after deleting the Rfam RF00028 (group I intron) hit from the 600 bp empty-site window, for the windows with such a hit
(tRNAscan-SE does not call a tRNA that carries a 200+ nt intron-like insert). Output: groupI_intron_tRNA.tsv (element, intron interval, tRNA after
removal, junction offset from the tRNA 3' end).  Usage: python pattern_intron_trna.py PATTERN_DIR"""
import sys, subprocess, collections, csv, re
P = sys.argv[1]
W = 300
seq = {}; n = None
for l in open(f"{P}/empty_windows.fna"):
    if l[0] == ">":
        n = l[1:].strip(); seq[n] = []
    else:
        seq[n].append(l.strip())
seq = {k: "".join(v) for k, v in seq.items()}
dr = {r["element"]: r for r in csv.DictReader(open(f"{P}/dr.tsv"), delimiter="\t")}
hits = collections.defaultdict(list)
for l in open(f"{P}/empty_groupI.tbl"):
    if l[0] != "#":
        f = l.split(); hits[f[0]].append((min(int(f[7]), int(f[8])), max(int(f[7]), int(f[8]))))
meta = {}
with open(f"{P}/groupI_removed.fna", "w") as o:
    for e, hs in hits.items():
        a, b = hs[0]; s = seq[e]; jl = min(W, int(dr[e]["left_len"]))
        s2 = s[:a - 1] + s[b:]
        jl2 = jl - (b - a + 1) if b <= jl else (a - 1 if a - 1 < jl < b else jl)
        meta[e] = (a, b, jl2, len(s2)); o.write(f">{e}\n{s2}\n")
subprocess.run(["tRNAscan-SE", "-B", "-q", "-o", f"{P}/groupI_removed.out", f"{P}/groupI_removed.fna"], check=True)
with open(f"{P}/groupI_intron_tRNA.tsv", "w") as o:
    o.write("element\tintron_interval_in_window\tjunction_in_reduced_window\ttRNA_after_removal\ttRNA_begin_end\tjunction_offset_from_tRNA_3prime_end\n")
    seen = set()
    for l in open(f"{P}/groupI_removed.out"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or not f[1].strip().isdigit():
            continue
        e = f[0].strip(); b_, e_ = int(f[2]), int(f[3]); a, b, jl2, _ = meta[e]
        lo, hi = min(b_, e_), max(b_, e_)
        d = 0 if lo - 1 <= jl2 <= hi else min(abs(lo - 1 - jl2), abs(jl2 - hi))
        if d > 100:
            continue
        plus = b_ < e_
        pos = (jl2 - (lo - 1)) if plus else (hi - jl2)
        o.write(f"{e}\t{a}-{b}\t{jl2}\ttRNA-{f[4]}({f[5]})\t{b_}-{e_}\t{pos - (hi - lo + 1)}\n")
        seen.add(e)
    for e in meta:
        if e not in seen:
            o.write(f"{e}\t{meta[e][0]}-{meta[e][1]}\t{meta[e][2]}\tnone_within_100bp\t\t\n")
