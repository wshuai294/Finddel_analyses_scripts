#!/usr/bin/env python
"""Recombinase class and integration site of the release InDels, step 1b: tRNAscan-SE on the empty-site windows.

tRNAscan-SE starts its search programs once per input sequence, so 12,000 windows of 600 bp take hours one by one.
The windows of empty_windows_B.fna / empty_windows_A.fna (bench/release_ie_context.py) are therefore joined into
pseudo-sequences of CHUNK windows separated by SPACER N (no tRNA call can cross a spacer), searched (-B bacterial,
-A archaeal), and every call is mapped back to its window.

Writes OUT/empty_trna.tsv: rec, n, begin, end (window coordinates, 1-based, begin > end on the minus strand), type,
anticodon, score, note, ac_start, ac_end (anticodon position inside the tRNA).
--per-window DIR reads instead the tRNAscan-SE output of one-window-per-sequence runs (DIR/chunk_*.out + .ss, written by
scripts/run_ie_trna_perwindow_slurm.sh: the form of the CPR pattern analysis; on the first 1,130 windows the joined
search gave 151 of the 154 per-window calls and missed three 283 bp tRNA calls that hold a group I intron).
usage (tRNAscan-SE on PATH, env bakta_env): python release_ie_trna.py <out dir> [threads=4] [--reuse] [--per-window DIR]
"""
import bisect
import glob
import os
import re
import subprocess
import sys

OUT = sys.argv[1]
THREADS = sys.argv[2] if len(sys.argv) > 2 else "4"
REUSE = "--reuse" in sys.argv                 # keep an existing tRNAscan-SE output of work/ (a rerun of the parsing only)
CHUNK, SPACER = 500, 300
os.makedirs(f"{OUT}/work", exist_ok=True)
calls = []
PERWIN = sys.argv[sys.argv.index("--per-window") + 1] if "--per-window" in sys.argv else ""
if PERWIN:
    for res in sorted(glob.glob(f"{PERWIN}/chunk_*.out")):
        ac, cur = {}, None
        for line in open(res[:-4] + ".ss"):
            m = re.match(r"(\S+)\.trna(\d+) \((\d+)-(\d+)\)", line)
            if m:
                cur = (m.group(1), int(m.group(2)))
            m = re.search(r"Anticodon: (\w+) at (\d+)-(\d+)", line)
            if m and cur:
                ac[cur] = (m.group(2), m.group(3))
        n_calls = 0
        for line in open(res):
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or not f[1].strip().isdigit():
                continue
            rec, n = f[0].strip(), int(f[1])
            a = ac.get((rec, n), ("34", "36"))
            calls.append((rec, n, int(f[2]), int(f[3]), f[4], f[5], f[8], f[9] if len(f) > 9 else "", a[0], a[1]))
            n_calls += 1
        print(f"{os.path.basename(res)}: {n_calls} calls")
for mode in ("" if PERWIN else "BA"):
    wins, name = [], None
    for line in open(f"{OUT}/empty_windows_{mode}.fna"):
        if line[0] == ">":
            name = line[1:].strip()
        else:
            wins.append((name, line.strip()))
    starts = {}                                   # chunk name -> (sorted 0-based window starts, window names, lengths)
    cat = f"{OUT}/work/trna_concat_{mode}.fna"
    with open(cat, "w") as o:
        for c in range(0, len(wins), CHUNK):
            cname = f"chunk{mode}{c // CHUNK:03d}"
            pos, st, nm, ln, parts = 0, [], [], [], []
            for name, s in wins[c:c + CHUNK]:
                st.append(pos); nm.append(name); ln.append(len(s))
                parts.append(s + "N" * SPACER)
                pos += len(s) + SPACER
            starts[cname] = (st, nm, ln)
            o.write(f">{cname}\n{''.join(parts)}\n")
    res, ss = f"{OUT}/work/trna_concat_{mode}.out", f"{OUT}/work/trna_concat_{mode}.ss"
    if not wins:                                  # no window of this domain (e.g. a bacteria-only set has no -A windows):
        open(res, "w").close(); open(ss, "w").close()   # tRNAscan-SE exits 25 on an empty FASTA, so nothing to scan
    elif not (REUSE and os.path.exists(res) and os.path.exists(ss)):
        for f in (res, ss):
            if os.path.exists(f):
                os.remove(f)
        subprocess.run(["tRNAscan-SE", f"-{mode}", "-q", "--thread", THREADS, "-o", res, "-f", ss, cat], check=True)
    ac, cur = {}, None
    for line in open(ss):
        m = re.match(r"(\S+)\.trna(\d+) \((\d+)-(\d+)\)", line)
        if m:
            cur = (m.group(1), int(m.group(2)))
        m = re.search(r"Anticodon: (\w+) at (\d+)-(\d+)", line)
        if m and cur:
            ac[cur] = (m.group(2), m.group(3))
    per = {}
    for line in open(res):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or not f[1].strip().isdigit():
            continue
        cname, n, b, e = f[0].strip(), int(f[1]), int(f[2]), int(f[3])
        st, nm, ln = starts[cname]
        lo, hi = min(b, e), max(b, e)
        i = bisect.bisect_right(st, lo - 1) - 1
        # a truncated tRNA at a window end can take a few spacer N along (on either side): the window is the one holding
        # most of the call, and the call is cut at that window's ends
        i = max((j for j in (i, i + 1) if j < len(st)), key=lambda j: min(hi, st[j] + ln[j]) - max(lo - 1, st[j]))
        note = f[9] if len(f) > 9 else ""
        clo, chi = max(lo, st[i] + 1), min(hi, st[i] + ln[i])
        assert chi - clo + 1 >= 0.8 * (hi - lo + 1), (cname, n, b, e)
        if (clo, chi) != (lo, hi):
            note = (note + ";" if note else "") + "clipped_at_window_end"
        b, e = (clo, chi) if b < e else (chi, clo)
        k = per[nm[i]] = per.get(nm[i], 0) + 1
        a = ac.get((cname, n), ("34", "36"))
        calls.append((nm[i], k, b - st[i], e - st[i], f[4], f[5], f[8], note, a[0], a[1]))
    print(f"mode -{mode}: {len(wins)} windows, {len(per)} windows with a tRNA call, {sum(per.values())} calls")
with open(f"{OUT}/empty_trna.tsv", "w") as o:
    o.write("rec\tn\tbegin\tend\ttype\tanticodon\tscore\tnote\tac_start\tac_end\n")
    for c in calls:
        o.write("\t".join(str(x) for x in c) + "\n")
