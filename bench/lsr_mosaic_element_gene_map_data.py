#!/usr/bin/env python
"""Data step of the L4 mosaic-element synteny figure (bench/plot_lsr_mosaic_element_gene_map.py reads ONLY the CSVs written here).

One 9.6 kb LSR element (tRNA-Pro(TGG) site, large serine recombinase, type III restriction-modification module, UvrD helicase) found in
three lineages: Nomurabacteria (wwtp_slu2_4679_C, element; wwtp_slu1_192_C, empty site), Syntrophorhabdus (wwtp_slu1_427_C,
wwtp_slu2_93_L) and Katanobacteria (wwtp_slu1_18528_L). Five tracks = element + 3 kb flank each side, oriented as drawn (track 2 forward).
All positions 1-based closed. Genes: ONE caller (prodigal -p meta) on every window; names from the two existing GFF3 files by coordinate
overlap, transferred to the other tracks by protein homology (diamond blastp, identity >= 40 % over >= 50 % of the shorter protein).
Ribbons: minimap2 -cx asm20 --cs of adjacent oriented windows, cut at 200 bp of the upper track.
usage: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/lsr_mosaic_element_gene_map_data.py [--out DIR]
"""
import argparse, csv, os, re, subprocess, sys
import edlib
import pysam

F = "/groups/banfield/projects/multienv/findel"
SH = f"{F}/share/nomurabacteria_UBA5272_two_contigs_2026-12-14"
CPRFA = f"{F}/share/cpr_host_pairs_2026-11-27/cpr_genomes.fasta"
ENV = "/home/shuaiw/miniconda3/envs"
MM2 = f"{ENV}/finddel/bin/minimap2"
PRODIGAL = f"{ENV}/comebin/bin/prodigal"
DIAMOND = f"{ENV}/bakta_env/bin/diamond"
ap = argparse.ArgumentParser()
ap.add_argument("--out", default=f"{F}/bench/figures/lsr_mosaic_element_L4_2026-12-14")
a = ap.parse_args()
WORK, SD = f"{a.out}/work", f"{a.out}/source_data"
os.makedirs(WORK, exist_ok=True); os.makedirs(SD, exist_ok=True)
FL = 3000
BIN = 200
IDENT_MIN, COV_MIN = 0.40, 0.50

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
def rc(s): return s.translate(COMP)[::-1]

# ---------------------------------------------------------------- sequences (copied to the work folder, no index next to the shared files)
def fetch_cpr(name, dst):
    if os.path.exists(dst): return
    out, on = [], False
    for line in open(CPRFA):
        if line.startswith(">"): on = line[1:].split()[0] == name
        if on: out.append(line)
    open(dst, "w").write("".join(out))
SEQ = {}
for c in ("wwtp_slu1_192_C", "wwtp_slu2_4679_C", "wwtp_slu1_427_C", "wwtp_slu2_93_L"):
    dst = f"{WORK}/{c}.fa"
    if not os.path.exists(dst): subprocess.run(["cp", f"{SH}/{c}.fa", dst], check=True)
fetch_cpr("wwtp_slu1_18528_L", f"{WORK}/wwtp_slu1_18528_L.fa")
for c in ("wwtp_slu1_192_C", "wwtp_slu2_4679_C", "wwtp_slu1_427_C", "wwtp_slu2_93_L", "wwtp_slu1_18528_L"):
    SEQ[c] = "".join(l.strip() for l in open(f"{WORK}/{c}.fa") if not l.startswith(">")).upper()

# ---------------------------------------------------------------- tracks: (id, lineage, genus label, contig, element (1-based genome) or None, site, orientation)
TR = [
    dict(t=1, lineage="Nomurabacteria", contig="wwtp_slu1_192_C", el=None, site=251405, ori="auto", note="empty site"),
    dict(t=2, lineage="Nomurabacteria", contig="wwtp_slu2_4679_C", el=(297043, 306620), site=None, ori="+", note=""),
    dict(t=3, lineage="Syntrophorhabdus", contig="wwtp_slu1_427_C", el=(3078414, 3088011), site=None, ori="+", note=""),
    dict(t=4, lineage="Syntrophorhabdus", contig="wwtp_slu2_93_L", el=(2506998, 2516595), site=None, ori="-", note=""),
    dict(t=5, lineage="Katanobacteria", contig="wwtp_slu1_18528_L", el=(72194, 81788), site=None, ori="-", note=""),
]
for T in TR:
    if T["el"]: T["lo"], T["hi"] = T["el"][0] - FL, T["el"][1] + FL
    else: T["lo"], T["hi"] = T["site"] - FL + 1, T["site"] + FL
    T["raw"] = SEQ[T["contig"]][T["lo"] - 1:T["hi"]]
    assert len(T["raw"]) == T["hi"] - T["lo"] + 1, T["contig"]

def run(cmd, **kw):
    return subprocess.run(cmd, check=True, capture_output=True, text=True, **kw).stdout

def write_fa(path, name, s):
    open(path, "w").write(f">{name}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")

# orientation of track 1: align its forward window to track 2 (forward)
t2raw = TR[1]["raw"]
write_fa(f"{WORK}/t2_raw.fa", "t2", t2raw); write_fa(f"{WORK}/t1_raw.fa", "t1", TR[0]["raw"])
paf = [l.split("\t") for l in run([MM2, "-x", "asm20", "-c", f"{WORK}/t2_raw.fa", f"{WORK}/t1_raw.fa"]).splitlines()]
strand_votes = {"+": 0, "-": 0}
for p in paf: strand_votes[p[4]] += int(p[9])
TR[0]["ori"] = "+" if strand_votes["+"] >= strand_votes["-"] else "-"
print("track 1 orientation vs track 2:", TR[0]["ori"], strand_votes)
for T in TR:
    T["seq"] = T["raw"] if T["ori"] == "+" else rc(T["raw"])
    T["L"] = len(T["seq"])
    write_fa(f"{WORK}/track{T['t']}.fa", f"track{T['t']}_{T['contig']}", T["seq"])
    T["g2d"] = (lambda g, T=T: g - T["lo"] + 1 if T["ori"] == "+" else T["hi"] - g + 1)       # genome -> drawn
    T["d2g"] = (lambda d, T=T: T["lo"] + d - 1 if T["ori"] == "+" else T["hi"] - d + 1)
    if T["el"]:
        x, y = sorted((T["g2d"](T["el"][0]), T["g2d"](T["el"][1]))); T["del"] = (x, y)
    else:
        T["del"] = None
        # the insertion site is after base `site` of track 1's contig: in drawn coordinates between two bases
        d = T["g2d"](T["site"]); T["dsite"] = d if T["ori"] == "+" else d - 1     # the empty-site junction lies after drawn base dsite

# ---------------------------------------------------------------- tRNA-Pro: the 76 bp tRNA of track 2 (296,974-297,049) located on every window
TRNA = SEQ["wwtp_slu2_4679_C"][296974 - 1:297049]
assert len(TRNA) == 76
for T in TR:
    best = None
    for strand, q in (("+", TRNA), ("-", rc(TRNA))):
        r = edlib.align(q, T["seq"], mode="HW", task="locations")
        if best is None or r["editDistance"] < best[0]:
            s, e = r["locations"][0]; best = (r["editDistance"], strand, s + 1, e + 1)
    T["trna"] = best
    print("tRNA-Pro track", T["t"], best)

# ---------------------------------------------------------------- genes (prodigal -p meta on every oriented window)
def read_gff3(path):
    out = []
    for l in open(path):
        if l.startswith("#") or not l.strip(): continue
        f = l.rstrip("\n").split("\t")
        nm = re.search(r"Name=([^;]+)", f[8]).group(1)
        out.append((f[0], f[2], int(f[3]), int(f[4]), f[6], nm))
    return out
GFF = {"wwtp_slu2_4679_C": read_gff3(f"{SH}/wwtp_slu2_4679_C.features.gff3"), "wwtp_slu1_427_C": read_gff3(f"{SH}/wwtp_slu1_427_C.features.gff3")}

def translate(s):
    code = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    idx = {"T": 0, "C": 1, "A": 2, "G": 3}
    out = []
    for i in range(0, len(s) - 2, 3):
        c = s[i:i + 3]
        out.append(code[idx[c[0]] * 16 + idx[c[1]] * 4 + idx[c[2]]] if all(x in idx for x in c) else "X")
    return "".join(out)

GENES = []
for T in TR:
    out = run([PRODIGAL, "-p", "meta", "-q", "-f", "gff", "-i", f"{WORK}/track{T['t']}.fa", "-a", f"{WORK}/track{T['t']}.prodigal.faa",
               "-d", f"{WORK}/track{T['t']}.prodigal.fna"])
    open(f"{WORK}/track{T['t']}.prodigal.gff", "w").write(out)
    for l in out.splitlines():
        if l.startswith("#") or not l.strip(): continue
        f = l.split("\t")
        s, e, st = int(f[3]), int(f[4]), f[6]
        partial = "partial=" + re.search(r"partial=(\d+)", f[8]).group(1) if "partial=" in f[8] else ""
        nt = T["seq"][s - 1:e]
        cds = nt if st == "+" else rc(nt)
        prot = translate(cds)
        prot = prot[:-1] if prot.endswith("*") else prot
        GENES.append(dict(t=T["t"], contig=T["contig"], ds=s, de=e, dstrand=st, aa=len(prot), prot=prot, cls="", name="", note="", partial=re.search(r"partial=(\d\d)", f[8]).group(1)))
for g in GENES:
    T = TR[g["t"] - 1]
    gs, ge = sorted((T["d2g"](g["ds"]), T["d2g"](g["de"])))
    g["gs"], g["ge"] = gs, ge
    g["gstrand"] = g["dstrand"] if T["ori"] == "+" else ("-" if g["dstrand"] == "+" else "+")
    g["id"] = f"t{g['t']}_{g['ds']}_{g['de']}"

# names from the GFF3 files by overlap
def classify(name):
    n = name.lower()
    if n == "lsr": return "LSR"
    if "mtase" in n: return "Mod"
    if n.startswith("res") or n == "rease": return "Res"
    if "uvrd" in n: return "UvrD"
    if n == "htH".lower() or n == "hth": return "HTH"
    return "other"
for g in GENES:
    if g["contig"] in GFF:
        best = None
        for c, ft, s, e, st, nm in GFF[g["contig"]]:
            if ft != "CDS" or st != g["gstrand"]: continue
            ov = min(e, g["ge"]) - max(s, g["gs"]) + 1
            if ov > 0 and (best is None or ov > best[0]): best = (ov, nm, s, e)
        if best and best[0] >= 0.5 * (g["ge"] - g["gs"] + 1):
            g["gffname"] = best[1]; g["gffspan"] = f"{best[2]}-{best[3]}"
        else: g["gffname"] = ""
    else: g["gffname"] = ""

# protein homology (diamond): transfer the class / name of the annotated genes of tracks 2 and 3
with open(f"{WORK}/proteins.faa", "w") as fh:
    for g in GENES: fh.write(f">{g['id']}\n{g['prot']}\n")
run([DIAMOND, "makedb", "--in", f"{WORK}/proteins.faa", "-d", f"{WORK}/proteins", "--quiet"])
run([DIAMOND, "blastp", "-q", f"{WORK}/proteins.faa", "-d", f"{WORK}/proteins", "-o", f"{WORK}/proteins.hits.tsv", "--ultra-sensitive", "-e", "1e-3", "--max-target-seqs", "50",
     "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen", "--quiet"])
GID = {g["id"]: g for g in GENES}
HITS = []
for l in open(f"{WORK}/proteins.hits.tsv"):
    q, s, pid, ln, qs, qe, ss, se, ev, bs, ql, sl = l.split("\t"); pid = float(pid) / 100
    if q == s or GID[q]["t"] == GID[s]["t"]: continue
    short = min(int(ql), int(sl))
    cov = (int(qe) - int(qs) + 1) / short if int(ql) <= int(sl) else (int(se) - int(ss) + 1) / short
    HITS.append(dict(q=q, s=s, pid=pid, cov=cov, bits=float(bs), qlen=int(ql), slen=int(sl)))
FAM = {g["id"]: g["id"] for g in GENES}               # union-find over homology links
def find(x):
    while FAM[x] != x: FAM[x] = FAM[FAM[x]]; x = FAM[x]
    return x
for h in HITS:
    if h["pid"] >= IDENT_MIN and h["cov"] >= COV_MIN: FAM[find(h["q"])] = find(h["s"])
for g in GENES: g["fam"] = find(g["id"])
open(f"{WORK}/family_hits.tsv", "w").write("q\ts\tpident\tcov_shorter\n" + "".join(f"{h['q']}\t{h['s']}\t{h['pid']:.3f}\t{h['cov']:.3f}\n" for h in HITS))

# ---------------------------------------------------------------- tRNA placement, again: the 76 bp tRNA of track 2 fits tracks 1 and 2 (0 / 1 edits);
# the tRNA of the Syntrophorhabdus copies is a different tRNA-Pro (the track 2 sequence is 29 edits away), so tracks 3-5 use the 79 bp tRNA-Pro of
# track 3 (GFF3 3,078,342-3,078,420), located on tracks 4 and 5 the same way
TRNA3 = SEQ["wwtp_slu1_427_C"][3078342 - 1:3078420]
T3 = TR[2]
r3 = edlib.align(TRNA3, T3["seq"], mode="HW", task="locations")
for T in TR[2:]:
    best = None
    for strand, q in (("+", TRNA3), ("-", rc(TRNA3))):
        r = edlib.align(q, T["seq"], mode="HW", task="locations")
        if best is None or r["editDistance"] < best[0]:
            s, e = r["locations"][0]; best = (r["editDistance"], strand, s + 1, e + 1)
    T["trna"] = best
    print("tRNA-Pro (track 3 sequence) track", T["t"], best)

# ---------------------------------------------------------------- pair alignments
def parse_cs(cs):
    """cs string -> list of (op, length_or_seq): ':' n matches, '*' mismatch, '+' ins in query, '-' del from query (extra target bases)"""
    return re.findall(r"(:\d+|\*[a-z]{2}|[+-][acgtn]+)", cs)

def pair_columns(up, lo):
    """minimap2 target = upper window, query = lower window; returns the list of alignments, each a list of columns (u, l, kind) with
    u / l the 1-based drawn positions of the upper / lower track (None in a gap), kind in M (match), X (mismatch), I (extra base in lower),
    D (extra base in upper)"""
    paf = run([MM2, "-cx", "asm20", "--cs", "--secondary=no", f"{WORK}/track{up['t']}.fa", f"{WORK}/track{lo['t']}.fa"])
    open(f"{WORK}/pair_{up['t']}_{lo['t']}.paf", "w").write(paf)
    alns = []
    for l in paf.splitlines():
        f = l.split("\t")
        qs, qe, strand, ts, te = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8])
        cs = [x for x in f[12:] if x.startswith("cs:Z:")][0][5:]
        u = ts + 1                                            # next upper position (1-based)
        lpos = qs + 1 if strand == "+" else qe               # next lower position, walking up (+) or down (-)
        step = 1 if strand == "+" else -1
        cols = []
        for op in parse_cs(cs):
            if op[0] == ":":
                for _ in range(int(op[1:])):
                    cols.append((u, lpos, "M")); u += 1; lpos += step
            elif op[0] == "*":
                cols.append((u, lpos, "X")); u += 1; lpos += step
            elif op[0] == "+":
                for _ in range(len(op) - 1):
                    cols.append((None, lpos, "I")); lpos += step
            else:
                for _ in range(len(op) - 1):
                    cols.append((u, None, "D")); u += 1
        alns.append(dict(strand=strand, mapq=int(f[11]), cols=cols, ts=ts + 1, te=te, qs=qs + 1, qe=qe))
    alns.sort(key=lambda x: x["ts"])
    return alns

PA = {(i + 1, i + 2): pair_columns(TR[i], TR[i + 1]) for i in range(4)}

# ---------------------------------------------------------------- zones, in the drawn coordinates of track 2 (= genome - 294,042)
D2 = lambda g: TR[1]["g2d"](g)
ZONES2 = [("left end", D2(297043), D2(299669)), ("middle", D2(299670), D2(304325)), ("right end", D2(304326), D2(306620))]
TRD2 = (D2(300170), D2(300594))
EL2 = (D2(297043), D2(306620))
assert ZONES2[0][1] == TR[1]["del"][0] and ZONES2[2][2] == TR[1]["del"][1]

# position maps: m[t][pos of track t] = drawn position of track 2 (aligned columns only)
M = {2: {p: p for p in range(1, TR[1]["L"] + 1)}}
M[1] = {}
for al in PA[(1, 2)]:
    for u, l, k in al["cols"]:
        if u and l and k in "MX": M[1][u] = l
for t in (3, 4, 5):                                           # pair (t-1, t): upper t-1, lower t
    M[t] = {}
    for al in PA[(t - 1, t)]:
        for u, l, k in al["cols"]:
            if u and l and k in "MX" and u in M[t - 1]: M[t][l] = M[t - 1][u]

def zone_of_track2(x):
    for nm, s, e in ZONES2:
        if s <= x <= e: return nm
    return "flank"

def zone_array(t):
    """zone name of every drawn position of track t: by the track-2 coordinate it aligns to (through the chain of pairs); an unaligned
    position takes the nearest aligned neighbours: both neighbours at the ends of the track-2 unaligned block = 'TRD block'"""
    L = TR[t - 1]["L"]; m = M[t]
    left, right = [None] * (L + 2), [None] * (L + 2)
    last = None
    for p in range(1, L + 1):
        if p in m: last = m[p]
        left[p] = last
    last = None
    for p in range(L, 0, -1):
        if p in m: last = m[p]
        right[p] = last
    z = {}
    for p in range(1, L + 1):
        if p in m: z[p] = zone_of_track2(m[p]); continue
        lft, rgt = left[p], right[p]
        if lft is not None and rgt is not None and lft >= TRD2[0] - 1 and lft <= TRD2[0] - 1 + 3 and rgt >= TRD2[1] + 1 - 3 and rgt <= TRD2[1] + 1 + 100: z[p] = "TRD block"
        elif lft is not None and rgt is not None and zone_of_track2(lft) == zone_of_track2(rgt) and zone_of_track2(lft) != "flank": z[p] = zone_of_track2(lft)
        else: z[p] = "unaligned"
    return z

ZA = {t: zone_array(t) for t in (1, 2, 3, 4, 5)}
# the track-2 TRD block itself is unaligned to track 3 by construction; track 2 positions in it
for p in range(TRD2[0], TRD2[1] + 1): ZA[2][p] = "TRD block"
TRD_BLOCK = {}
for t in (2, 3, 4, 5):
    ps = [p for p, z in ZA[t].items() if z == "TRD block"]
    TRD_BLOCK[t] = (min(ps), max(ps), len(ps)) if ps else None
print("TRD block per track (drawn):", TRD_BLOCK)

# ---------------------------------------------------------------- ribbons: windows of 200 bp of the upper track, cut at indels >= 50 bp
def segments(cols, minindel=50):
    seg, run_k, run_n, cur = [], None, 0, []
    out = []
    i = 0
    n = len(cols)
    cur = []
    while i < n:
        k = cols[i][2]
        if k in "ID":
            j = i
            while j < n and cols[j][2] == k: j += 1
            if j - i >= minindel:
                if cur: out.append(cur)
                cur = []
            else: cur.extend(cols[i:j])
            i = j
        else:
            cur.append(cols[i]); i += 1
    if cur: out.append(cur)
    return out

RIB = []
for (tu, tl), alns in PA.items():
    for al in alns:
        for seg in segments(al["cols"]):
            seg = [c for c in seg]
            while seg and seg[0][2] in "ID": seg = seg[1:]
            while seg and seg[-1][2] in "ID": seg = seg[:-1]
            if not seg: continue
            # cut into windows of 200 upper bases (columns with an upper base); gap columns without an upper base join the open window
            wins, cur, nu = [], [], 0
            for c in seg:
                cur.append(c)
                if c[0] is not None: nu += 1
                if nu == BIN: wins.append(cur); cur, nu = [], 0
            if cur:
                if wins and nu < 100: wins[-1].extend(cur)
                else: wins.append(cur)
            for w in wins:
                us = [c[0] for c in w if c[0] is not None]; ls = [c[1] for c in w if c[1] is not None]
                if not us or not ls: continue
                ncol = len(w); ndiff = sum(1 for c in w if c[2] != "M")
                RIB.append(dict(pair=f"{tu}-{tl}", upper_track=tu, lower_track=tl, upper_start=min(us), upper_end=max(us), lower_start=min(ls), lower_end=max(ls),
                                strand=al["strand"], columns=ncol, differences=ndiff, identity=round(1 - ndiff / ncol, 5)))
print("ribbon windows", len(RIB))

# ---------------------------------------------------------------- zone summary per pair
def gcoord(t, d): return TR[t - 1]["d2g"](d)
ZROWS = []
ZORDER = ["left end", "TRD block", "middle", "right end"]
for (tu, tl), alns in PA.items():
    cols = [c for al in alns for sg in segments(al["cols"]) for c in sg]     # indels >= 50 bp are breaks, not differences (as for the ribbons)
    stats = {}
    last_zone = "unaligned"
    for u, l, k in cols:
        if tu == 1:
            x = M[1].get(u) if u else None
            zn = "left flank" if u is not None and u <= TR[0]["dsite"] else ("right flank" if u is not None else None)     # by the insertion site of the empty-site track
        else:
            zn = ZA[tu].get(u) if u else None
        if zn is None: zn = last_zone
        last_zone = zn
        s = stats.setdefault(zn, dict(columns=0, differences=0, up=[], lo=[]))
        s["columns"] += 1; s["differences"] += (k != "M")
        if u: s["up"].append(u)
        if l: s["lo"].append(l)
    names = ["left flank", "right flank"] if tu == 1 else ZORDER
    allc = sum(s["columns"] for z, s in stats.items() if z in names); alld = sum(s["differences"] for z, s in stats.items() if z in names)
    for zn in names:
        s = stats.get(zn)
        if zn == "TRD block" and not s:
            ub, lb = (TRD_BLOCK.get(tu), TRD_BLOCK.get(tl))
            ZROWS.append(dict(pair=f"{tu}-{tl}", zone=zn, columns=0, differences="", identity="", upper_start=ub[0] if ub else "", upper_end=ub[1] if ub else "",
                              lower_start=lb[0] if lb else "", lower_end=lb[1] if lb else "", note="unaligned: no alignment column; bases of the block in the upper / lower track = %s / %s" % (ub[2] if ub else "", lb[2] if lb else "")))
            continue
        if not s: continue
        ZROWS.append(dict(pair=f"{tu}-{tl}", zone=zn, columns=s["columns"], differences=s["differences"], identity=round(1 - s["differences"] / s["columns"], 5),
                          upper_start=min(s["up"]), upper_end=max(s["up"]), lower_start=min(s["lo"]), lower_end=max(s["lo"]), note=""))
    if tu != 1:
        ZROWS.append(dict(pair=f"{tu}-{tl}", zone="aligned element (all zones)", columns=allc, differences=alld, identity=round(1 - alld / allc, 5), upper_start="", upper_end="", lower_start="", lower_end="",
                          note="sum of the aligned zones above (an unaligned block adds no column)"))
for z in ZROWS: print(z["pair"], z["zone"], z["columns"], z["differences"], z["identity"], z["upper_start"], z["upper_end"], z["lower_start"], z["lower_end"])

# ---------------------------------------------------------------- Res: intact or broken in every copy (alignment of the track 3 Res CDS to each window)
RES3 = next(g for g in GENES if g["t"] == 3 and g["gffname"] == "ResIII")
res_cds = TR[2]["seq"][RES3["ds"] - 1:RES3["de"]]
write_fa(f"{WORK}/res3_cds.fa", "res3_cds", res_cds)
RESCHK = {}
for T in TR[1:]:
    paf = run([MM2, "-cx", "asm20", "--cs", "--secondary=no", f"{WORK}/track{T['t']}.fa", f"{WORK}/res3_cds.fa"]).splitlines()
    # the CDS may align in several pieces (a frameshift or a deletion splits an alignment); walk each piece, record the indels in the CDS frame
    events, pieces = [], []
    for l in paf:
        f = l.split("\t")
        qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8])
        cs = [x for x in f[12:] if x.startswith("cs:Z:")][0][5:]
        q, t_ = qs, ts                                       # 0-based next query (CDS) / target (window) base
        pieces.append((qs + 1, qe, ts + 1, te))
        for op in parse_cs(cs):
            if op[0] == ":": q += int(op[1:]); t_ += int(op[1:])
            elif op[0] == "*": q += 1; t_ += 1
            elif op[0] == "+":                              # extra CDS bases missing in the copy: a deletion in the copy
                events.append(("deletion in copy", q + 1, len(op) - 1, t_ + 1)); q += len(op) - 1
            else:                                           # extra bases in the copy
                events.append(("insertion in copy", q + 1, len(op) - 1, t_ + 1)); t_ += len(op) - 1
    fs = [e for e in events if e[2] % 3]
    # the copy's own sequence over the span of the alignment, read in the CDS frame, count in-frame stops per piece
    stops = []
    for (qs_, qe_, ts_, te_) in pieces:
        seg = T["seq"][ts_ - 1:te_]
        frame = (3 - (qs_ - 1) % 3) % 3
        pr = translate(seg[frame:])
        stops += [(ts_ + frame + 3 * i) for i, c in enumerate(pr) if c == "*"]
    # prodigal ORFs of the copy over the Res stretch
    orfs = [(g["ds"], g["de"], g["aa"]) for g in GENES if g["t"] == T["t"] and g["dstrand"] == "+" and g["de"] >= min(p[2] for p in pieces) and g["ds"] <= max(p[3] for p in pieces) and g["fam"] == RES3["fam"]]
    RESCHK[T["t"]] = dict(pieces=pieces, events=events, frameshifts=fs, stops=stops, orfs=orfs)
    print("Res check track", T["t"], "pieces", pieces, "indels", events, "frameshifts", fs, "in-frame stops at", stops[:10], "ORFs", orfs)

# ---------------------------------------------------------------- gene classes and names
def overlap(a0, a1, b0, b1): return max(0, min(a1, b1) - max(a0, b0) + 1)
FAMNAME = {}
for g in GENES:
    if g["gffname"]:
        FAMNAME.setdefault(g["fam"], g["gffname"])
FAMCLS = {f: classify(n) for f, n in FAMNAME.items()}
FAMAA = {}
for g in GENES: FAMAA[g["fam"]] = max(FAMAA.get(g["fam"], 0), g["aa"])
for g in GENES:
    T = TR[g["t"] - 1]
    inel = T["del"] is not None and overlap(g["ds"], g["de"], *T["del"]) >= 0.5 * (g["de"] - g["ds"] + 1)
    cls0 = FAMCLS.get(g["fam"], "")
    g["fname"] = FAMNAME.get(g["fam"], "")
    g["gfftrack"] = bool(g["gffname"])
    if cls0 == "LSR": g["cls"], g["name"] = "LSR", "LSR"
    elif inel and cls0 in ("Mod", "UvrD", "HTH"): g["cls"], g["name"] = cls0, cls0
    elif inel and cls0 == "Res":
        frag = g["aa"] < 0.85 * FAMAA[g["fam"]]
        g["cls"], g["name"] = "Res", "Res fragment" if frag else "Res"
    elif inel: g["cls"], g["name"] = "hypothetical", ""
    else: g["cls"], g["name"] = "flanking gene", g["fname"] if g["gffname"] or g["fname"] else ""
    if g["name"] == "hypothetical protein": g["name"] = ""
    notes = []
    if g["partial"] != "00": notes.append("partial ORF at the window edge")
    if g["gffname"]: notes.append(f"GFF3 name {g['gffname']} {g['gffspan']}")
    elif g["fname"]: notes.append(f"name by protein homology ({g['fname']})")
    if g["cls"] == "Res": notes.append("intact ORF %d aa" % g["aa"] if g["name"] == "Res" else "fragment of a Res gene broken by frameshifts; %d aa of %d" % (g["aa"], FAMAA[g["fam"]]))
    g["notes"] = "; ".join(notes)

# ---------------------------------------------------------------- genes of identical sequence get one call: the element genes of track 2 are the reference;
# a gene whose nucleotide sequence (drawn strand) occurs 100 % identical over its full length in another oriented window is placed there with the
# same extent, class and name, and the prodigal calls of that track overlapping it by >= 50 % are dropped (prodigal chooses differently on identical DNA)
PLACED = []
REF = [g for g in GENES if g["t"] == 2 and g["cls"] not in ("flanking gene",)]
for tt in (3, 4, 5):
    T = TR[tt - 1]
    for rg in REF:
        sq = TR[1]["seq"][rg["ds"] - 1:rg["de"]]
        pos = T["seq"].find(sq)
        if pos < 0 or T["seq"].find(sq, pos + 1) >= 0: continue
        ds, de = pos + 1, pos + len(sq)
        dropped = []
        for g in list(GENES):
            if g["t"] != tt or g.get("placed"): continue
            ov = overlap(g["ds"], g["de"], ds, de)
            if ov >= 0.5 * min(g["de"] - g["ds"] + 1, de - ds + 1) and ov > 0:
                dropped.append((g["ds"], g["de"], g["aa"])); GENES.remove(g)
        gs, ge = sorted((T["d2g"](ds), T["d2g"](de)))
        ng = dict(t=tt, contig=T["contig"], ds=ds, de=de, dstrand=rg["dstrand"], aa=rg["aa"], cls=rg["cls"], name=rg["name"], partial="00", gs=gs, ge=ge,
                  gstrand=rg["dstrand"] if T["ori"] == "+" else ("-" if rg["dstrand"] == "+" else "+"), placed=True,
                  notes="placed from track 2, identical sequence (track 2 drawn %d-%d); prodigal calls dropped: %s" % (rg["ds"], rg["de"], dropped or "none"), fam=rg["fam"])
        GENES.append(ng); PLACED.append((tt, rg["name"] or rg["cls"], rg["ds"], rg["de"], ds, de, dropped))
for x in PLACED: print("placed", x)
GENES.sort(key=lambda g: (g["t"], g["ds"]))

genes_rows = []
for g in GENES:
    T = TR[g["t"] - 1]
    genes_rows.append(dict(track=g["t"], contig=g["contig"], genome_start=g["gs"], genome_end=g["ge"], strand=g["gstrand"], drawn_start=g["ds"], drawn_end=g["de"], drawn_strand=g["dstrand"],
                           **{"class": g["cls"]}, name=g["name"], aa=g["aa"], note=g["notes"]))
for T in TR:
    ed, strand, s, e = T["trna"]
    gs, ge = sorted((T["d2g"](s), T["d2g"](e)))
    genes_rows.append(dict(track=T["t"], contig=T["contig"], genome_start=gs, genome_end=ge, strand="+" if T["ori"] == "+" else "-", drawn_start=s, drawn_end=e, drawn_strand=strand,
                           **{"class": "tRNA"}, name="tRNA-Pro", aa="", note=f"located by edlib (infix) with the {'76 bp tRNA-Pro of track 2' if T['t'] <= 2 else '79 bp tRNA-Pro of track 3 (GFF3 3,078,342-3,078,420)'}; {ed} edits" + ("; weak match (a different tRNA-Pro), position agrees with the other tracks" if ed > 10 else "")))
genes_rows.sort(key=lambda r: (r["track"], r["drawn_start"]))

def wcsv(name, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(f"{SD}/{name}", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
wcsv("genes.csv", genes_rows)
wcsv("ribbons.csv", RIB)

tracks_rows = []
LABEL = {1: "Nomurabacteria", 2: "Nomurabacteria", 3: "Syntrophorhabdus", 4: "Syntrophorhabdus", 5: "Katanobacteria"}
for T in TR:
    el = T["del"]
    ed, strand, s, e = T["trna"]
    trd = TRD_BLOCK.get(T["t"])
    tracks_rows.append(dict(track=T["t"], label=LABEL[T["t"]], contig=T["contig"], contig_length=len(SEQ[T["contig"]]), window_start=T["lo"], window_end=T["hi"], window_length=T["L"],
                            orientation_drawn="forward" if T["ori"] == "+" else "reverse", has_element="yes" if el else "no (empty site)",
                            element_genome_start=T["el"][0] if el else "", element_genome_end=T["el"][1] if el else "", element_length=(T["el"][1] - T["el"][0] + 1) if el else "",
                            element_drawn_start=el[0] if el else "", element_drawn_end=el[1] if el else "",
                            empty_site_after_genome_pos=T["site"] if not el else "", empty_site_after_drawn_pos=T["dsite"] if not el else "",
                            trna_drawn_start=s, trna_drawn_end=e, trd_block_drawn_start=trd[0] if trd else "", trd_block_drawn_end=trd[1] if trd else "",
                            trd_block_bp=trd[2] if trd else "", draw_left_genome=T["d2g"](1), draw_right_genome=T["d2g"](T["L"]),
                            note="drawn reverse complemented" if T["ori"] == "-" else ""))
wcsv("tracks.csv", tracks_rows)

zr = []
for z in ZROWS:
    tu, tl = (int(x) for x in z["pair"].split("-"))
    row = dict(pair=z["pair"], zone=z["zone"], columns=z["columns"], differences=z["differences"], identity=z["identity"],
               upper_track=tu, lower_track=tl, upper_drawn_start=z["upper_start"], upper_drawn_end=z["upper_end"], lower_drawn_start=z["lower_start"], lower_drawn_end=z["lower_end"])
    for nm, t, a_, b_ in (("upper", tu, z["upper_start"], z["upper_end"]), ("lower", tl, z["lower_start"], z["lower_end"])):
        if a_ != "": g0, g1 = sorted((TR[t - 1]["d2g"](a_), TR[t - 1]["d2g"](b_))); row[f"{nm}_genome_start"], row[f"{nm}_genome_end"] = g0, g1
        else: row[f"{nm}_genome_start"] = row[f"{nm}_genome_end"] = ""
    row["note"] = z["note"]
    zr.append(row)
wcsv("zones.csv", zr)

# Res table
rr = []
for t, r in RESCHK.items():
    rr.append(dict(track=t, contig=TR[t - 1]["contig"], res_orfs="; ".join(f"{s}-{e} ({aa} aa)" for s, e, aa in r["orfs"]),
                   status="intact (one ORF, no frameshift)" if len(r["orfs"]) == 1 and not r["frameshifts"] else "broken (%d frameshifting indels, %d ORFs)" % (len(r["frameshifts"]), len(r["orfs"])),
                   frameshifts_cds_pos_and_drawn_pos="; ".join(f"{k} {n} bp at CDS base {q}, window base {tp}" for k, q, n, tp in r["frameshifts"]),
                   in_frame_stops_before_the_end=sum(1 for s in r["stops"] if s < r["pieces"][-1][3] - 5)))
wcsv("res_check.csv", rr)
print(open(f"{SD}/res_check.csv").read())


# ================================================================ PROTEIN COMPARISON (tracks 2 and 3), for bench/plot_lsr_mosaic_element_protein_map.py
ALLELE_FA = f"{F}/share/cpr_host_pairs_bam_2026-12-14/pair5_wwtp_slu1_192_C.fa"
AL_EL = (251406, 260982)                                      # the element in the Finddel insertion allele of wwtp_slu1_192_C (1-based), same orientation as track 2
ALL = "".join(l.strip() for l in open(ALLELE_FA) if not l.startswith(">")).upper()
assert open(ALLELE_FA).read().count(">") == 1
ALWIN = ALL[AL_EL[0] - 1 - FL:AL_EL[1] + FL]                  # element +- 3 kb, as the windows of the figure
write_fa(f"{WORK}/allele_window.fa", "pair5_wwtp_slu1_192_C_allele", ALWIN)
# (1) the allele against the track 2 window
paf = run([MM2, "-cx", "asm20", "--cs", "--secondary=no", f"{WORK}/track2.fa", f"{WORK}/allele_window.fa"]).splitlines()
assert len(paf) == 1, paf
f_ = paf[0].split("\t")
a_qs, a_ts = int(f_[2]), int(f_[7])
q_, t_ = a_qs, a_ts
ALDIFF = []                                                   # (kind, track 2 drawn position, bases, allele position in the window)
for op in parse_cs([x for x in f_[12:] if x.startswith("cs:Z:")][0][5:]):
    if op[0] == ":": q_ += int(op[1:]); t_ += int(op[1:])
    elif op[0] == "*": ALDIFF.append(("mismatch", t_ + 1, op[1:], q_ + 1)); q_ += 1; t_ += 1
    elif op[0] == "+": ALDIFF.append(("extra in allele", t_ + 1, op[1:].upper(), q_ + 1)); q_ += len(op) - 1
    else: ALDIFF.append(("missing in allele", t_ + 1, op[1:].upper(), q_ + 1)); t_ += len(op) - 1
RES_FS = [(k, p, b) for k, p, b in [(e[0], e[1], e[2]) for e in ALDIFF]]
RES_SPAN2 = (min(g["ds"] for g in GENES if g["t"] == 2 and g["cls"] == "Res"), max(g["de"] for g in GENES if g["t"] == 2 and g["cls"] == "Res"))
FSPOS = [e for e in ALDIFF if RES_SPAN2[0] <= e[1] <= RES_SPAN2[1]]
OTHERDIFF = [e for e in ALDIFF if not (RES_SPAN2[0] <= e[1] <= RES_SPAN2[1])]
print("allele vs track 2: alignment covers allele window %s-%s and track 2 window %s-%s; differences %d, in the Res span %s: %d, elsewhere: %s" % (
    f_[2], f_[3], f_[7], f_[8], len(ALDIFF), RES_SPAN2, len(FSPOS), OTHERDIFF))
print("Res-span differences:", FSPOS)
# (2) the Res protein of the read-supported allele: the track 3 Res CDS aligned to the allele window, translated
paf = run([MM2, "-cx", "asm20", "--cs", "--secondary=no", f"{WORK}/allele_window.fa", f"{WORK}/res3_cds.fa"]).splitlines()
f_ = paf[0].split("\t")
RES_ALLELE_NT = ALWIN[int(f_[7]):int(f_[8])]
RES_ALLELE_PROT = translate(RES_ALLELE_NT)
assert RES_ALLELE_PROT.endswith("*") and RES_ALLELE_PROT.count("*") == 1, RES_ALLELE_PROT.count("*")
RES_ALLELE_PROT = RES_ALLELE_PROT[:-1]
print("allele Res CDS", len(RES_ALLELE_NT), "nt,", len(RES_ALLELE_PROT), "aa, one terminal stop, allele window span", f_[7], f_[8])

def prot_of(t, ds, de, st):
    nt = TR[t - 1]["seq"][ds - 1:de]
    c = nt if st == "+" else rc(nt)
    p = translate(c)
    return p[:-1] if p.endswith("*") else p

def nw(q, t):
    r = edlib.align(q, t, mode="NW", task="path")
    cols, qi, ti = [], 0, 0
    for n, op in re.findall(r"(\d+)([=XID])", r["cigar"]):
        for _ in range(int(n)):
            if op in "=X": cols.append((qi + 1, ti + 1, op == "=")); qi += 1; ti += 1
            elif op == "I": cols.append((qi + 1, None, False)); qi += 1          # in the query (upper) only
            else: cols.append((None, ti + 1, False)); ti += 1
    return cols

PGENES = []        # (label, class, track 2 gene dict, track 3 gene dict, protein 2, protein 3, drawn extent 2, drawn extent 3)
def pick(t, cls):
    gs = [g for g in GENES if g["t"] == t and g["cls"] == cls and TR[t - 1]["del"][0] <= g["ds"] <= TR[t - 1]["del"][1] + 100] if cls != "LSR" else [g for g in GENES if g["t"] == t and g["cls"] == "LSR"]
    return gs
PAIRS = []
for lab, cls in (("LSR", "LSR"), ("hypothetical", "hypothetical"), ("HTH", "HTH"), ("Mod", "Mod"), ("Res", "Res"), ("UvrD", "UvrD")):
    g2, g3 = pick(2, cls), pick(3, cls)
    assert g3 and len(g3) == 1, (lab, g3)
    g3 = g3[0]
    if cls == "Res":
        ext2 = (RES_SPAN2[0], RES_SPAN2[1], "+"); p2 = RES_ALLELE_PROT; src2 = "Finddel insertion allele pair5_wwtp_slu1_192_C (read-supported frame)"
    else:
        assert len(g2) == 1, (lab, g2); g2 = g2[0]
        ext2 = (g2["ds"], g2["de"], g2["dstrand"]); p2 = prot_of(2, *ext2); src2 = "assembled sequence of track 2 (prodigal / placed call)"
    ext3 = (g3["ds"], g3["de"], g3["dstrand"]); p3 = prot_of(3, *ext3)
    PAIRS.append(dict(gene=lab, cls=cls, ext2=ext2, ext3=ext3, p2=p2, p3=p3, src2=src2, cols=nw(p2, p3)))

def ident(cols): return sum(1 for c in cols if c[2]) / len(cols)
MOD = next(p for p in PAIRS if p["gene"] == "Mod")
m_iv = [m.start() + 1 for m in re.finditer("DPPF", MOD["p2"])]; m_i = [m.start() + 1 for m in re.finditer("FCGSG", MOD["p2"])]
print("Mod motifs in the track 2 protein: DPPF at", m_iv, "FCGSG at", m_i)

# ---- Mod: the TRD stretch = the track 2 protein between motif IV (DPPF, aa 127-130) and motif I (FCGSG, aa 340-344)
assert len(m_iv) == 1 and len(m_i) == 1
TRD_AA = (m_iv[0] + 4, m_i[0] - 1)                           # aa 131 to 339 of the track 2 protein
BIN_AA = 20

def cds_of(t, ds, de, st):
    nt = TR[t - 1]["seq"][ds - 1:de]
    c = nt if st == "+" else rc(nt)
    return c

def codon_edges(ext, naa, i):
    """drawn base interval (first, last base, integer) of amino acid i (1-based) of a gene with extent ext = (ds, de, strand): the extent
    is split into naa + 1 equal codons (the last is the stop codon)"""
    ds, de, st = ext
    w = (de - ds + 1) / (naa + 1)
    if st == "+": a, b = ds - 1 + (i - 1) * w, ds - 1 + i * w
    else: a, b = de - i * w, de - (i - 1) * w
    return int(round(a)) + 1, max(int(round(b)), int(round(a)) + 1)

def genome_pair(t, d0, d1):
    return tuple(sorted((TR[t - 1]["d2g"](d0), TR[t - 1]["d2g"](d1))))

def stats(cols, p2cds, p3cds):
    n = len(cols); idn = sum(1 for c in cols if c[2])
    syn = nonsyn = 0
    for q, t, same in cols:
        if q and t:
            c2, c3 = p2cds[3 * (q - 1):3 * q], p3cds[3 * (t - 1):3 * t]
            if same and c2 != c3: syn += 1
            elif not same: nonsyn += 1
    return n, idn, syn, nonsyn

pair_rows, win_rows, fa = [], [], []
for p in PAIRS:
    n2, n3 = len(p["p2"]), len(p["p3"])
    c2 = RES_ALLELE_NT if p["gene"] == "Res" else cds_of(2, *p["ext2"])
    c3 = cds_of(3, *p["ext3"])
    p["c2"], p["c3"] = c2, c3
    ntcols = nw_nt = edlib.align(c2, c3, mode="NW", task="path")
    nt_id = 1 - ntcols["editDistance"] / max(len(c2), len(c3))
    cols = p["cols"]
    n, idn, syn, nonsyn = stats(cols, c2, c3)
    row = dict(gene=p["gene"], part="whole gene", class_=p["cls"], aa_track2=n2, aa_track3=n3, columns=n, identical=idn, identity=round(idn / n, 5),
               codons_identical_aa_but_nt_different=syn, codons_different_aa=nonsyn, nt_edit_distance=ntcols["editDistance"], nt_identity_edlib=round(nt_id, 5),
               track2_drawn_start=p["ext2"][0], track2_drawn_end=p["ext2"][1], track2_strand=p["ext2"][2], track3_drawn_start=p["ext3"][0], track3_drawn_end=p["ext3"][1], track3_strand=p["ext3"][2],
               track2_source=p["src2"], note="")
    pair_rows.append(row)
    fa.append((f">{p['gene']}|track2|wwtp_slu2_4679_C|{p['src2']}", p["p2"])); fa.append((f">{p['gene']}|track3|wwtp_slu1_427_C|prodigal / placed call", p["p3"]))
    if p["gene"] == "Mod":
        qi = {c[0]: k for k, c in enumerate(cols) if c[0]}
        k0, k1 = qi[TRD_AA[0]], qi[TRD_AA[1]]
        inside = cols[k0:k1 + 1]; outside = cols[:k0] + cols[k1 + 1:]
        lo_ = [c[1] for c in inside if c[1]]
        # nucleotide identity outside the TRD: the nucleotide alignment cut at the codons of the TRD
        ntal = edlib.align(c2, c3, mode="NW", task="path")
        ntc, qi_, ti_ = [], 0, 0
        for nn, op in re.findall(r"(\d+)([=XID])", ntal["cigar"]):
            for _ in range(int(nn)):
                if op in "=X": ntc.append((qi_ + 1, ti_ + 1, op == "=")); qi_ += 1; ti_ += 1
                elif op == "I": ntc.append((qi_ + 1, None, False)); qi_ += 1
                else: ntc.append((None, ti_ + 1, False)); ti_ += 1
        a0, a1 = 3 * (TRD_AA[0] - 1) + 1, 3 * TRD_AA[1]
        nq = {c[0]: k for k, c in enumerate(ntc) if c[0]}
        j0, j1 = nq[a0], nq[a1]
        nt_in, nt_out = ntc[j0:j1 + 1], ntc[:j0] + ntc[j1 + 1:]
        for part, cc, ntp in (("TRD (track 2 aa %d-%d, between motif IV DPPF and motif I FCGSG)" % TRD_AA, inside, nt_in), ("Mod outside the TRD", outside, nt_out)):
            nn_, ii_, sy_, ns_ = stats(cc, c2, c3)
            r2 = dict(row); r2.update(part=part, columns=nn_, identical=ii_, identity=round(ii_ / nn_, 5), codons_identical_aa_but_nt_different=sy_, codons_different_aa=ns_,
                                      nt_edit_distance=sum(1 for c in ntp if not c[2]), nt_identity_edlib=round(sum(1 for c in ntp if c[2]) / len(ntp), 5),
                                      note="nt identity = identical / columns of the nucleotide alignment cut at the codons of the TRD")
            if part.startswith("TRD"):
                a_ = codon_edges(p["ext2"], n2, TRD_AA[0])[0], codon_edges(p["ext2"], n2, TRD_AA[1])[1]
                b_ = codon_edges(p["ext3"], n3, min(lo_))[0], codon_edges(p["ext3"], n3, max(lo_))[1]
                r2.update(aa_track2=TRD_AA[1] - TRD_AA[0] + 1, aa_track3=max(lo_) - min(lo_) + 1,
                          track2_drawn_start=min(a_), track2_drawn_end=max(a_), track3_drawn_start=min(b_), track3_drawn_end=max(b_))
            if part.startswith("Mod outside"):
                r2.update(aa_track2=n2 - (TRD_AA[1] - TRD_AA[0] + 1), aa_track3=n3 - (max(lo_) - min(lo_) + 1))
            pair_rows.append(r2)
    # windows of 20 amino acids of the upper (track 2) protein
    wins, cur, nu = [], [], 0
    for c in cols:
        cur.append(c)
        if c[0]: nu += 1
        if nu == BIN_AA: wins.append(cur); cur, nu = [], 0
    if cur:
        if wins and nu < 10: wins[-1].extend(cur)
        else: wins.append(cur)
    for k, w in enumerate(wins, 1):
        us = [c[0] for c in w if c[0]]; ls = [c[1] for c in w if c[1]]
        ident_ = sum(1 for c in w if c[2]) / len(w)
        rw = dict(gene=p["gene"], window=k, upper_aa_start=min(us), upper_aa_end=max(us), lower_aa_start=min(ls) if ls else "", lower_aa_end=max(ls) if ls else "",
                  columns=len(w), identical=sum(1 for c in w if c[2]), identity=round(ident_, 5))
        ua, ub = zip(codon_edges(p["ext2"], n2, min(us)), codon_edges(p["ext2"], n2, max(us)))
        ud0, ud1 = min(ua + ub), max(ua + ub)
        rw.update(upper_drawn_start=ud0, upper_drawn_end=ud1, upper_strand=p["ext2"][2])
        gu = genome_pair(2, ud0, ud1); rw.update(upper_genome_start=gu[0], upper_genome_end=gu[1])
        if ls:
            la, lb = zip(codon_edges(p["ext3"], n3, min(ls)), codon_edges(p["ext3"], n3, max(ls)))
            ld0, ld1 = min(la + lb), max(la + lb)
            gl = genome_pair(3, ld0, ld1)
            rw.update(lower_drawn_start=ld0, lower_drawn_end=ld1, lower_strand=p["ext3"][2], lower_genome_start=gl[0], lower_genome_end=gl[1], note="")
        else:
            rw.update(lower_drawn_start="", lower_drawn_end="", lower_strand=p["ext3"][2], lower_genome_start="", lower_genome_end="", note="gap in the lower protein, no ribbon")
        win_rows.append(rw)

def wcsv2(name, rows):
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(f"{SD}/{name}", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[c.rstrip("_") for c in cols]); w.writeheader()
        for r in rows: w.writerow({k.rstrip("_"): v for k, v in r.items()})
wcsv2("protein_pairs.csv", pair_rows)
wcsv2("protein_windows.csv", win_rows)
with open(f"{SD}/protein_sequences.fasta", "w") as fh:
    for h, s_ in fa: fh.write(h + "\n" + "\n".join(s_[i:i + 80] for i in range(0, len(s_), 80)) + "\n")
wcsv2("allele_vs_track2.csv", [dict(kind=k, track2_drawn_position=p_, track2_genome_position=TR[1]["d2g"](p_), bases=b, allele_window_position=q, in_res_span=int(RES_SPAN2[0] <= p_ <= RES_SPAN2[1]),
                                    allele_position=AL_EL[0] - 1 - FL + q) for (k, p_, b, q) in ALDIFF])
fs_rows = [dict(track2_drawn_position=p_, track2_genome_position=TR[1]["d2g"](p_), kind=k, bases=b) for (k, p_, b, q) in FSPOS]
wcsv2("protein_frameshifts.csv", fs_rows)
# the genes drawn in the protein figure: genes.csv of tracks 2 and 3 with the three Res fragments of track 2 replaced by ONE Res gene
pg = []
for r in genes_rows:
    if r["track"] not in (2, 3): continue
    if r["track"] == 2 and r["name"] == "Res fragment": continue
    pg.append(dict(r))
r0 = next(r for r in genes_rows if r["track"] == 2 and r["name"] == "Res fragment")
pg.append(dict(track=2, contig=r0["contig"], genome_start=TR[1]["d2g"](RES_SPAN2[0]), genome_end=TR[1]["d2g"](RES_SPAN2[1]), strand="+", drawn_start=RES_SPAN2[0], drawn_end=RES_SPAN2[1], drawn_strand="+",
               **{"class": "Res"}, name="Res", aa=len(RES_ALLELE_PROT), note="reading frame of the reads (Finddel insertion allele): drawn as one gene over the span of the three ORFs of the assembly"))
pg.sort(key=lambda r: (r["track"], int(r["drawn_start"])))
wcsv("protein_genes.csv", pg)
for r in pair_rows:
    print(r["gene"], "|", r["part"][:30], "| aa", r["aa_track2"], r["aa_track3"], "cols", r["columns"], "ident", r["identical"], f"{r['identity']*100:.2f}", "| syn", r["codons_identical_aa_but_nt_different"], "nonsyn", r["codons_different_aa"], "| nt id", r["nt_identity_edlib"])
