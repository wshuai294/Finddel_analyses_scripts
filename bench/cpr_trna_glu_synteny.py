"""Synteny of the four element alleles at tRNA-Glu(TTC) of Sacchari_3 and the copies of the tRNA 3' end inside them (shuai 2026-11-10:
"For the four elements at tRNA-Glu, draw a synteny plot ... it inserts into a tRNA site, it interrupts a tRNA, so we should mark the
5' and 3' of the tRNA, mark all of their copies in the element").

A fifth track, on top, is the empty site (no Cu-ICE core; shuai 2026-11-10 "ok" to adding it).

Input: the windows and the feature table of bench/cpr_site_gene_maps.py (site_gene_maps/windows.fna, orfs.faa, the source data CSV).
  links    blastn (-task blastn, >= 200 bp, e <= 1e-10) between the windows of consecutive tracks; for ORF pairs that no nucleotide
           block joins, diamond blastp (reciprocal best hit, >= 25 % identity, >= 50 % of both proteins, e <= 1e-5) = homology at protein level only
  copies   the tRNA is intact at the element end; reading in the tRNA's orientation (5' -> 3', then on into the element) the element
           is a row of units (modules), and every unit ENDS with a short copy of the tRNA's 3' terminus. Per unit end: the position
           within +-12 nt of the annotated boundary where the longest exact suffix of the tRNA ends (ties: most identities over the
           last 10 nt, ungapped); the 30 nt before it and the 10 nt after it are written out. The outermost unit end is the far end of
           IE-23.5 (E004); in the three Cu-ICE alleles the same host position lies 1,166 bp beyond the Cu-ICE core (a 1.2 kb segment
           with two genes that IE-23.5 lacks), so that segment is listed as a unit of its own.
           The scan for longer copies (edlib, both strands, the 5' and 3' terminal 10-30 nt at up to 30 % edits) is printed: nothing
           beyond chance outside the unit ends, and no copy of the 5' half at all.
Output: <summary>/trna_glu_synteny/ (blast tables) and the figure's source data under bench/figures/cpr_trna_glu_synteny/
(cpr_trna_glu_synteny_source_data.csv = the features; _links.csv; _att_copies.csv). Plot: bench/plot_cpr_trna_glu_synteny.py.
usage: python bench/cpr_trna_glu_synteny.py <summary dir>   (env finddel; diamond on PATH, blastn from /shared/software/bin)"""
import csv, os, subprocess, sys
import edlib

S = sys.argv[1].rstrip("/"); G = f"{S}/site_gene_maps"; OUT = f"{S}/trna_glu_synteny"; os.makedirs(OUT, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel/bench/figures"; FIG = f"{ROOT}/cpr_trna_glu_synteny"; os.makedirs(FIG, exist_ok=True)
SRC = f"{ROOT}/cpr_site_gene_maps/cpr_site_gene_maps_source_data.csv"
EMPTY = "GLU_empty"
ALONE = "E004_noB"
TRACKS = [EMPTY, "E001", "E020", "E018", "E004", ALONE]   # top to bottom: consecutive tracks share the flanks, the Cu-ICE core, the core, module B, the 15.6 kb element
BLASTN = "/shared/software/bin/blastn"
SEG12 = "1.2 kb segment"
RC = str.maketrans("ACGT", "TGCA")
def rc(s): return s[::-1].translate(RC)
def run(cmd): subprocess.run(cmd, shell=True, check=True)


def fasta(fn):
    d = {}; k = None
    for l in open(fn):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


win = fasta(f"{G}/windows.fna"); R = [r for r in csv.DictReader(open(SRC)) if r["allele"] in TRACKS]
for r in R:
    for k in ("start", "end", "el_start", "el_end"): r[k] = int(r[k])
# The empty site (allele_reads/constructs.tsv GLU_empty = Sacchari_3 without 314,198-348,574, the Finddel DEL of RES_22_07_14_D1_D1_B;
# 8 reads in 7 of the 30 RES samples, cpr_site_matrix source data) is the E001 window without the Cu-ICE core: its features are the
# host rows of E001, shifted (not called again; the core LSR, whose ORF runs over the junction into the tRNA, goes with the core).
e0, e1 = next((r["el_start"], r["el_end"]) for r in R if r["allele"] == "E001"); SRCLOC = {}
win[EMPTY] = win["E001"][:e0 - 1] + win["E001"][e1:]
assert win[EMPTY] in fasta(f"{S}/allele_reads/constructs_tRNA-Glu_TTC.fa")[EMPTY]
for r in [r for r in R if r["allele"] == "E001" and r["where"] == "host" and (r["end"] < e0 or r["start"] > e1)]:
    sh = e1 - e0 + 1 if r["start"] > e1 else 0; loc = EMPTY + "_" + r["locus"].split("_")[-1] if r["locus"] else ""
    if loc: SRCLOC[loc] = r["locus"]
    R.append(dict(r, allele=EMPTY, name="empty site, no Cu-ICE (8 reads in 7 of 30 samples)", window_bp=str(len(win[EMPTY])), el_start=e0, el_end=e0 - 1, segments="",
                  start=r["start"] - sh, end=r["end"] - sh, locus=loc))
# The 15.6 kb element alone at the tRNA (no module B): 3 reads of 2 samples read from the tRNA straight into the 15.6 kb element
# (bench/cpr_trna_glu_bare_site.py, state "other", next 40 nt = the element's start). The window = the IE-23.5 window without module B
# (cut where module B's TCACCA copy ends, so that the tRNA's own TCACCA takes its place); features = the rows of E004 shifted. The
# element's LSR runs over the cut (its ORF ends inside the neighbour): its end is read on in the new sequence to the first stop codon.
c0 = next(int(r["segments"].split("module B:")[1].split("-")[0]) for r in R if r["allele"] == "E004") + 1      # first base removed (after the copy's last base)
c1 = next(r["el_end"] for r in R if r["allele"] == "E004"); win[ALONE] = win["E004"][:c0 - 1] + win["E004"][c1:]
for r in [r for r in R if r["allele"] == "E004"]:
    if r["start"] >= c0 and r["end"] <= c1: continue                       # module B
    sh = c1 - c0 + 1 if r["start"] > c1 else 0; st, en = r["start"] - sh, r["end"] - sh; wh = r["where"]
    if r["start"] < c0 <= r["end"]:
        if r["strand"] != "+": print("dropped, minus-strand feature over the cut:", r["locus"], r["annotation"]); continue
        en = next(i + 3 for i in range(st - 1, len(win[ALONE]) - 2, 3) if win[ALONE][i:i + 3] in ("TAA", "TAG", "TGA")); wh = "element_boundary"
        print("ORF over the cut read on to its stop:", r["locus"], r["annotation"], r["start"], r["end"], "->", st, en, f"({(en - st + 1) // 3 - 1} aa)")
    elif r["start"] <= c1 < r["end"]: print("dropped, starts in module B:", r["locus"], r["annotation"]); continue
    loc = ALONE + "_" + r["locus"].split("_")[-1] if r["locus"] else ""
    if loc: SRCLOC[loc] = r["locus"]
    R.append(dict(r, allele=ALONE, name="15.6 kb element alone, no module B (3 reads in 2 samples)", window_bp=str(len(win[ALONE])), el_start=r["el_start"], el_end=c0 - 1,
                  segments=f"15.6 kb element:{r['el_start']}-{c0 - 1}", start=st, end=en, locus=loc, where=wh, split_group=""))
EL = {a: next((r["el_start"], r["el_end"]) for r in R if r["allele"] == a) for a in TRACKS}
TR = {a: next(r for r in R if r["allele"] == a and r["feature"] == "tRNA" and "Glu" in r["annotation"]) for a in TRACKS}
assert all(TR[a]["strand"] == "-" and TR[a]["start"] == EL[a][1] + 1 for a in TRACKS)       # the tRNA's 3' end is the base next to the element
trna = rc(win["E001"][TR["E001"]["start"] - 1:TR["E001"]["end"]]); assert all(rc(win[a][TR[a]["start"] - 1:TR[a]["end"]]) == trna for a in TRACKS)

# the outermost unit end: the far end of IE-23.5; the Cu-ICE alleles carry 1,166 bp more between it and the core
far4 = EL["E004"][0]; extra = None
for a in TRACKS[:4]:
    p = win[a].find(win["E004"][far4 - 201:far4 - 1]); assert p >= 0 and win[a].count(win["E004"][far4 - 201:far4 - 1]) == 1
    d = EL[a][0] - (p + 201); assert extra in (None, d); extra = d
print("host position of the far end of IE-23.5 lies", extra, "bp beyond the Cu-ICE core in E001 / E020 / E018")
UNITS = {}                                          # allele -> [(unit, first base, last base)] in window coordinates, the tRNA side last
for a in TRACKS:
    segs = [s.rsplit(":", 1) for s in next(r["segments"] for r in R if r["allele"] == a).split(";") if s]
    u = [(n, int(se.split("-")[0]), int(se.split("-")[1])) for n, se in segs]
    if a not in ("E004", ALONE): u.insert(0, (SEG12, EL[a][0] - extra, EL[a][0] - 1))
    UNITS[a] = u

# ---- features (the figure's main source data): the rows of the gene-map table, the 1.2 kb segment added to the segments column
cols = list(R[0].keys())
with open(f"{FIG}/cpr_trna_glu_synteny_source_data.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, cols); w.writeheader()
    for a in TRACKS:
        sg = ";".join(f"{n}:{s}-{e}" for n, s, e in UNITS[a])
        for r in R:
            if r["allele"] == a: w.writerow(dict(r, segments=sg))

# ---- links between consecutive tracks
for a in TRACKS: open(f"{OUT}/{a}.fna", "w").write(f">{a}\n{win[a]}\n")
orf = {}; k = None
for l in open(f"{G}/orfs.faa"):
    if l.startswith(">"): k = l[1:].strip(); orf[k] = ""
    else: orf[k] += l.strip()
for k_, v in SRCLOC.items(): orf[k_] = orf[v]
pos = {r["locus"]: r for r in R if r["feature"] == "CDS"}
links = []
def covered(iv, blocks): return sum(max(0, min(iv[1], b) - max(iv[0], a) + 1) for a, b in blocks) / (iv[1] - iv[0] + 1)
for q, s in zip(TRACKS, TRACKS[1:]):
    run(f"{BLASTN} -task blastn -query {OUT}/{q}.fna -subject {OUT}/{s}.fna -evalue 1e-10 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' > {OUT}/{q}_{s}.blastn.tsv")
    nb = []
    for l in open(f"{OUT}/{q}_{s}.blastn.tsv"):
        f = l.split()
        if int(f[3]) < 200: continue
        nb.append((int(f[4]), int(f[5]), min(int(f[6]), int(f[7])), max(int(f[6]), int(f[7]))))
        links.append(dict(upper=q, lower=s, kind="nucleotide", upper_start=f[4], upper_end=f[5], lower_start=f[6], lower_end=f[7], identity=f[2], length=f[3], upper_locus="", lower_locus=""))
    for x in (q, s):
        with open(f"{OUT}/{x}.faa", "w") as fh:
            for k_, v in orf.items():
                if k_ in pos and pos[k_]["allele"] == x: fh.write(f">{k_}\n{v}\n")
    bestof = {}
    for x, y in ((q, s), (s, q)):                        # best hit of every ORF in the other track, both directions
        run(f"diamond makedb --in {OUT}/{y}.faa -d {OUT}/{y} --quiet && diamond blastp -q {OUT}/{x}.faa -d {OUT}/{y} -o {OUT}/{x}_{y}.blastp.tsv --quiet "
            f"--very-sensitive --max-target-seqs 5 --evalue 1e-5 --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore")
        for l in open(f"{OUT}/{x}_{y}.blastp.tsv"): bestof.setdefault(l.split()[0], l.split()[1])
    seen = set()
    for l in open(f"{OUT}/{q}_{s}.blastp.tsv"):
        f = l.split()
        if f[0] in seen: continue
        seen.add(f[0])                                   # best hit only, and reciprocal (an HTH regulator finds some HTH in every element)
        if bestof.get(f[1]) != f[0]: continue
        if float(f[2]) < 25 or int(f[3]) < 0.5 * max(int(f[4]), int(f[5])): continue
        a_, b_ = pos[f[0]], pos[f[1]]
        if covered((a_["start"], a_["end"]), [(x[0], x[1]) for x in nb]) >= 0.5 and covered((b_["start"], b_["end"]), [(x[2], x[3]) for x in nb]) >= 0.5: continue
        links.append(dict(upper=q, lower=s, kind="protein", upper_start=a_["start"], upper_end=a_["end"], lower_start=b_["start"], lower_end=b_["end"], identity=f[2], length=f[3], upper_locus=f[0], lower_locus=f[1]))
with open(f"{FIG}/cpr_trna_glu_synteny_links.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(links[0].keys())); w.writeheader(); w.writerows(links)
for q, s in zip(TRACKS, TRACKS[1:]):
    n = [l for l in links if l["upper"] == q and l["kind"] == "nucleotide"]; p = [l for l in links if l["upper"] == q and l["kind"] == "protein"]
    print(f"{q} - {s}: {len(n)} nucleotide blocks, {sum(int(l['length']) for l in n)} bp, identity {min(float(l['identity']) for l in n):.1f}-{max(float(l['identity']) for l in n):.1f} %;",
          f"{len(p)} protein-only pairs", [(l["upper_locus"], l["lower_locus"], l["identity"]) for l in p])

# ---- copies of the tRNA 3' terminus at the unit ends
def suffix(a, b):
    n = 0
    while n < min(len(a), len(b)) and a[-1 - n] == b[-1 - n]: n += 1
    return n
rows = []
for a in TRACKS:
    s = win[a]
    rows.append(dict(allele=a, unit="tRNA-Glu(TTC)", boundary=TR[a]["start"], copy_end=TR[a]["start"], offset=0, seq=trna, following=rc(s[TR[a]["start"] - 11:TR[a]["start"] - 1]), exact_suffix=len(trna), identical_last10=10, unit_bp=len(trna)))
    for n, us, ue in UNITS[a][::-1]:
        best = None
        for p in range(us - 12, us + 13):
            t30 = rc(s[p - 1:p + 29]); key = (suffix(t30, trna), sum(x == y for x, y in zip(t30[-10:], trna[-10:])), -abs(p - us))
            if best is None or key > best[0]: best = (key, p, t30)
        key, p, t30 = best
        rows.append(dict(allele=a, unit=n, boundary=us, copy_end=p, offset=p - us, seq=t30, following=rc(s[p - 11:p - 1]), exact_suffix=key[0], identical_last10=key[1], unit_bp=ue - us + 1))
with open(f"{FIG}/cpr_trna_glu_synteny_att_copies.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print("tRNA-Glu(TTC), 5' -> 3':", trna)
for r in rows: print(f"  {r['allele']:5s} {r['unit']:16s} unit end {r['boundary']:6d} copy ends {r['copy_end']:6d} ({r['offset']:+d})  {r['seq'][-30:]} | {r['following'].lower()}   exact {r['exact_suffix']} nt, {r['identical_last10']}/10")
k6 = trna[-6:]
for a in TRACKS:
    s = win[a]; n = sum(1 for i in range(len(s) - 5) if s[i:i + 6] == rc(k6)); print(f"  background, {a}: {k6} on the tRNA's strand occurs {n} times in the {len(s)} bp window ({len(s) / 4096:.0f} expected by chance)")

# ---- scan for longer copies anywhere (both strands), printed only
print("scan (edlib, both strands): terminal L nt of the tRNA at <= k edits; hits other than the tRNA itself, [window start, end, strand, edits]")
for name, part in (("3'", lambda L: trna[-L:]), ("5'", lambda L: trna[:L])):
    for L, k in ((16, 3), (20, 5), (24, 6), (30, 8), (38, 11)):
        for a in TRACKS:
            hits = []
            for st, q in (("+", part(L)), ("-", rc(part(L)))):
                ss = win[a]
                while True:
                    r = edlib.align(q, ss, mode="HW", task="locations", k=k)
                    if r["editDistance"] < 0: break
                    b, e = r["locations"][0]; ss = ss[:b] + "N" * (e - b + 1) + ss[e + 1:]
                    if not (TR[a]["start"] <= b + 1 <= TR[a]["end"]): hits.append([b + 1, e + 1, st, r["editDistance"]])
            print(f"  {name} {L} nt, k {k}, {a}: {sorted(hits)}")
print("source data:", f"{FIG}/cpr_trna_glu_synteny_source_data.csv", "_links.csv", "_att_copies.csv")
