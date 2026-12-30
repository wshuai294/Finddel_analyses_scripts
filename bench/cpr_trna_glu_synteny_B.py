"""The tRNA-Glu(TTC) site of Sacchari_B (the B-type species): its alleles, the copies of the tRNA 3' end at the unit ends, and the
15.6 kb element (module D of the Sacchari_3 figure) that sits there too (shuai 2026-11-10: "在图里加上 Sacchari_B 的轨道（空位点、E028、
module D + 1.2 kb 单元），并把 Sacchari_B 的拷贝加进图 b 成为一个单独的图"). A separate figure beside bench/cpr_trna_glu_synteny.py.

Tracks (top to bottom): the empty site, the assembly state (E028 = a 0.6 kb and a 1.4 kb unit), module D + the 1.2 kb unit, and as the
reference the 15.6 kb element alone at tRNA-Glu(TTC) of Sacchari_3 (the rows and the window of E004_noB of the Sacchari_3 figure).
  windows  Sacchari_B 185,890-199,913 (the tRNA 191,815-191,889 on the + strand, 6 kb of host on both sides) with one edit each:
           empty = without 191,890-193,913 (the Finddel DEL 191,881-193,905 right-shifted); assembly = as is; module D + 1.2 kb unit =
           191,893-193,884 replaced by the 16,846 bp of the polished walk of RES_RHZ_22_07_14_W1_R1 findel_BND_1 (cross-sample arm:
           enters at 193,885, walks off into the host at 191,892). The windows are WRITTEN AS THE REVERSE COMPLEMENT of Sacchari_B, so
           that they follow the convention of the Sacchari_3 windows (the tRNA on the minus strand, the element before it).
  features pyrodigal trained on the whole Sacchari_B; Pfam 36 (hmmsearch --cut_ga); an ORF that is >= 90 % identical over >= 80 % of
           both proteins to an ORF of the Sacchari_3 element takes that ORF's existing annotation; ORFs that are pieces of ONE Sacchari_3
           ORF (>= 90 %, >= 80 % of the piece) get a split_group and are drawn as one gene, as in the Sacchari_3 figure (the sequence is
           a polished walk consensus: a frameshift there is not evidence of a split gene); cmsearch RF03000 (LOOT RNA).
  links    as in bench/cpr_trna_glu_synteny.py: blastn (-task blastn, >= 200 bp, e <= 1e-10) between consecutive tracks; ORF pairs that
           no nucleotide block joins: diamond blastp reciprocal best hit (>= 25 %, >= 50 % of both, e <= 1e-5).
  copies   as there: per unit end, the position within +-12 nt where the longest exact suffix of the genome's OWN tRNA ends.
  reads    every primary read of the 30 RES samples on Sacchari_B over the site (bams/Sacchari_B/<sample>/Sacchari_B.nc.bam, full
           sequence) aligned to the unit library (mappy map-hifi; hits >= 0.95 identity, a unit version at 95-97 % is marked *): the ordered chain of units it carries and
           the junctions it reads through (unit end to unit start, <= 30 nt apart in the read). Units besides the tracks': a 0.7 kb
           unit (the start of findel_INS_4 of RES_RHZ_22_07_06_D2_R1) and a 667 bp unit (findel_REP_16 of the ms1 run).
Output: <summary>/trna_glu_synteny/sacchari_B/ (work files) and bench/figures/cpr_trna_glu_synteny_B/cpr_trna_glu_synteny_B_
{source_data,links,att_copies,reads}.csv. Plot: bench/plot_cpr_trna_glu_synteny_B.py.
usage: python bench/cpr_trna_glu_synteny_B.py <summary dir>   (env finddel; diamond / blastn / hmmsearch / cmsearch from /shared/software/bin)"""
import collections, csv, glob, os, re, subprocess, sys
import mappy, pysam, pyrodigal

S = sys.argv[1].rstrip("/"); C = os.path.dirname(os.path.dirname(S)); OUT = f"{S}/trna_glu_synteny/sacchari_B"; os.makedirs(OUT, exist_ok=True)
ROOT = "/groups/banfield/projects/multienv/findel/bench/figures"; FIG = f"{ROOT}/cpr_trna_glu_synteny_B"; os.makedirs(FIG, exist_ok=True)
S3FIG = f"{ROOT}/cpr_trna_glu_synteny"; S3T = "E004_noB"; XS = f"{C}/runs/2026-11-06_50c1fe7_xs/Sacchari_B"; MS1 = f"{C}/runs/2026-11-07_ms1/Sacchari_B"
BIN = "/shared/software/bin"; SITE = "tRNA-Glu(TTC)"; FL = 6000
T5, T3 = 191815, 191889                              # the tRNA on Sacchari_B (+ strand; site_homology/trna/Sacchari_B.txt)
U1, U2, UE = 191890, 192487, 193913                  # the assembly's two units: 191,890-192,486 and 192,487-193,913, each ending in TCACCA
RC = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s[::-1].translate(RC)
def run(cmd): subprocess.run(cmd, shell=True, check=True)


def fasta(fn):
    d = {}; k = None
    for l in open(fn):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def alt(vcf, rid):
    for l in open(vcf):
        f = l.split("\t")
        if not l.startswith("#") and f[2] == rid: return int(f[1]), f[4]
    raise SystemExit(f"{rid} not in {vcf}")


fa = pysam.FastaFile(f"{C}/genomes/Complete_B-type_Saccharibacteria-B-RHA_A167__s3961.ctg003980c.fasta"); CTG = fa.references[0]; ref = fa.fetch(CTG)
def g(a, b): return ref[a - 1:b]                     # 1-based closed
trnaB = g(T5, T3); assert trnaB.endswith("TCACCA") and g(U2 - 6, U2 - 1) == "TCACCA" and g(UE - 5, UE) == "TCACCA"
p, a_ = alt(f"{XS}/RES_RHZ_22_07_14_W1_R1_MG_PACBIO/RES_RHZ_22_07_14_W1_R1_MG_PACBIO.findel.vcf", "findel_BND_1"); assert p == 193885 and a_[0] == "." and a_[-1] == g(p, p)
walk = a_[1:-1]                                      # 16,846 bp entering the reference at 193,885; the walk leaves the host at 191,892
i = walk.find("GGTCAAGGGTCACCA") + 15; assert i > 15000 and walk.count("GGTCAAGGGTCACCA") == 1
modD = g(T3 + 1, T3 + 3) + walk[:i]; u12 = walk[i:] + g(193885, UE)        # module D ends with its TCACCA copy; the 1.2 kb unit ends with the assembly's copy
p, a_ = alt(f"{XS}/RES_RHZ_22_07_06_D2_R1_MG_PACBIO/RES_RHZ_22_07_06_D2_R1_MG_PACBIO.findel.vcf", "findel_INS_4"); j = a_.find(walk[i:i + 40]); assert j > 0
x07 = a_[1:j]
p, a_ = alt(f"{MS1}/RES_RHZ_22_07_14_D2_R1_MG_PACBIO/RES_RHZ_22_07_14_D2_R1_MG_PACBIO.findel.vcf", "findel_REP_16"); r667 = a_[1:]
hostL = g(T3 - FL + 1, T3); hostR = g(UE + 1, UE + FL)
N06, N14, N12, ND = "0.6 kb unit", "1.4 kb unit", "1.2 kb unit", "15.6 kb element"
# allele -> units from the tRNA outwards, (name, sequence)
AL = collections.OrderedDict([("B_empty", []), ("B_E028", [(N06, g(U1, U2 - 1)), (N14, g(U2, UE))]), ("B_modD", [(ND, modD), (N12, u12)])])
print("units:", {n: len(s) for u in AL.values() for n, s in u}, "| 0.7 kb unit", len(x07), "| 667 bp unit", len(r667))

# ---- reads: the chain of units of every read at the site
LIB = collections.OrderedDict([("host5", hostL), (N06, g(U1, U2 - 1)), (N14, g(U2, UE)), (ND, modD), (N12, u12), ("0.7 kb unit", x07), ("667 bp unit", r667), ("host3", hostR)])
with open(f"{OUT}/units.fa", "w") as fh:
    for k, v in LIB.items(): fh.write(f">{k.replace(' ', '_')}\n{v}\n")
al = mappy.Aligner(f"{OUT}/units.fa", preset="map-hifi", best_n=20); reads = []
for bam in sorted(glob.glob(f"{C}/bams/Sacchari_B/*/Sacchari_B.nc.bam")):
    sm = os.path.basename(os.path.dirname(bam)).replace("_MG_PACBIO", ""); seen = set()
    for a in pysam.AlignmentFile(bam).fetch(CTG, T3 - 1000, UE + 1000):
        if a.query_name in seen or a.is_secondary or a.is_supplementary or a.query_sequence is None: continue
        seen.add(a.query_name); q = a.query_sequence
        hs = [h for h in al.map(q) if h.mlen / max(1, h.blen) >= 0.95 and h.q_en - h.q_st >= 150]
        def nm(h): return h.ctg.replace("_", " ").replace("host5", "tRNA").replace("host3", "host") + ("" if h.mlen / h.blen >= 0.97 else "*")     # * = a 95-97 % identical version of the unit
        if not hs: continue
        st = collections.Counter(h.strand for h in hs if h.ctg.startswith("host")).most_common(1); st = st[0][0] if st else hs[0].strand
        hs = sorted((h for h in hs if h.strand == st), key=lambda h: h.q_st if st == 1 else -h.q_en)
        chain = [nm(h).replace("tRNA", "host + tRNA") + ("" if h.r_st <= 15 and h.r_en >= h.ctg_len - 15 else f"[{h.r_st + 1}-{h.r_en}]") for h in hs]; jn = []
        for x, y in zip(hs, hs[1:]):
            gap = (y.q_st - x.q_en) if st == 1 else (x.q_st - y.q_en)
            if x.r_en >= x.ctg_len - 15 and y.r_st <= 15 and abs(gap) <= 30: jn.append(f"{nm(x)} | {nm(y)}")
        if not jn: allele = "uninformative (no junction read through)"
        elif any(ND in x for x in jn): allele = "module D"
        elif "tRNA | host" in jn: allele = "empty site"
        elif any(x in jn for x in (f"tRNA | {N06}", f"{N06} | {N14}")): allele = "0.6 kb + 1.4 kb unit (E028, the assembly)"
        elif any("0.7 kb unit" in x for x in jn): allele = "0.7 kb + 1.2 kb unit"
        elif any("667 bp unit" in x for x in jn): allele = "667 bp unit"
        elif f"tRNA | {N12}" in jn: allele = "1.2 kb unit alone"
        elif f"tRNA | {N14}" in jn: allele = "1.4 kb unit alone"
        else: allele = "uninformative (unit | host only)"
        reads.append(dict(sample=sm, read=a.query_name, read_bp=len(q), chain=" > ".join(chain), junctions="; ".join(jn), allele=allele))
with open(f"{FIG}/cpr_trna_glu_synteny_B_reads.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(reads[0].keys())); w.writeheader(); w.writerows(reads)
def nreads(test): x = [r for r in reads if test(r)]; return len(x), len({r["sample"] for r in x})
print("reads at the site:", len(reads)); [print(f"  {k:45s} {v}") for k, v in collections.Counter(r["allele"] for r in reads).most_common()]
JC = collections.Counter(x for r in reads for x in r["junctions"].split("; ") if x); [print(f"  junction {k:32s} {v} reads") for k, v in JC.most_common()]
ne = nreads(lambda r: r["allele"] == "empty site"); na = nreads(lambda r: r["allele"].startswith("0.6 kb"))
nl = nreads(lambda r: f"tRNA | {ND}" in r["junctions"]); nr = nreads(lambda r: f"{ND} | {N12}" in r["junctions"]); nd = nreads(lambda r: r["allele"] == "module D")
nv = nreads(lambda r: f"{ND} | {N06}*" in r["junctions"])
NAME = {"B_empty": f"Sacchari_B, empty site ({ne[0]} reads in {ne[1]} of 30 samples)",
        "B_E028": f"Sacchari_B, 0.6 kb + 1.4 kb unit = the assembly, Finddel E028 ({na[0]} reads in {na[1]} samples)",
        "B_modD": f"Sacchari_B, module D + 1.2 kb unit ({nd[0]} reads with module D in {nd[1]} samples: {nl[0]} tRNA | D, {nr[0]} D | 1.2 kb unit, {nv[0]} D | 0.6 kb unit* | 1.2 kb unit)"}

# ---- windows (reverse complement of Sacchari_B) and features
win = {}; UNITS = {}; EL = {}
for a, us in AL.items():
    fw = hostL + "".join(s for _, s in us) + hostR; W = len(fw); win[a] = rc(fw); UNITS[a] = []; p = FL
    for n, s in us: UNITS[a].insert(0, (n, W - (p + len(s)) + 1, W - p)); p += len(s)        # window order: the tRNA side last
    EL[a] = (FL + 1, W - FL); assert rc(win[a][EL[a][1]:EL[a][1] + 75]) == trnaB
with open(f"{OUT}/windows.fna", "w") as fh:
    for a, s in win.items(): fh.write(f">{a}\n{s}\n")
gf = pyrodigal.GeneFinder(); gf.train(ref.encode()); orf = {}; genes = collections.defaultdict(list)
for a, s in win.items():
    for k, x in enumerate(gf.find_genes(s.encode()), 1):
        orf[f"{a}_{k}"] = x.translate().rstrip("*"); genes[a].append((f"{a}_{k}", x.begin, x.end, "+" if x.strand == 1 else "-", int(x.partial_begin or x.partial_end)))
with open(f"{OUT}/orfs.faa", "w") as fh:
    for k, v in orf.items(): fh.write(f">{k}\n{v}\n")
run(f"{BIN}/hmmsearch --cpu 8 --cut_ga --domtblout {OUT}/pfam36.domtbl -o /dev/null /shared/db/pfam/36/Pfam-A.hmm {OUT}/orfs.faa")
pf = collections.defaultdict(list)
for l in open(f"{OUT}/pfam36.domtbl"):
    if not l.startswith("#"): f = l.split(); pf[f[0]].append((int(f[19]), f[3]))
pf = {k: list(dict.fromkeys(d for _, d in sorted(v))) for k, v in pf.items()}
S3R = [r for r in csv.DictReader(open(f"{S3FIG}/cpr_trna_glu_synteny_source_data.csv")) if r["allele"] == S3T]; s3 = {r["locus"]: r for r in S3R if r["locus"]}
win[S3T] = fasta(f"{S}/trna_glu_synteny/{S3T}.fna")[S3T]; s3faa = fasta(f"{S}/trna_glu_synteny/{S3T}.faa"); orf.update(s3faa)
run(f"{BIN}/diamond makedb --in {S}/trna_glu_synteny/{S3T}.faa -d {OUT}/s3 --quiet && {BIN}/diamond blastp -q {OUT}/orfs.faa -d {OUT}/s3 -o {OUT}/orfs_vs_s3.tsv --quiet "
    f"--very-sensitive --max-target-seqs 1 --evalue 1e-5 --outfmt 6 qseqid sseqid pident length qlen slen")
same = {}; piece = collections.defaultdict(list)       # an ORF that is a piece (>= 80 % of its own length) of a Sacchari_3 element ORF: a gene split by a frameshift
for l in open(f"{OUT}/orfs_vs_s3.tsv"):
    f = l.split()
    if f[0] in same or float(f[2]) < 90 or s3[f[1]]["where"] == "host": continue
    if int(f[3]) >= 0.8 * max(int(f[4]), int(f[5])): same[f[0]] = (f[1], f[2])
    elif int(f[3]) >= 0.8 * int(f[4]): same[f[0]] = (f[1], f[2]); piece[(f[0].rsplit("_", 1)[0], f[1])].append(f[0])
SPLIT = {q: f"{a}_split_{t}" for (a, t), qs in piece.items() if len(qs) > 1 for q in qs}
print("genes split by a frameshift in the Sacchari_B copy (drawn as one gene):", {k: v for k, v in piece.items() if len(v) > 1})
run(f"{BIN}/cmsearch --cpu 8 --cut_ga --tblout {OUT}/loot.tbl -o /dev/null /groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/pattern/RF03000.cm {OUT}/windows.fna")
R = []
for a in AL:
    e0, e1 = EL[a]; base = dict(allele=a, site=SITE, name=NAME[a], window_bp=len(win[a]), el_start=e0, el_end=e1, segments=";".join(f"{n}:{s}-{e}" for n, s, e in UNITS[a]), genome="Sacchari_B")
    for loc, b, e, sd, part in genes[a]:
        wh = "host" if e < e0 or b > e1 + 75 else "element" if b >= e0 and e <= e1 else "element_boundary"
        r = dict(base, feature="CDS", start=b, end=e, strand=sd, where=wh, locus=loc, partial=part, annotation="", function_class="", lsr="", pfam=",".join(pf.get(loc, [])), rep="", rep_identity="", split_group="")
        if loc in same and wh != "host":
            t = s3[same[loc][0]]; r.update(annotation=t["annotation"], function_class=t["function_class"], lsr=t["lsr"], pfam=t["pfam"], rep=t["rep"] or t["locus"], rep_identity=same[loc][1], split_group=SPLIT.get(loc, ""))
        R.append(r)
    R.append(dict(base, feature="tRNA", start=e1 + 1, end=e1 + 75, strand="-", where="host", locus="", partial=0, annotation=SITE, function_class="", lsr="", pfam="", rep="", rep_identity="", split_group=""))
    for l in open(f"{OUT}/loot.tbl"):
        f = l.split()
        if l.startswith("#") or f[0] != a: continue
        b, e = sorted((int(f[7]), int(f[8])))
        R.append(dict(base, feature="LOOT", start=b, end=e, strand=f[9], where="element", locus="", partial=0, annotation=f"LOOT RNA RF03000 (score {f[14]})", function_class="", lsr="", pfam="", rep="", rep_identity="", split_group=""))
for r in R: r["_k"] = (list(AL).index(r["allele"]), r["start"])
R.sort(key=lambda r: r["_k"])
for r in S3R: R.append(dict(r, name="Sacchari_3, module D alone (reference: the 15.6 kb element alone track of the Sacchari_3 figure; 3 reads in 2 samples)", genome="Sacchari_3"))
cols = [c for c in R[0] if c != "_k"]
with open(f"{FIG}/cpr_trna_glu_synteny_B_source_data.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, extrasaction="ignore"); w.writeheader(); w.writerows(R)
TRACKS = list(AL) + [S3T]
for r in R:
    for k in ("start", "end", "el_start", "el_end"): r[k] = int(r[k])
EL[S3T] = (S3R and int(S3R[0]["el_start"]), int(S3R[0]["el_end"])); UNITS[S3T] = [(ND, EL[S3T][0], EL[S3T][1])]
print("annotation taken from the Sacchari_3 element (>= 90 % aa):", len(same), "ORFs, of", sum(1 for r in R if r["allele"] == "B_modD" and r["feature"] == "CDS" and r["where"] != "host"), "in the B_modD insertion")

# ---- links between consecutive tracks (as bench/cpr_trna_glu_synteny.py)
for a in TRACKS: open(f"{OUT}/{a}.fna", "w").write(f">{a}\n{win[a]}\n")
pos = {r["locus"]: r for r in R if r["feature"] == "CDS"}; links = []
def covered(iv, blocks): return sum(max(0, min(iv[1], b) - max(iv[0], a) + 1) for a, b in blocks) / (iv[1] - iv[0] + 1)
for q, s in zip(TRACKS, TRACKS[1:]):
    run(f"{BIN}/blastn -task blastn -query {OUT}/{q}.fna -subject {OUT}/{s}.fna -evalue 1e-10 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' > {OUT}/{q}_{s}.blastn.tsv")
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
    for x, y in ((q, s), (s, q)):
        run(f"{BIN}/diamond makedb --in {OUT}/{y}.faa -d {OUT}/{y} --quiet && {BIN}/diamond blastp -q {OUT}/{x}.faa -d {OUT}/{y} -o {OUT}/{x}_{y}.blastp.tsv --quiet "
            f"--very-sensitive --max-target-seqs 5 --evalue 1e-5 --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore")
        for l in open(f"{OUT}/{x}_{y}.blastp.tsv"): bestof.setdefault(l.split()[0], l.split()[1])
    seen = set()
    for l in open(f"{OUT}/{q}_{s}.blastp.tsv"):
        f = l.split()
        if f[0] in seen: continue
        seen.add(f[0])
        if bestof.get(f[1]) != f[0]: continue
        if float(f[2]) < 25 or int(f[3]) < 0.5 * max(int(f[4]), int(f[5])): continue
        a_, b_ = pos[f[0]], pos[f[1]]
        if covered((a_["start"], a_["end"]), [(x[0], x[1]) for x in nb]) >= 0.5 and covered((b_["start"], b_["end"]), [(x[2], x[3]) for x in nb]) >= 0.5: continue
        links.append(dict(upper=q, lower=s, kind="protein", upper_start=a_["start"], upper_end=a_["end"], lower_start=b_["start"], lower_end=b_["end"], identity=f[2], length=f[3], upper_locus=f[0], lower_locus=f[1]))
with open(f"{FIG}/cpr_trna_glu_synteny_B_links.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(links[0].keys())); w.writeheader(); w.writerows(links)
for q, s in zip(TRACKS, TRACKS[1:]):
    n = [l for l in links if l["upper"] == q and l["kind"] == "nucleotide"]; p = [l for l in links if l["upper"] == q and l["kind"] == "protein"]
    print(f"{q} - {s}: {len(n)} nucleotide blocks, {sum(int(l['length']) for l in n)} bp, identity {min(float(l['identity']) for l in n):.2f}-{max(float(l['identity']) for l in n):.2f} %;",
          f"{len(p)} protein-only pairs", [(l["upper_locus"], l["lower_locus"], l["identity"]) for l in p])

# ---- copies of the tRNA 3' terminus at the unit ends (each genome against its own tRNA)
def suffix(a, b):
    n = 0
    while n < min(len(a), len(b)) and a[-1 - n] == b[-1 - n]: n += 1
    return n
rows = []
for a in TRACKS:
    s = win[a]; t0 = EL[a][1] + 1; trna = rc(s[t0 - 1:t0 + 74]); gen = "Sacchari_3" if a == S3T else "Sacchari_B"
    rows.append(dict(allele=a, genome=gen, unit=SITE, boundary=t0, copy_end=t0, offset=0, seq=trna, following=rc(s[t0 - 11:t0 - 1]), exact_suffix=len(trna), identical_last10=10, unit_bp=len(trna)))
    for n, us, ue in UNITS[a][::-1]:
        best = None
        for p in range(us - 12, us + 13):
            t30 = rc(s[p - 1:p + 29]); key = (suffix(t30, trna), sum(x == y for x, y in zip(t30[-10:], trna[-10:])), -abs(p - us))
            if best is None or key > best[0]: best = (key, p, t30)
        key, p, t30 = best
        rows.append(dict(allele=a, genome=gen, unit=n, boundary=us, copy_end=p, offset=p - us, seq=t30, following=rc(s[p - 11:p - 1]), exact_suffix=key[0], identical_last10=key[1], unit_bp=ue - us + 1))
with open(f"{FIG}/cpr_trna_glu_synteny_B_att_copies.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows: print(f"  {r['allele']:8s} {r['unit']:16s} unit end {r['boundary']:6d} copy ends {r['copy_end']:6d} ({r['offset']:+d})  {r['seq'][-30:]} | {r['following'].lower()}   exact {r['exact_suffix']} nt, {r['identical_last10']}/10")
t3 = next(r["seq"] for r in rows if r["genome"] == "Sacchari_3" and r["unit"] == SITE)
print("tRNA-Glu(TTC) Sacchari_B:", trnaB); print("tRNA-Glu(TTC) Sacchari_3:", t3, f"({sum(x == y for x, y in zip(trnaB, t3))} of 75 identical)")
print("source data:", f"{FIG}/cpr_trna_glu_synteny_B_source_data.csv", "_links.csv", "_att_copies.csv", "_reads.csv")
