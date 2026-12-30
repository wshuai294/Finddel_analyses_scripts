"""LOOT RNA (Rfam RF03000) loci of the reference genomes of one (meta)transcriptome study, annotated for the
transcription test (bench/loot_rna_quant.py). Follows bench/loot_release_stats.py / bench/cpr_site_gene_maps.py.

<study dir>/genomes.tsv   genome_id <tab> fasta (one genome per file, plain or .gz)      -- every genome of the study
<study dir>/loot.tbl      cmsearch --cut_ga --tblout of RF03000.cm on those genomes (concatenated tables)
Only the genomes with a LOOT hit are annotated:
  genes      pyrodigal (trained on the genome when >= 100 kb, else meta)
  LSR        hmmsearch --cut_ga of the mobility Pfam subset (mob.hmm) + pattern_common.classify_protein (LSR / LSR_fragment)
  Pfam 36    --cut_ga, the proteins within WIN bp of a LOOT hit
  tRNA       tRNAscan-SE -B
  controls   cmsearch --rfam --cut_ga of structured RNAs every bacterium transcribes (RNase P RNA, tmRNA, SRP RNA, 6S) and
             of the rRNAs (masked from the intergenic background): the positive controls of a library that may lose small RNAs
writes <study dir>/annot/features.tsv (genome, contig, start, end, strand, type, name, note; 1-based closed) and
<study dir>/annot/loot_loci.tsv (one row per LOOT: nearest LSR and orientation, the ORF downstream on LOOT's strand, flanks).
usage (env finddel): python bench/loot_rna_census.py <study dir> [threads=8]"""
import collections, gzip, os, subprocess, sys

import pyrodigal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

S = sys.argv[1].rstrip("/"); T = int(sys.argv[2]) if len(sys.argv) > 2 else 8
F = "/groups/banfield/projects/multienv/findel"
BAK = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
MOB = f"{F}/release/ie_sites_2026-11-11/work/mob.hmm"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
RFAM = "/shared/db/rfam/15.1/cm/Rfam.cm"
CONTROLS = {"RF00010": "RNaseP_bact_a", "RF00011": "RNaseP_bact_b", "RF00023": "tmRNA", "RF00169": "SRP_bact_small",
            "RF01854": "SRP_bact_large", "RF00013": "6S", "RF00001": "5S_rRNA", "RF00177": "SSU_rRNA", "RF02541": "LSU_rRNA"}
WIN = 15000
A = f"{S}/annot"; os.makedirs(A, exist_ok=True)


def fasta(fn):
    d = {}; k = None
    for l in (gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def run(cmd): subprocess.run(cmd, check=True)


def tbl(fn):
    """cmsearch --tblout rows: contig, start, end (start <= end), strand, score, model accession."""
    for l in open(fn):
        if l.startswith("#") or not l.strip(): continue
        f = l.split(); a, b = sorted((int(f[7]), int(f[8])))
        yield f[0], a, b, f[9], float(f[14]), f[3]


genomes = dict(l.rstrip("\n").split("\t")[:2] for l in open(f"{S}/genomes.tsv") if l.strip())
c2g = {}
if os.path.exists(f"{S}/contig2genome.tsv"):
    c2g = dict(l.split()[:2] for l in open(f"{S}/contig2genome.tsv"))
loot = list(tbl(f"{S}/loot.tbl"))
if not c2g:
    for g, fn in genomes.items():
        for c in fasta(fn): c2g[c] = g
pos = sorted({c2g[h[0]] for h in loot})
print(f"{len(genomes)} genomes, {len(loot)} LOOT hits in {len(pos)} genomes")

# ---- genes
seqs = {}; feats = []   # feats: genome, contig, start, end, strand, type, name, note
prot = {}               # protein id -> (genome, contig, start, end, strand)
with open(f"{A}/loot_genomes.fna", "w") as fa, open(f"{A}/proteins.faa", "w") as pa:
    for g in pos:
        sq = fasta(genomes[g]); seqs[g] = sq
        tot = sum(map(len, sq.values()))
        if tot >= 100000:
            gf = pyrodigal.GeneFinder(); gf.train(*[s.encode() for s in sq.values()])   # all contigs, joined by pyrodigal
        else:
            gf = pyrodigal.GeneFinder(meta=True)
        n = 0
        for c, s in sq.items():
            fa.write(f">{c}\n{s}\n")
            for i, x in enumerate(gf.find_genes(s.encode()), 1):
                pid = f"{c}_{i}"; st = "+" if x.strand == 1 else "-"
                prot[pid] = (g, c, x.begin, x.end, st); pa.write(f">{pid}\n{x.translate().rstrip('*')}\n"); n += 1
        print(f"  {g}: {len(sq)} contigs, {tot} bp, {n} genes ({'trained' if tot >= 100000 else 'meta'})")

# ---- LSR (mobility Pfam subset, whole genomes) and Pfam 36 (LOOT windows)
if not os.path.exists(f"{A}/proteins.mob.domtbl"):
    run([f"{BAK}/hmmsearch", "--cut_ga", "--cpu", str(T), "--domtblout", f"{A}/proteins.mob.domtbl.tmp", "-o", "/dev/null", MOB, f"{A}/proteins.faa"])
    os.replace(f"{A}/proteins.mob.domtbl.tmp", f"{A}/proteins.mob.domtbl")


def domains(fn):
    d = collections.defaultdict(set)
    for l in open(fn):
        if not l.startswith("#"): f = l.split(); d[f[0]].add(f[3])
    return d


mob = domains(f"{A}/proteins.mob.domtbl")
lsr = {p for p, (g, c, b, e, st) in prot.items() if classify_protein(sorted(mob.get(p, ())), (e - b + 1) // 3 - 1)[0] in ("LSR", "LSR_fragment")}
near = {p for p, (g, c, b, e, st) in prot.items() if any(h[0] == c and b <= h[2] + WIN and e >= h[1] - WIN for h in loot)}
if not os.path.exists(f"{A}/window.pfam.domtbl"):
    seqp = fasta(f"{A}/proteins.faa")
    with open(f"{A}/window.faa", "w") as o:
        for p in sorted(near): o.write(f">{p}\n{seqp[p]}\n")
    run([f"{BAK}/hmmsearch", "--cut_ga", "--cpu", str(T), "--domtblout", f"{A}/window.pfam.domtbl.tmp", "-o", "/dev/null", PFAM, f"{A}/window.faa"])
    os.replace(f"{A}/window.pfam.domtbl.tmp", f"{A}/window.pfam.domtbl")
pfam = domains(f"{A}/window.pfam.domtbl")
for p, (g, c, b, e, st) in prot.items():
    names = sorted(set(pfam.get(p, ())) | set(mob.get(p, ())))
    feats.append((g, c, b, e, st, "CDS", p, ("LSR;" if p in lsr else "") + ",".join(names)))

# ---- tRNA
if not os.path.exists(f"{A}/trna.txt"):
    run([f"{BAK}/tRNAscan-SE", "-B", "-q", "--thread", str(T), "-o", f"{A}/trna.txt.tmp", f"{A}/loot_genomes.fna"])
    os.replace(f"{A}/trna.txt.tmp", f"{A}/trna.txt")
for l in open(f"{A}/trna.txt"):
    f = l.split("\t")
    if len(f) < 6 or not f[2].strip().isdigit(): continue
    c = f[0].strip(); a, b = int(f[2]), int(f[3])
    feats.append((c2g[c], c, min(a, b), max(a, b), "+" if a < b else "-", "tRNA", f"tRNA-{f[4].strip()}({f[5].strip()})", ""))

# ---- control RNAs and rRNAs
if not os.path.exists(f"{A}/controls.tbl"):
    with open(f"{A}/controls.cm", "w") as o:
        for acc in CONTROLS: o.write(subprocess.run([f"{BAK}/cmfetch", RFAM, acc], check=True, capture_output=True, text=True).stdout)
    run([f"{BAK}/cmsearch", "--cpu", str(T), "--rfam", "--cut_ga", "--tblout", f"{A}/controls.tbl.tmp", "-o", "/dev/null", f"{A}/controls.cm", f"{A}/loot_genomes.fna"])
    os.replace(f"{A}/controls.tbl.tmp", f"{A}/controls.tbl")
kept = []
for h in sorted(tbl(f"{A}/controls.tbl"), key=lambda h: -h[4]):       # best model wins where two overlap (RNase P a / b)
    if not any(k[0] == h[0] and k[1] <= h[2] and h[1] <= k[2] for k in kept): kept.append(h)
for c, a, b, st, sc, acc in kept:
    name = CONTROLS[acc]
    feats.append((c2g[c], c, a, b, st, "rRNA" if name.endswith("rRNA") else "ncRNA", name, f"{acc};score={sc}"))
for i, (c, a, b, st, sc, acc) in enumerate(sorted(loot), 1):
    feats.append((c2g[c], c, a, b, st, "LOOT", f"LOOT_{i}", f"RF03000;score={sc}"))

feats.sort(key=lambda f: (f[0], f[1], f[2]))
with open(f"{A}/features.tsv", "w") as o:
    o.write("genome\tcontig\tstart\tend\tstrand\ttype\tname\tnote\n")
    for f in feats: o.write("\t".join(map(str, f)) + "\n")

# ---- LOOT loci
cds = collections.defaultdict(list)
for f in feats:
    if f[5] == "CDS": cds[f[1]].append(f)


def describe(f): return f"{f[6]}:{f[2]}-{f[3]}({f[4]})" + (f"[{f[7]}]" if f[7] else "")


with open(f"{A}/loot_loci.tsv", "w") as o:
    o.write("locus\tgenome\tcontig\tcontig_len\tstart\tend\tstrand\tscore\tlsr_within_15kb\tlsr\tlsr_distance\tlsr_orientation\t"
            "downstream_orf\tdownstream_gap\tdownstream_pfam\tupstream_same_strand\tleft_gene\tright_gene\n")
    n_lsr = 0
    for f in feats:
        if f[5] != "LOOT": continue
        g, c, a, b, st = f[:5]; gs = cds[c]
        best = None
        for x in gs:
            if x[6] not in lsr: continue
            d = max(0, x[2] - b, a - x[3])
            if d <= WIN and (best is None or d < best[0]): best = (d, x)
        ori = ""
        if best:
            x = best[1]; left = x[3] < a           # the LSR lies left of LOOT
            if x[4] == st: ori = "tandem, LOOT " + ("downstream of" if (left == (st == "+")) else "upstream of") + " the LSR"
            else: ori = "divergent" if (left == (st == "+")) else "convergent"
            n_lsr += 1
        # the first gene on LOOT's strand that starts after LOOT's 3' end / the last one that ends before its 5' end
        if st == "+":
            dn = min((x for x in gs if x[4] == "+" and x[2] > b - 10), key=lambda x: x[2], default=None); gap = dn[2] - b - 1 if dn else ""
            up = max((x for x in gs if x[4] == "+" and x[3] < a), key=lambda x: x[3], default=None)
        else:
            dn = max((x for x in gs if x[4] == "-" and x[3] < a + 10), key=lambda x: x[3], default=None); gap = a - dn[3] - 1 if dn else ""
            up = min((x for x in gs if x[4] == "-" and x[2] > b), key=lambda x: x[2], default=None)
        lg = max((x for x in gs if x[3] < a), key=lambda x: x[3], default=None)
        rg = min((x for x in gs if x[2] > b), key=lambda x: x[2], default=None)
        o.write("\t".join(map(str, [f[6], g, c, len(seqs[g][c]), a, b, st, f[7].split("=")[1], "yes" if best else "no",
                                    describe(best[1]) if best else "", best[0] if best else "", ori,
                                    describe(dn) if dn else "", gap, dn[7] if dn else "", describe(up) if up else "",
                                    describe(lg) if lg else "", describe(rg) if rg else ""])) + "\n")
    nl = sum(1 for f in feats if f[5] == "LOOT")
    print(f"{nl} LOOT loci, {n_lsr} with an LSR within {WIN} bp; controls: " +
          ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(f[6] for f in feats if f[5] in ('ncRNA', 'rRNA')).items())))
print("wrote", f"{A}/features.tsv", f"{A}/loot_loci.tsv")
