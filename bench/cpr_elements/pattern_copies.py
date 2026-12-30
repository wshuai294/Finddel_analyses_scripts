"""Step 2a-6: copies per genome and terminal repeats of the 1-5 kb elements.
copies = distinct locations on the host contig where the element representative aligns (minimap2 -x asm20, identity >= 0.90,
aligned >= 80 % of the element), counted per host genome of the element (up to 6 genomes per element); the genome assembly is the
reference of the Finddel run, so an insertion allele that the assembly lacks contributes 0 there. TIR = longest k <= 80 with the first
k bases equal to the reverse complement of the last k bases (<= 1 mismatch per 10); DR_ends = longest k <= 80 with the first k bases
equal to the last k bases (direct terminal repeat, <= 1 mismatch per 10); both on the representative sequence.
Usage: python pattern_copies.py OUT.tsv
"""
import sys, subprocess, tempfile, os, collections, pysam
from pattern_common import *
F = "/groups/banfield/projects/multienv/findel"
out = sys.argv[1]
el = tsv(f"{CAT}/elements.tsv"); cat = tsv(f"{CAT}/catalogue.tsv")
by = collections.defaultdict(dict)
for r in cat:
    if r["element_id"]:
        by[r["element_id"]].setdefault(r["genome_id"], r["contig"])
man = {r["genome_id"]: r["ref_fa"] for r in tsv(f"{F}/batch/CPR/manifest.tsv")}
man.update({r["genome_id"]: r["fasta"] for r in tsv(f"{F}/curated_cpr/genomes.tsv")})
seqs = {}
n = None
for l in open(f"{CAT}/elements.fna"):
    if l[0] == ">":
        n = l[1:].split()[0]; seqs[n] = []
    else:
        seqs[n].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}
comp = str.maketrans("ACGT", "TGCA")
def rc(s):
    return s.translate(comp)[::-1]
def best_k(a_of, b_of, E):
    best = 0
    for k in range(10, 81):
        a, b = a_of(E, k), b_of(E, k)
        if len(a) < k:
            break
        mm = sum(x != y for x, y in zip(a, b))
        if mm <= k // 10:
            best = k
    return best
tmp = tempfile.mkdtemp(dir="/tmp/claude-2011/-home-shuaiw-Findel/4f12ac59-b936-4800-a84e-0a4ecdca2491/scratchpad")
gcache = {}
fo = open(out, "w")
fo.write("element_id\tlength\tn_genomes_checked\tcopies_per_genome\tcopies_mean\tcopies_max\tTIR_k\tDR_ends_k\n")
for e in el:
    L = int(e["length"])
    if L >= 5000:
        continue
    E = seqs[e["element_id"]]
    qf = f"{tmp}/q.fa"; open(qf, "w").write(f">q\n{E}\n")
    cp = []
    for gid, contig in list(by[e["element_id"]].items())[:6]:
        tf = f"{tmp}/{gid}.fa"
        if gid not in gcache:
            open(tf, "w").write(f">c\n{pysam.FastaFile(man[gid]).fetch(contig)}\n"); gcache = {gid: 1}
        elif not os.path.exists(tf):
            open(tf, "w").write(f">c\n{pysam.FastaFile(man[gid]).fetch(contig)}\n")
        r = subprocess.run(["minimap2", "-x", "asm20", "-N", "50", "-p", "0.5", "-c", "--secondary=yes", tf, qf], capture_output=True, text=True).stdout
        hits = []
        for l in r.splitlines():
            f = l.split("\t")
            qs, qe, ts, te, nm, bl = int(f[2]), int(f[3]), int(f[7]), int(f[8]), int(f[9]), int(f[10])
            if nm / bl >= 0.90 and (qe - qs) >= 0.8 * L:
                hits.append((ts, te))
        hits.sort(); loci = []
        for h in hits:
            if not loci or h[0] > loci[-1][1] - 0.5 * (h[1] - h[0]):
                loci.append(h)
        cp.append(len(loci))
        for g_ in list(gcache):
            pass
    tir = best_k(lambda E, k: E[:k], lambda E, k: rc(E[-k:]), E)
    dr = best_k(lambda E, k: E[:k], lambda E, k: E[-k:], E)
    fo.write(f"{e['element_id']}\t{L}\t{len(cp)}\t{','.join(map(str, cp))}\t{sum(cp) / max(1, len(cp)):.2f}\t{max(cp) if cp else 0}\t{tir}\t{dr}\n")
    fo.flush()
