"""Every serine / tyrosine / HUH / Cas1 recombinase of proMGE as one protein database (shuai 2026-11-09: "参考的元件太少了，
需要扩大参考元件规模"; the sampled 171 references of bench/promge_refs.py were too few).

proMGE (Khedkar et al. 2022) ships MGE sequences (mge100.fna.gz, the 5.67 M non-redundant MGEs) and the recombinase
subfamily of each MGE (mge_profile.tsv.gz), no recombinase proteins and no protein-level clustering. This builds both.

Steps (db/promge/recombinases/):
  wanted   mge_profile -> wanted.tsv: every MGE with a serine (c1/c2/c3_n1ser), tyrosine (the 20 subgroups,
           Phage_integrase) or HUH / Cas1 recombinase label; nested MGEs (several recombinases / types) kept, their
           type is the list. Login node, ~5 min.
  extract  one array task k of N (SLURM_ARRAY_TASK_ID, 1-based): decompress the whole mge100.fna.gz, take the wanted MGEs
           with record index % N == k - 1 (no split file is stored), pyrodigal (meta, the gene caller of our own
           tips) in a process pool, ORFs >= 90 aa, pyhmmer hmmsearch at the gathering thresholds against
           db/promge/hmm/refdb_search.hmm (the 26 subfamily profiles + Pfam 36 Resolvase, Phage_integrase, Y1_Tnp,
           Y2_Tnp). A recombinase = an ORF with a hit; family by the catalytic Pfam domain, else by the subfamily.
           -> parts/rec_<k>.faa + rec_<k>.tsv (protein, MGE, family, subfamily, score, pfam, aa, the MGE's label, type,
           genome, species, length).
  merge    parts -> {serine,tyrosine,huh,cas1}.faa + recombinases.tsv (+ the GTDB lineage of the genome), counts.
usage: python bench/promge_recombinase_db.py wanted|extract|merge [--n 20]   (env finddel: pyrodigal, pyhmmer)
"""
import argparse, collections, csv, glob, gzip, os, subprocess, sys
from multiprocessing import Pool

DB = "/groups/banfield/projects/multienv/findel/db/promge"
OUT = f"{DB}/recombinases"
HMMS = f"{DB}/hmm/refdb_search.hmm"
SER = {"c1_n1ser": "ser_tn", "c2_n1ser": "ser_ce", "c3_n1ser": "ser_lsr"}
TYR = ["Arch1", "Arch2", "Int_BPP-1", "Int_Brujita", "TnpR", "Int_CTnDOT", "Candidate", "Cyan", "Int_Des", "IntKX",
       "Integron", "Myc", "Int_P2", "RitA", "RitB", "RitC", "Int_SXT", "Int_Tn916", "TnpA", "Xer", "Phage_integrase"]
HUH = {"huh_y1": "huh_y1", "huh_y2": "huh_y2", "Casposons": "cas1"}
WANT = set(SER) | set(TYR) | set(HUH)
NAME = {**SER, "Casposons": "cas1"}
PFAM_FAMILY = {"Resolvase": "serine", "Phage_integrase": "tyrosine", "Y1_Tnp": "huh", "Y2_Tnp": "huh"}
SUB_FAMILY = {**{v: "serine" for v in SER.values()}, **{t: "tyrosine" for t in TYR if t != "Phage_integrase"},
              "huh_y1": "huh", "huh_y2": "huh", "cas1": "cas1"}   # the 26 subfamily profiles (Phage_integrase is Pfam)
MIN_AA, BATCH = 90, 2000
HEAD = int(os.environ.get("PROMGE_HEAD", 0))   # test mode (login node): only the first HEAD fasta records


def wanted():
    os.makedirs(OUT, exist_ok=True)
    n = collections.Counter()
    with gzip.open(f"{DB}/mge_profile.tsv.gz", "rt") as f, open(f"{OUT}/wanted.tsv", "w") as o:
        rd = csv.DictReader(f, delimiter="\t")
        o.write("mge\trecombinase\tmge_category\tgenome\tspecies\tmge_length\n")
        for r in rd:
            recs = r["recombinase"].split(";")
            if not WANT & set(recs):
                continue
            n["nested" if ";" in r["mge_category"] or len(recs) > 1 else "single"] += 1
            o.write("\t".join(["MGE_" + r["mge_genome_position"], r["recombinase"], r["mge_category"], r["genome"],
                               r["species"], r["mge_length"]]) + "\n")
    print("wanted MGEs (before the mge100 representative filter of the fasta):", dict(n), flush=True)


_finder = None


def _genes(batch):
    global _finder
    if _finder is None:
        import pyrodigal
        _finder = pyrodigal.GeneFinder(meta=True)
    out = []
    for mid, seq in batch:
        for i, g in enumerate(_finder.find_genes(seq)):
            aa = g.translate().rstrip("*")
            if len(aa) >= MIN_AA:
                out.append((f"{mid}#orf{i}", aa))
    return out


def _records(k, n, want):
    """(id, sequence bytes) of the wanted MGEs of share k of n, from the decompressed stream."""
    p = subprocess.Popen(["pigz", "-dc", f"{DB}/mge100.fna.gz"], stdout=subprocess.PIPE, bufsize=1 << 24)
    idx, mid, buf, seen = -1, None, [], 0
    for line in p.stdout:
        if line[:1] == b">":
            if mid is not None:
                yield mid, b"".join(buf)
            idx += 1; seen += 1
            if HEAD and seen > HEAD:   # test mode: stop after the first HEAD records
                mid = None; p.kill(); break
            name = line[1:].split(None, 1)[0].decode()
            mid = name if (idx % n == k and name in want) else None
            buf = []
        elif mid is not None:
            buf.append(line.strip())
    if mid is not None:
        yield mid, b"".join(buf)
    p.wait()
    print(f"stream done: {seen} records in the fasta", flush=True)


def _search(prots, hmms, cpus):
    """[(name, aa)] -> {name: [(profile, score)]} at the gathering thresholds."""
    from pyhmmer import easel, hmmer
    alphabet = easel.Alphabet.amino()
    block = easel.DigitalSequenceBlock(alphabet, [easel.TextSequence(name=n.encode(), sequence=aa).digitize(alphabet)
                                                 for n, aa in prots])
    hits = collections.defaultdict(list)
    for top in hmmer.hmmsearch(hmms, block, cpus=cpus, bit_cutoffs="gathering"):
        q = top.query.name.decode() if isinstance(top.query.name, bytes) else top.query.name
        for h in top:
            if h.included:
                hits[h.name.decode() if isinstance(h.name, bytes) else h.name].append((NAME.get(q, q), h.score))
    return hits


def extract(k, n):
    from pyhmmer import plan7
    cpus = int(os.environ.get("SLURM_CPUS_ON_NODE", 8))
    want = {}
    for r in csv.DictReader(open(f"{OUT}/wanted.tsv"), delimiter="\t"):
        want[r["mge"]] = r
    with plan7.HMMFile(HMMS) as fh:
        hmms = list(fh)
    os.makedirs(f"{OUT}/parts", exist_ok=True)
    faa, tsv = open(f"{OUT}/parts/rec_{k + 1}.faa.tmp", "w"), open(f"{OUT}/parts/rec_{k + 1}.tsv.tmp", "w")
    tsv.write("protein\tmge\tfamily\tsubfamily\tsubfamily_score\tpfam\taa\tmge_recombinase\tmge_category\tgenome\t"
              "species\tmge_length\n")
    stat = collections.Counter()

    def flush(prots):
        hits = _search(prots, hmms, cpus)
        for name, aa in prots:
            h = hits.get(name)
            if not h:
                continue
            pf = sorted({q for q, _ in h if q in PFAM_FAMILY})
            subs = sorted(((s, q) for q, s in h if q in SUB_FAMILY), reverse=True)
            sub, sc = (subs[0][1], subs[0][0]) if subs else ("", "")
            fam = PFAM_FAMILY[pf[0]] if pf else SUB_FAMILY[sub]
            if sub == "cas1" and not pf:
                fam = "cas1"
            m = want[name.split("#")[0]]
            faa.write(f">{name}\n{aa}\n")
            tsv.write("\t".join(map(str, [name, m["mge"], fam, sub, sc, ";".join(pf), len(aa), m["recombinase"],
                                          m["mge_category"], m["genome"], m["species"], m["mge_length"]])) + "\n")
            stat[fam] += 1

    def batches():
        b = []
        for rec in _records(k, n, want):
            b.append(rec); stat["mges"] += 1
            if len(b) == BATCH:
                yield b; b = []
        if b:
            yield b
    pending = []
    with Pool(cpus) as pool:
        for res in pool.imap_unordered(_genes, batches(), chunksize=1):
            pending.extend(res); stat["orfs"] += len(res)
            if len(pending) >= 200000:
                flush(pending); pending = []
                print(dict(stat), flush=True)
    if pending:
        flush(pending)
    faa.close(); tsv.close()
    os.replace(faa.name, faa.name[:-4]); os.replace(tsv.name, tsv.name[:-4])
    print("done", dict(stat), flush=True)


def merge(n):
    tax = {}
    with gzip.open(f"{DB}/genomes_taxonomy.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tax[r["genome"]] = (r["kingdom"], r["phylum"], r["class"])
    parts = sorted(glob.glob(f"{OUT}/parts/rec_*.tsv"))
    assert len(parts) == n, f"{len(parts)} of {n} parts"
    fam_of, cnt = {}, collections.Counter()
    with open(f"{OUT}/recombinases.tsv", "w") as o:
        for i, p in enumerate(parts):
            with open(p) as f:
                head = next(f).rstrip("\n")
                if i == 0:
                    o.write(head + "\tkingdom\tphylum\tclass\n")
                for l in f:
                    c = l.rstrip("\n").split("\t"); fam_of[c[0]] = c[2]; cnt[c[2]] += 1
                    o.write(l.rstrip("\n") + "\t" + "\t".join(tax.get(c[9], ("", "", ""))) + "\n")
    outs = {fam: open(f"{OUT}/{'serine' if fam == 'serine' else fam}.faa", "w") for fam in cnt}
    for p in sorted(glob.glob(f"{OUT}/parts/rec_*.faa")):
        name = None
        for l in open(p):
            if l[0] == ">":
                name = l[1:].strip()
            outs[fam_of[name]].write(l)
    for o in outs.values():
        o.close()
    print("recombinases:", dict(cnt), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["wanted", "extract", "merge"]); ap.add_argument("--n", type=int, default=20)
    ap.add_argument("--k", type=int, default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 1)))
    a = ap.parse_args()
    if a.step == "wanted":
        wanted()
    elif a.step == "extract":
        extract(a.k - 1, a.n)
    else:
        merge(a.n)
