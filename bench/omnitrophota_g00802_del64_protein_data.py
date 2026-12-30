#!/usr/bin/env python
"""Source data for the g00802 vs DEL_64 protein-architecture figure (susan2_1125_C).

Run in env finddel. Translates g00802 (+ strand 824,360-870,796, 1-based closed) and the allele with
DEL_64 (836,781-869,974) removed, then runs tmhmm, Pfam 36 GA hmmscan, CDD rpsblast (1,000 aa chunks,
overlap 100) and a chunked self-blastp. All coordinates 1-based closed (aa and bp).
"""
import csv, os, re, subprocess, sys, tempfile

OUT = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_del64_protein/source_data"
FA = "/groups/banfield/projects/multienv/findel/batch/mine/genomes/susan2_1125_C/susan2_1125_C.fa"
GS, GE = 824360, 870796
DS, DE = 836781, 869974
TMHMM = "/shared/software/bin/tmhmm"
HMMSCAN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmscan"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
RPS = "/shared/software/bin/rpsblast"
CDD = "/shared/db/cdd/latest/blast/Cdd"
BLASTP = "/shared/software/bin/blastp"
MKDB = "/shared/software/bin/makeblastdb"
THREADS = int(os.environ.get("SLURM_CPUS_ON_NODE", "8"))

B = "TCAG"
CODONS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TAB = {a + b + c: CODONS[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
def translate(s):
    return "".join(TAB.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))

def read_fa(p):
    seq = []
    for l in open(p):
        if not l.startswith(">"):
            seq.append(l.strip().upper())
    return "".join(seq)

def write_fa(p, recs):
    with open(p, "w") as f:
        for n, s in recs:
            f.write(">%s\n%s\n" % (n, s))

def chunks(prot, size=1000, ov=100):
    out, i = [], 0
    while i < len(prot):
        out.append((i, prot[i:i + size]))
        if i + size >= len(prot):
            break
        i += size - ov
    return out

def run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode:
        sys.exit("FAILED %s\n%s" % (cmd, r.stderr[-2000:]))
    return r.stdout

def tmhmm(prot, tmp, name):
    fa = os.path.join(tmp, name + ".faa")
    write_fa(fa, [(name, prot)])
    wd = os.path.join(tmp, "tm_" + name); os.makedirs(wd, exist_ok=True)
    out = run([TMHMM, "-short", "-workdir", wd, fa])
    return [(int(a), int(b)) for _, a, b in re.findall(r"([io])(\d+)-(\d+)", re.sub(r".*Topology=", "", out.strip().splitlines()[-1]).replace("o", "o ").replace("i", "i ")) ] if False else \
        [(int(a), int(b)) for a, b in re.findall(r"(?:[io]|^)(\d+)-(\d+)", out.strip().splitlines()[-1].split("Topology=")[1])]

def main():
    os.makedirs(OUT, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="g00802_", dir=os.environ.get("TMPDIR", "/tmp"))
    genome = read_fa(FA)
    gene = genome[GS - 1:GE]
    alt_gene = genome[GS - 1:DS - 1] + genome[DE:GE]
    ref = translate(gene); alt = translate(alt_gene)
    ref_stop = ref.endswith("*"); ref = ref.rstrip("*")
    alt = alt.split("*")[0]
    print("ref aa", len(ref), "stop", ref_stop, "alt aa", len(alt))
    # shared prefix = retained in frame aa
    n = 0
    while n < min(len(ref), len(alt)) and ref[n] == alt[n]:
        n += 1
    print("identical prefix aa 1-%d; alt frameshift tail %d aa" % (n, len(alt) - n))
    kept = (DS - GS) // 3  # codons wholly before the deleted interval
    write_fa(os.path.join(OUT, "g00802_ref_protein.faa"), [("g00802_ref", ref)])
    write_fa(os.path.join(OUT, "g00802_DEL_64_protein.faa"), [("g00802_after_DEL_64", alt)])
    with open(os.path.join(OUT, "g00802_del64_summary.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["key", "value"])
        for k, v in [("ref_aa", len(ref)), ("alt_aa", len(alt)), ("retained_aa_start", 1), ("retained_aa_end", kept),
                     ("frameshift_tail_start", kept + 1), ("frameshift_tail_end", len(alt)),
                     ("deleted_aa_start", kept + 1), ("deleted_aa_end", (DE - GS) // 3 + 1),
                     ("out_of_frame_after_aa_start", (DE - GS) // 3 + 2), ("out_of_frame_after_aa_end", len(ref)),
                     ("deleted_bp", DE - DS + 1), ("fraction_lost", round(1 - kept / len(ref), 4))]:
            w.writerow([k, v])

    # TM helices
    rows = []
    for name, prot in (("ref", ref), ("alt", alt)):
        for a, b in tmhmm(prot, tmp, name):
            rows.append([name, a, b])
    with open(os.path.join(OUT, "tm_helices.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["protein", "start_aa", "end_aa"]); w.writerows(rows)
    print("TM ref", sum(r[0] == "ref" for r in rows), "alt", sum(r[0] == "alt" for r in rows))

    # Pfam on full ref
    fa = os.path.join(tmp, "ref.faa"); write_fa(fa, [("ref", ref)])
    dom = os.path.join(tmp, "pfam.domtbl")
    run([HMMSCAN, "--cut_ga", "--cpu", str(THREADS), "--domtblout", dom, "-o", os.path.join(tmp, "pfam.out"), PFAM, fa])
    pf = []
    for l in open(dom):
        if l.startswith("#"):
            continue
        x = l.split()
        pf.append(["Pfam", x[1], x[0], int(x[17]), int(x[18]), float(x[12]), float(x[13])])
    # CDD on chunks
    cf = os.path.join(tmp, "chunks.faa")
    write_fa(cf, [("c%d" % off, s) for off, s in chunks(ref)])
    cdd = run([RPS, "-query", cf, "-db", CDD, "-evalue", "1e-5", "-num_threads", str(THREADS),
               "-outfmt", "6 qseqid qstart qend stitle evalue bitscore"])
    cd = []
    for l in cdd.splitlines():
        q, a, b, t, e, bs = l.split("\t")
        off = int(q[1:])
        cd.append(["CDD", t.split(",")[0], t.split(",", 1)[-1][:90].strip(), off + int(a), off + int(b), float(e), float(bs)])
    with open(os.path.join(OUT, "domain_hits_raw.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["source", "accession", "description", "start_aa", "end_aa", "evalue", "score"])
        for r in pf:
            w.writerow([r[0], r[1], r[2], r[3], r[4], r[5], r[6]])
        w.writerows(cd)

    # chunked self-blastp
    sub = os.path.join(tmp, "self.faa")
    write_fa(sub, [("c%d" % off, s) for off, s in chunks(ref, 1000, 0)])
    run([MKDB, "-in", sub, "-dbtype", "prot", "-out", os.path.join(tmp, "selfdb")])
    sb = run([BLASTP, "-query", sub, "-db", os.path.join(tmp, "selfdb"), "-evalue", "1e-5", "-num_threads", str(THREADS),
              "-outfmt", "6 qseqid qstart qend sseqid sstart send pident length evalue"])
    rep = []
    for l in sb.splitlines():
        q, qs, qe, s, ss, se, pi, ln, ev = l.split("\t")
        a0, b0 = int(q[1:]) + int(qs), int(q[1:]) + int(qe)
        a1, b1 = int(s[1:]) + int(ss), int(s[1:]) + int(se)
        if int(ln) < 80 or max(a0, a1) <= min(b0, b1) and abs(a0 - a1) < 20:
            continue
        if a0 < a1:
            rep.append([a0, b0, a1, b1, float(pi), int(ln), float(ev)])
    with open(os.path.join(OUT, "internal_repeats.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["start_a", "end_a", "start_b", "end_b", "pident", "aln_len", "evalue"]); w.writerows(rep)
    print("repeat pairs", len(rep))
    merge_domains()

# (label, class, window start, window end, regex on accession + description, weak)
REGIONS = [
    ("SpoT-like HD", "regulatory", 200, 1000, r"SpoT|HD_4", 0),
    ("LspA-like signal peptidase II", "membrane", 1200, 1500, r"Peptidase_A8", 0),
    ("TPR", "tpr", 3400, 4100, r"TPR", 0),
    ("HD-GYP 1", "regulatory", 4800, 5100, r"COG3437|COG2206|HD_5|HDc|^HD", 0),
    ("sigma70-like (weak)", "enzyme", 9200, 9700, r"RpoD|FliA", 1),
    ("PHP", "enzyme", 9700, 9850, r"PHP|COG0613", 0),
    ("HD-GYP 2", "regulatory", 11000, 11400, r"COG2206|HD_5|HDc|^HD", 0),
    ("TrmB-like MTase", "enzyme", 13500, 13800, r"trmB|COG0220|Methyltransf_4|TIGR00091", 0),
    ("Radical SAM", "enzyme", 14300, 14600, r"Radical_SAM|[Rr]adical", 0),
]

def merge_domains():
    hits = list(csv.DictReader(open(os.path.join(OUT, "domain_hits_raw.csv"))))
    rows = []
    for lab, cls, w0, w1, rx, weak in REGIONS:
        sel = [h for h in hits if w0 <= int(h["start_aa"]) and int(h["end_aa"]) <= w1
               and re.search(rx, h["accession"] + " " + h["description"])]
        if not sel:
            print("WARNING no hits for", lab); continue
        rows.append([lab, cls, min(int(h["start_aa"]) for h in sel), max(int(h["end_aa"]) for h in sel), weak,
                     ";".join(sorted({h["accession"] for h in sel}))])
    with open(os.path.join(OUT, "domains.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["label", "class", "start_aa", "end_aa", "weak", "supporting_hits"]); w.writerows(rows)
    for r in rows:
        print(r[:5])

if __name__ == "__main__":
    main()
