#!/usr/bin/env python
"""Annotated GenBank files of every InDel that carries a LOOT RNA (Rfam RF03000) and a large serine recombinase (LSR)
(shuai 2026-11-13: "all the indels with LOOT and LSR, generate a gbk file, put into a zip file, I should share it").

Records
  release   every row of release/complete_indels_2026-11-11 (complete INS / DEL / REP >= 500 bp) whose InDel sequence
            has an RF03000 hit at the gathering threshold (cmsearch --cut_ga on complete_indels_ge500bp.fna, given as
            <release hits tbl>)
  curated   the four LOOT elements of the curated Saccharibacteria cross-sample round (2026-11-06_50c1fe7_xs) that no
            release record carries (E001, E004, E011, E014; one representative record each, loot/seam/reps.tsv)
One file per record side that carries the LOOT (DEL: the deleted segment; INS: the inserted segment; REP: the removed
and / or the inserted segment). The sequence is the allele that carries the segment: the segment + FLANK bp of the
(circular) genome on each side.
Annotation of every window, the same for all: pyrodigal meta ORFs; Pfam 36 hmmsearch --cut_ga; proMGE / TRdb subfamily
HMMs --cut_ga; cmsearch RF03000 --cut_ga; tRNAscan-SE -B. Recombinase classes = bench/cpr_elements/pattern_common.py
classify_protein. A side is written when an LSR ORF lies in the segment (>= 50 % of the ORF inside); the others go to
not_included.txt with the reason.
usage (env sv_bench: Biopython + pysam): python bench/loot_lsr_gbk.py <release hits tbl> <out dir> [threads=8] [release dir]
"""
import collections
import csv
import datetime
import os
import re
import subprocess
import sys
import warnings

from Bio import BiopythonWarning, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, BeforePosition, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

warnings.simplefilter("ignore", BiopythonWarning)
HITS, OUT = sys.argv[1], sys.argv[2]
T = sys.argv[3] if len(sys.argv) > 3 else "8"
F = "/groups/banfield/projects/multienv/findel"
# the release the hits table was made on (4th argument; default = the release of the first run)
REL = sys.argv[4] if len(sys.argv) > 4 else f"{F}/release/complete_indels_2026-11-11"
RELNAME = os.path.basename(REL.rstrip("/"))
CAT = f"{F}/cpr_elements/2026-11-09"
CUR = f"{F}/curated_cpr"
XS = "2026-11-06_50c1fe7_xs"
BAK = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
MM2 = "/home/shuaiw/miniconda3/envs/finddel/bin/minimap2"
PYRODIGAL = "/shared/software/bin/pyrodigal"
CM = f"{CAT}/pattern/RF03000.cm"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
PROMGE = f"{F}/db/promge/hmm/subfamilies_all.hmm"
DESC = {r[0]: (r[1], r[2]) for r in csv.reader(open(f"{CUR}/annot_genomes/pfam36_desc.tsv"), delimiter="\t")}
FLANK = 2500
GA = 46.4
CURATED = [("E001", "Sacchari_2", "RES_22_09_08_D1_D1_B_MG_PACBIO", "findel_INS_1"),
           ("E004", "Sacchari_4", "RES_22_10_11_D1_D1_B_MG_PACBIO", "findel_REP_1"),
           ("E011", "Sacchari_1", "RES_RHZ_22_07_06_W1_R1_MG_PACBIO", "findel_INS_2"),
           ("E014", "Sacchari_B", "RES_RHZ_22_10_11_W3_R1_MG_PACBIO", "findel_INS_4")]
W = f"{OUT}/work"
os.makedirs(W, exist_ok=True)
os.makedirs(f"{OUT}/gbk", exist_ok=True)


def run(cmd, done):
    if not os.path.exists(done):
        subprocess.run(cmd, shell=True, check=True)
        assert os.path.exists(done), cmd


def fasta(path, want=None):
    out, name = {}, None
    for l in open(path):
        if l[0] == ">":
            name = l[1:].strip()
            name = name if (want is None or name in want) else None
            if name:
                out[name] = []
        elif name:
            out[name].append(l.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


# ---------------------------------------------------------------- 1. records
recs = []
uids = sorted({re.sub(r"\|(removed|inserted)$", "", l.split()[0]) for l in open(HITS) if l[0] != "#"})
rows = {r["record_uid"]: r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")}
want = {u + s for u in uids for s in ("", "|removed", "|inserted")}
rseq = fasta(f"{REL}/complete_indels_ge500bp.fna", want)
for u in uids:
    r = rows[u]
    recs.append(dict(uid=u, source=f"release {RELNAME}", dataset=r["dataset"], habitat=r["habitat"],
                     sample=r["sample"], genome_id=r["genome_id"], contig=r["contig"], genome_fasta=r["genome_fasta"],
                     taxonomy=r["taxonomy"], record_id=r["record_id"], type=r["type"], start=int(r["start"]),
                     end=int(r["end"]), filter=r["filter"], support=r["support"], af=r["af"],
                     idmed=r["read_identity_median"], idmin=r["read_identity_min"], closure=r["closure"], curated="",
                     removed=rseq.get(u + "|removed", rseq.get(u) if r["type"] == "DEL" else None),
                     inserted=rseq.get(u + "|inserted", rseq.get(u) if r["type"] == "INS" else None)))
cgen = {r["genome_id"]: r for r in csv.DictReader(open(f"{CUR}/genomes.tsv"), delimiter="\t")}
rtax = {r["genome_id"]: r["taxonomy"] for r in csv.DictReader(open(f"{REL}/genomes.tsv"), delimiter="\t")}
ccat = {(r["genome_id"], r["sample"], r["id"]): r for r in csv.DictReader(open(f"{CAT}/catalogue.tsv"), delimiter="\t")
        if r["source"] == "curated_xs"}
cseq = fasta(f"{CAT}/all_records.fna")
for el, g, s, i in CURATED:
    r, gen = ccat[(g, s, i)], cgen[g]
    vcf = next(l.rstrip("\n").split("\t") for l in open(find_vcf(f"{CUR}/runs/{XS}/{g}/{s}/{s}"))
               if l[0] != "#" and l.split("\t")[2] == i)
    assert int(vcf[1]) == int(r["pos"])
    info = dict(x.split("=", 1) for x in vcf[7].split(";") if "=" in x)
    k = f"curated_xs|{g}|{s}|{i}"
    pos, end = int(r["pos"]), int(r["end"])
    recs.append(dict(uid=f"{g}|{s}|{i}", source=f"curated Saccharibacteria round {XS}", dataset="curated",
                     habitat="rice field (RES)", sample=s, genome_id=g, contig=r["contig"], genome_fasta=gen["fasta"],
                     taxonomy=rtax.get(gen["source_scaffold"], ""), record_id=i, type=r["type"],
                     start=pos if r["type"] == "INS" else pos + 1, end=end, filter=r["filter"], support=r["support"],
                     af=r["af"], idmed=info.get("ID_MEDIAN", r["id_median"]), idmin=info.get("ID_MIN", ""),
                     closure=r["closure"], curated=el,
                     removed=cseq.get(k + "|removed", cseq.get(k) if r["type"] == "DEL" else None),
                     inserted=cseq.get(k + "|inserted", cseq.get(k) if r["type"] == "INS" else None)))

# ---------------------------------------------------------------- 2. windows (the allele that carries the segment)
genomes = {}


def genome(r):
    if r["genome_fasta"] not in genomes:
        g = list(SeqIO.parse(r["genome_fasta"], "fasta"))
        assert len(g) == 1 and g[0].id == r["contig"], r["uid"]
        genomes[r["genome_fasta"]] = str(g[0].seq).upper()
    return genomes[r["genome_fasta"]]


def circ(g, b, e):
    """1-based closed interval b..e of a circular genome (b may be <= 0, e may pass the end)."""
    n = len(g)
    return "".join(g[(i - 1) % n] for i in range(b, e + 1))


wins = []      # one per record side
for r in recs:
    g = genome(r)
    for side in ("removed", "inserted"):
        seg = r[side]
        if not seg:
            continue
        if side == "removed":
            assert circ(g, r["start"], r["end"]) == seg, (r["uid"], "removed segment differs from the genome")
        # reference bases next to the segment: last base before, first base after
        lb = r["start"] if r["type"] == "INS" else r["start"] - 1
        ra = r["start"] + 1 if r["type"] == "INS" else r["end"] + 1
        w = dict(r=r, side=side, seq=circ(g, lb - FLANK + 1, lb) + seg + circ(g, ra, ra + FLANK - 1),
                 eb=FLANK + 1, ee=FLANK + len(seg), left_ref=lb, right_ref=ra, glen=len(g),
                 colinear=(side == "removed"))
        w["key"] = f"w{len(wins):03d}"
        wins.append(w)
with open(f"{W}/windows.fna", "w") as fh:
    for w in wins:
        fh.write(f">{w['key']}\n{w['seq']}\n")

# ---------------------------------------------------------------- 3. annotation runs (pooled over the windows)
run(f"{PYRODIGAL} -p meta -i {W}/windows.fna -f gff -o {W}/orfs.gff -a {W}/orfs.faa.tmp > /dev/null 2> {W}/pyrodigal.log"
    f" && mv {W}/orfs.faa.tmp {W}/orfs.faa", f"{W}/orfs.faa")
run(f"{BAK}/cmsearch --cpu {T} --cut_ga --tblout {W}/loot.tbl.tmp -o /dev/null {CM} {W}/windows.fna && mv {W}/loot.tbl.tmp {W}/loot.tbl",
    f"{W}/loot.tbl")
run(f"{BAK}/tRNAscan-SE -B -q --thread {T} -o {W}/trna.txt.tmp {W}/windows.fna 2> {W}/trna.log && mv {W}/trna.txt.tmp {W}/trna.txt",
    f"{W}/trna.txt")
run(f"{BAK}/hmmsearch --cut_ga --cpu {T} --domtblout {W}/pfam.domtbl.tmp -o /dev/null {PFAM} {W}/orfs.faa && mv {W}/pfam.domtbl.tmp {W}/pfam.domtbl",
    f"{W}/pfam.domtbl")
run(f"{BAK}/hmmsearch --cut_ga --cpu {T} --domtblout {W}/promge.domtbl.tmp -o /dev/null {PROMGE} {W}/orfs.faa && mv {W}/promge.domtbl.tmp {W}/promge.domtbl",
    f"{W}/promge.domtbl")

prot = {p.id: str(p.seq).rstrip("*") for p in SeqIO.parse(f"{W}/orfs.faa", "fasta")}
orfs = collections.defaultdict(list)
for l in open(f"{W}/orfs.gff"):
    if l[0] == "#":
        continue
    c = l.rstrip().split("\t")
    a = dict(x.split("=") for x in c[8].strip(";").split(";"))
    orfs[c[0]].append(dict(id=a["ID"], b=int(c[3]), e=int(c[4]), strand=c[6], partial=a["partial"], start_type=a["start_type"],
                           aa=prot[a["ID"]]))


def domtbl(path):
    d = collections.defaultdict(list)
    for l in open(path):
        if l[0] == "#":
            continue
        c = l.split()
        d[c[0]].append(dict(name=c[3], acc=c[4], bits=float(c[13]), b=int(c[19]), e=int(c[20]), seq_bits=float(c[7])))
    return d


pf, pm = domtbl(f"{W}/pfam.domtbl"), domtbl(f"{W}/promge.domtbl")
loots = collections.defaultdict(list)
for l in open(f"{W}/loot.tbl"):
    if l[0] == "#":
        continue
    c = l.split()
    b, e = sorted((int(c[7]), int(c[8])))
    loots[c[0]].append(dict(b=b, e=e, strand=c[9], bits=float(c[14]), mb=c[5], me=c[6]))
trnas = collections.defaultdict(list)
for l in open(f"{W}/trna.txt"):
    c = l.split()
    if len(c) < 9 or not c[1].isdigit():
        continue
    b, e = int(c[2]), int(c[3])
    trnas[c[0]].append(dict(b=min(b, e), e=max(b, e), strand="+" if b < e else "-", aa=c[4], anti=c[5], bits=float(c[8])))

# ---------------------------------------------------------------- 4. per window: classes, geometry, selection
IS_PAT = re.compile(r"transpos|^DDE_|^rve|Tnp", re.I)


def describe(o):
    """product, notes, class of one ORF from its Pfam / proMGE domains."""
    doms = sorted(pf.get(o["id"], []), key=lambda d: d["b"])
    names = [d["name"] for d in doms]
    ssr, tyr, isf = classify_protein(names, len(o["aa"]))
    notes = []
    if doms:
        notes.append("Pfam 36 (gathering threshold): " + "; ".join(
            f"{d['acc'].split('.')[0]} {d['name']} [{DESC.get(d['name'], ('', ''))[1]}] {d['b']}-{d['e']} ({d['bits']:.1f} bits)"
            for d in doms))
    else:
        notes.append("no Pfam domain at the gathering threshold")
    hits = sorted(pm.get(o["id"], []), key=lambda d: -d["seq_bits"])
    if hits:
        notes.append(f"proMGE / TRdb recombinase subfamily HMM: {hits[0]['name']} ({hits[0]['seq_bits']:.1f} bits)")
    cls = ssr or ("tyrosine_recombinase" if tyr else ("transposase" if isf else ""))
    if ssr == "LSR":
        product = "large serine recombinase"
    elif ssr == "LSR_fragment":
        product = "large serine recombinase, fragment"
    elif ssr == "small_SR":
        product = "small serine recombinase (resolvase / invertase family)"
    elif tyr:
        product = "tyrosine recombinase (phage integrase family)"
    elif isf:
        product = f"transposase, {isf}"
    elif doms:
        top = max(doms, key=lambda d: d["bits"])
        product = f"{top['name']} domain-containing protein"
    else:
        product = "hypothetical protein"
    return product, notes, cls, ";".join(dict.fromkeys(names)), (hits[0]["name"] if hits else "")


def gap(a, b):
    """bases between two closed intervals (0 when they touch or overlap)."""
    return max(0, max(a["b"], b["b"]) - min(a["e"], b["e"]) - 1)


def homology(s, eb, ee):
    """junction homology of the segment eb..ee (1-based) in s: bases by which it can be shifted left / right."""
    a, b = eb - 1, ee           # 0-based: segment = s[a:b]
    k = 0
    while b + k < len(s) and s[a + k] == s[b + k]:
        k += 1
    j = 0
    while a - 1 - j >= 0 and s[a - 1 - j] == s[b - 1 - j]:
        j += 1
    return j, k


kept, dropped = [], []
for w in wins:
    k, eb, ee = w["key"], w["eb"], w["ee"]
    inside = [x for x in loots[k] if x["b"] >= eb and x["e"] <= ee]
    if not inside:
        continue                     # this side of a REP holds no LOOT
    for o in orfs[k]:
        o["product"], o["notes"], o["cls"], o["pfam"], o["promge"] = describe(o)
        ov = max(0, min(o["e"], ee) - max(o["b"], eb) + 1)
        o["frac_in"] = ov / (o["e"] - o["b"] + 1)
        o["where"] = ("inside the InDel segment" if o["frac_in"] == 1 else
                      "crosses the left end of the InDel segment" if 0 < o["frac_in"] and o["b"] < eb else
                      "crosses the right end of the InDel segment" if 0 < o["frac_in"] else
                      "left flank" if o["e"] < eb else "right flank")
    lsrs = [o for o in orfs[k] if o["cls"] == "LSR" and o["frac_in"] >= 0.5]
    w["loots"], w["lsrs"] = inside, lsrs
    w["j"], w["k"] = homology(w["seq"], eb, ee)
    if not lsrs:
        near = [o for o in orfs[k] if o["cls"] in ("LSR", "LSR_fragment", "small_SR")]
        why = "no large serine recombinase ORF in the InDel segment"
        if near:
            why += "; serine recombinase ORFs of the window: " + ", ".join(
                f"{o['cls']} {len(o['aa'])} aa ({o['where']})" for o in near)
        dropped.append((w, why))
        continue
    for x in inside:
        o = min(lsrs, key=lambda o: gap(x, o))
        x["lsr"] = o
        x["gap"] = gap(x, o)
        start_side = (x["e"] < o["b"]) if o["strand"] == "+" else (x["b"] > o["e"])
        x["side"] = ("overlaps the LSR" if x["gap"] == 0 and not (x["e"] < o["b"] or x["b"] > o["e"]) else
                     "upstream of the LSR start codon" if start_side else "downstream of the LSR stop codon")
        x["rel"] = "opposite" if x["strand"] != o["strand"] else "same"
        x["arr"] = {("opposite", "upstream of the LSR start codon"): "divergent",
                    ("opposite", "downstream of the LSR stop codon"): "convergent",
                    ("same", "upstream of the LSR start codon"): "co-directional, LOOT before the LSR",
                    ("same", "downstream of the LSR stop codon"): "co-directional, LOOT after the LSR"}.get((x["rel"], x["side"]), "overlap")
        dn = [p for p in orfs[k] if p["strand"] == x["strand"] and not (p["b"] <= x["b"] and p["e"] >= x["e"]) and
              ((x["strand"] == "+" and p["e"] > x["e"]) or (x["strand"] == "-" and p["b"] < x["b"]))]
        x["dn"] = (min(dn, key=lambda p: p["b"]) if x["strand"] == "+" else max(dn, key=lambda p: p["e"])) if dn else None
    kept.append(w)

# ---------------------------------------------------------------- 5. redundancy: clusters of the segments
with open(f"{W}/segments.fna", "w") as fh:
    for w in kept:
        fh.write(f">{w['key']}\n{w['seq'][w['eb'] - 1:w['ee']]}\n")
subprocess.run(f"{MM2} -x asm20 -c -X -N 200 -p 0.01 -t {T} {W}/segments.fna {W}/segments.fna > {W}/segments.paf 2> {W}/minimap2.log",
               shell=True, check=True)
pair = collections.defaultdict(lambda: dict(q=[], t=[], m=0, bl=0))
for l in open(f"{W}/segments.paf"):
    c = l.split("\t")
    p = pair[(c[0], c[5])]
    p["q"].append((int(c[2]), int(c[3]))); p["t"].append((int(c[7]), int(c[8])))
    p["m"] += int(c[9]); p["bl"] += int(c[10]); p["ql"] = int(c[1]); p["tl"] = int(c[6])


def union(iv):
    n, last = 0, 0
    for b, e in sorted(iv):
        b = max(b, last)
        if e > b:
            n += e - b; last = e
    return n


parent = {w["key"]: w["key"] for w in kept}


def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x


for (q, t), p in pair.items():
    if q != t and p["m"] / p["bl"] >= 0.95 and union(p["q"]) / p["ql"] >= 0.80 and union(p["t"]) / p["tl"] >= 0.80:
        parent[find(q)] = find(t)
groups = collections.defaultdict(list)
for w in kept:
    groups[find(w["key"])].append(w)
order = sorted(groups.values(), key=lambda g: (-max(x["loots"][0]["bits"] for x in g), g[0]["key"]))
n = 0
for ci, g in enumerate(order, 1):
    for w in sorted(g, key=lambda w: (w["r"]["dataset"] == "curated", w["r"]["uid"])):
        n += 1
        w["cluster"], w["cluster_n"], w["locus"] = f"C{ci:02d}", len(g), f"LOOT_LSR_{n:02d}"
kept.sort(key=lambda w: w["locus"])

# ---------------------------------------------------------------- 6. GenBank
TODAY = datetime.date.today().strftime("%d-%b-%Y").upper()


def refpos(w, p):
    """reference coordinate of window position p, or None inside an inserted segment."""
    if p < w["eb"]:
        x = w["left_ref"] - (w["eb"] - 1 - p)
    elif p > w["ee"]:
        x = w["right_ref"] + (p - w["ee"] - 1)
    elif w["colinear"]:
        x = w["left_ref"] + 1 + (p - w["eb"])
    else:
        return None
    return (x - 1) % w["glen"] + 1


def feat(w, b, e, strand, typ, partial="00", **q):
    q = {a: v for a, v in q.items() if v not in (None, "", [])}
    notes = q.get("note", [])
    notes = [notes] if isinstance(notes, str) else list(notes)
    rb, re_ = refpos(w, b), refpos(w, e)
    if typ != "source":
        notes.append(f"genome {rb:,}-{re_:,}" if rb and re_ else
                     "inside the inserted segment (no genome coordinate)" if not rb and not re_ else
                     "spans the junction of the inserted segment and the genome")
    q["note"] = notes
    lo = BeforePosition(b - 1) if partial[0] == "1" else b - 1
    hi = AfterPosition(e) if partial[1] == "1" else e
    return SeqFeature(FeatureLocation(lo, hi, strand={"+": 1, "-": -1}.get(strand, 0)), type=typ, qualifiers=q)


def tax_list(t):
    return [x[3:] for x in t.split(";") if len(x) > 3]


def write(w):
    r, k, eb, ee, s = w["r"], w["key"], w["eb"], w["ee"], w["seq"]
    seg_bp = ee - eb + 1
    tl = tax_list(r["taxonomy"])
    low = tl[-1] if tl else "Patescibacteriota"
    org = f"{low} bacterium {r['genome_id']}"
    what = {"DEL": "deleted segment", "INS": "inserted segment"}.get(r["type"], f"{w['side']} segment of the replacement")
    ev = (f"Finddel {r['type']} {r['record_id']} of genome {r['genome_id']}, sample {r['sample']}: {what}, {seg_bp:,} bp; "
          f"FILTER {r['filter']}; support {r['support']} reads, AF {r['af']}; read identity median / min "
          f"{r['idmed']} / {r['idmin'] or 'not recorded'}" + (f"; closure {r['closure']}" if r["closure"] else ""))
    F_ = [feat(w, 1, len(s), "+", "source", organism=org, mol_type="genomic DNA",
               note=[f"genome {r['genome_id']}, contig {r['contig']} (circular, {w['glen']:,} bp)", f"GTDB: {r['taxonomy']}" if r["taxonomy"] else None])]
    F_[0].qualifiers["note"] = [x for x in F_[0].qualifiers["note"] if x]
    seg_notes = [ev]
    if r["type"] == "INS":
        seg_notes.append(f"the genome lacks this segment: it was assembled from reads and is shown between the genome bases "
                         f"{w['left_ref']:,} and {refpos(w, ee + 1):,}")
    elif r["type"] == "REP" and w["side"] == "inserted":
        seg_notes.append(f"some cells carry this segment in place of genome {r['start']:,}-{r['end']:,} ({len(r['removed']):,} bp); "
                         "assembled from reads")
    elif r["type"] == "REP":
        seg_notes.append(f"some cells carry a different segment of {len(r['inserted']):,} bp in place of this one")
    else:
        seg_notes.append("the genome carries this segment, some cells of the population lack it")
    if w["j"] + w["k"] >= 3:
        seg_notes.append(f"{w['j'] + w['k']}-bp junction homology: the ends can be placed up to {w['j']} bp to the left and {w['k']} bp to the right")
    if r["curated"]:
        seg_notes.append(f"curated Saccharibacteria element {r['curated']}")
    if w["cluster_n"] > 1:
        seg_notes.append(f"sequence cluster {w['cluster']}: {w['cluster_n']} records of this set carry the same element (>= 95 % identity over >= 80 % of both)")
    F_.append(feat(w, eb, ee, "+", "mobile_element", mobile_element_type="other:InDel segment (putative integrative element)",
                   note=seg_notes))
    if 3 <= w["j"] + w["k"] <= 500:
        hom = s[eb - 1 - w["j"]:eb - 1 + w["k"]]
        txt = f"{len(hom)}-bp junction homology" + (f" {hom}" if len(hom) <= 40 else "")
        F_.append(feat(w, eb - w["j"], eb - 1 + w["k"], "+", "repeat_region", rpt_type="direct", note=txt + ", left copy"))
        F_.append(feat(w, ee + 1 - w["j"], ee + w["k"], "+", "repeat_region", rpt_type="direct", note=txt + ", right copy"))
    for t in trnas[k]:
        d = min(abs(t["e"] - eb), abs(t["b"] - eb), abs(t["b"] - ee), abs(t["e"] - ee))
        near = (t["b"] <= eb <= t["e"]) or (t["b"] <= ee <= t["e"]) or d <= 100
        t["near"] = near
        F_.append(feat(w, t["b"], t["e"], t["strand"], "tRNA", product="tRNA, isotype undetermined" if t["aa"] == "Undet" else f"tRNA-{t['aa']}",
                       note=[f"anticodon {t['anti']}; tRNAscan-SE -B, {t['bits']} bits"] +
                            (["at an end of the InDel segment (within 100 bp): candidate integration target"] if near else [])))
    for x in loots[k]:
        notes = [f"Infernal cmsearch, Rfam RF03000, {x['bits']} bits (gathering threshold {GA}), model {x['mb']}-{x['me']}"]
        if "lsr" in x:
            o = x["lsr"]
            notes.append(f"nearest large serine recombinase: {o['tag']} ({len(o['aa'])} aa), {x['gap']:,} bp away, {x['rel']} strand; "
                         f"LOOT {x['side']} ({x['arr']})")
            if x["dn"]:
                p = x["dn"]
                g_ = (p["b"] - x["e"] - 1) if x["strand"] == "+" else (x["b"] - p["e"] - 1)
                notes.append(f"next ORF on the LOOT strand: {p['tag']} ({len(p['aa'])} aa, {p['product']}), "
                             + (f"{g_} bp after the LOOT 3' end" if g_ >= 0 else f"overlaps the LOOT 3' end by {-g_} bp"))
        else:
            notes.append("outside the InDel segment")
        F_.append(feat(w, x["b"], x["e"], x["strand"], "ncRNA", ncRNA_class="other", gene="LOOT", product="LOOT RNA",
                       db_xref="RFAM:RF03000", note=notes))
    for o in orfs[k]:
        sub = Seq(s[o["b"] - 1:o["e"]])
        sub = sub if o["strand"] == "+" else sub.reverse_complement()
        assert str(sub.translate(table=11)).rstrip("*")[1:] == o["aa"][1:], o["id"]
        notes = [f"{len(o['aa'])} aa; pyrodigal (meta), start {o['start_type']}"] + o["notes"] + [o["where"]]
        if o["partial"] != "00":
            notes.insert(1, "partial: the ORF runs past the window end")
        for x in w["loots"]:
            if x.get("lsr") is o:
                notes.append(f"the recombinase nearest to the LOOT RNA ({x['b']}-{x['e']}): {x['gap']:,} bp, {x['rel']} strand, {x['arr']}")
        # codon_start for an ORF whose 5' end is cut by the window
        cs = 1
        F_.append(feat(w, o["b"], o["e"], o["strand"], "CDS", partial=o["partial"], locus_tag=o["tag"], product=o["product"],
                       codon_start=cs, transl_table=11, translation=o["aa"], note=notes))
    rank = {"source": 0, "mobile_element": 1}
    F_.sort(key=lambda f: (int(f.location.start), rank.get(f.type, 2), -int(f.location.end)))
    lsr_txt = "; ".join(f"{o['tag']} {o['b']}-{o['e']} ({o['strand']}), {len(o['aa'])} aa" for o in w["lsrs"])
    loot_txt = "; ".join(f"{x['b']}-{x['e']} ({x['strand']}), {x['bits']} bits" for x in w["loots"])
    if w["colinear"]:
        mapping = (f"The whole window is genome sequence: contig {r['contig']} {refpos(w, 1):,}-{refpos(w, len(s)):,} "
                   f"(1-based closed" + ("; the window passes the origin of the circular contig)." if refpos(w, 1) > refpos(w, len(s)) else ")."))
    else:
        mapping = (f"Window 1-{eb - 1} = genome {refpos(w, 1):,}-{refpos(w, eb - 1):,}; window {eb}-{ee} = the segment assembled from "
                   f"reads; window {ee + 1}-{len(s)} = genome {refpos(w, ee + 1):,}-{refpos(w, len(s)):,} (contig {r['contig']}, 1-based closed).")
    comment = (f"{w['locus']} = {r['uid']}" + (f" ({w['side']} segment)" if r["type"] == "REP" else "") + f". Source: {r['source']}.\n"
               f"{ev}.\n"
               f"Sequence = the allele that carries the segment: the segment (window {eb}-{ee}) with {FLANK:,} bp of the genome on each side.\n"
               f"{mapping}\n"
               f"LOOT RNA in the segment: {loot_txt}. Large serine recombinase in the segment: {lsr_txt}.\n"
               "Annotation: pyrodigal meta ORFs; Pfam 36 hmmsearch --cut_ga; proMGE / TRdb recombinase subfamily HMMs --cut_ga; "
               "Infernal cmsearch RF03000 --cut_ga; tRNAscan-SE -B. Large serine recombinase = Pfam Recombinase, or Resolvase with "
               "Zn_ribbon_recom, or Resolvase in a protein >= 350 aa. Products are Pfam domain names, not curated functions.")
    rec = SeqRecord(Seq(s), id=w["locus"], name=w["locus"],
                    description=f"{r['genome_id']} {r['record_id']} ({r['type']}{', ' + w['side'] if r['type'] == 'REP' else ''}, {seg_bp:,} bp) "
                                f"with LOOT RNA and large serine recombinase, {FLANK:,} bp flanks",
                    annotations={"molecule_type": "DNA", "topology": "linear", "data_file_division": "BCT", "date": TODAY,
                                 "organism": org, "source": org, "taxonomy": tl, "comment": comment})
    rec.features = F_
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", f"{r['genome_id']}__{r['record_id']}" + (f"_{w['side']}" if r["type"] == "REP" else ""))
    w["file"] = f"{w['locus']}__{safe}.gbk"
    SeqIO.write(rec, f"{OUT}/gbk/{w['file']}", "genbank")
    return rec


for old in os.listdir(f"{OUT}/gbk"):
    os.remove(f"{OUT}/gbk/{old}")
allrec = []
for w in kept:
    for i, o in enumerate(orfs[w["key"]], 1):
        o["tag"] = f"{w['locus'].replace('_', '')}_{i:03d}"
    allrec.append(write(w))
SeqIO.write(allrec, f"{OUT}/all_loot_lsr_indels.gbk", "genbank")

# ---------------------------------------------------------------- 7. tables
cols = ["locus", "file", "record_uid", "source", "dataset", "habitat", "sample", "genome_id", "contig", "tax_class", "tax_order",
        "tax_family", "tax_genus", "taxonomy", "type", "segment", "start", "end", "segment_bp", "filter", "support", "af",
        "read_identity_median", "read_identity_min", "closure", "curated_element", "cluster", "cluster_records",
        "window_bp", "segment_window_start", "segment_window_end", "junction_homology_bp", "n_loot_in_segment",
        "loot_window_start", "loot_window_end", "loot_strand", "loot_bits", "lsr_locus_tag", "lsr_window_start", "lsr_window_end",
        "lsr_strand", "lsr_aa", "lsr_pfam", "lsr_promge", "lsr_position", "loot_lsr_gap_bp", "loot_strand_vs_lsr", "loot_side_of_lsr",
        "arrangement", "next_orf_on_loot_strand", "trna_at_segment_end", "n_cds_window", "n_lsr_in_segment"]
with open(f"{OUT}/manifest.txt", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for w in kept:
        r = w["r"]
        tx = dict(x.split("__", 1) for x in r["taxonomy"].split(";") if "__" in x)
        for x in w["loots"]:
            o, p = x["lsr"], x["dn"]
            row = dict(locus=w["locus"], file="gbk/" + w["file"], record_uid=r["uid"], source=r["source"], dataset=r["dataset"],
                       habitat=r["habitat"], sample=r["sample"], genome_id=r["genome_id"], contig=r["contig"], tax_class=tx.get("c", ""),
                       tax_order=tx.get("o", ""), tax_family=tx.get("f", ""), tax_genus=tx.get("g", ""), taxonomy=r["taxonomy"],
                       type=r["type"], segment=w["side"], start=r["start"], end=r["end"], segment_bp=w["ee"] - w["eb"] + 1,
                       filter=r["filter"], support=r["support"], af=r["af"], read_identity_median=r["idmed"],
                       read_identity_min=r["idmin"], closure=r["closure"], curated_element=r["curated"], cluster=w["cluster"],
                       cluster_records=w["cluster_n"], window_bp=len(w["seq"]), segment_window_start=w["eb"], segment_window_end=w["ee"],
                       junction_homology_bp=w["j"] + w["k"], n_loot_in_segment=len(w["loots"]), loot_window_start=x["b"],
                       loot_window_end=x["e"], loot_strand=x["strand"], loot_bits=x["bits"], lsr_locus_tag=o["tag"],
                       lsr_window_start=o["b"], lsr_window_end=o["e"], lsr_strand=o["strand"], lsr_aa=len(o["aa"]), lsr_pfam=o["pfam"],
                       lsr_promge=o["promge"], lsr_position=o["where"], loot_lsr_gap_bp=x["gap"], loot_strand_vs_lsr=x["rel"],
                       loot_side_of_lsr=x["side"], arrangement=x["arr"],
                       next_orf_on_loot_strand=f"{p['tag']}: {len(p['aa'])} aa, {p['product']}" if p else "",
                       trna_at_segment_end=";".join(("tRNA-undetermined" if t["aa"] == "Undet" else f"tRNA-{t['aa']}({t['anti']})")
                                                    for t in trnas[w["key"]] if t.get("near")),
                       n_cds_window=len(orfs[w["key"]]), n_lsr_in_segment=len(w["lsrs"]))
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")
with open(f"{OUT}/not_included.txt", "w") as fh:
    fh.write("record_uid\tsource\ttype\tsegment\tsegment_bp\tloot_bits\treason\n")
    for w, why in dropped:
        r = w["r"]
        fh.write(f"{r['uid']}\t{r['source']}\t{r['type']}\t{w['side']}\t{w['ee'] - w['eb'] + 1}\t"
                 f"{';'.join(str(x['bits']) for x in w['loots'])}\t{why}\n")

# ---------------------------------------------------------------- 8. README (every number computed here)
M = list(csv.DictReader(open(f"{OUT}/manifest.txt"), delimiter="\t"))
files = {m["locus"]: m for m in M}.values()
cnt = lambda rows, c: ", ".join(f"{k} {v}" for k, v in collections.Counter(m[c] for m in rows).most_common())
gaps = sorted(int(m["loot_lsr_gap_bp"]) for m in M)
nrec = len({m["record_uid"] for m in M})
multi = [g for g in order if len(g) > 1]
two = [m for m in files if m["n_loot_in_segment"] != "1"]
trna = sum(1 for m in files if m["trna_at_segment_end"])
clu_lines = "\n".join(
    f"| {g[0]['cluster']} | {len(g)} | {'-'.join(dict.fromkeys(f'{v:,}' for v in (min(x['ee'] - x['eb'] + 1 for x in g), max(x['ee'] - x['eb'] + 1 for x in g))))} | "
    f"{', '.join(sorted(x['locus'][-2:] for x in g))} | {', '.join(sorted({x['r']['genome_id'] for x in g}))} |" for g in order)
readme = f"""# InDels that carry a LOOT RNA and a large serine recombinase: annotated GenBank files

Built {datetime.date.today()} with `bench/loot_lsr_gbk.py` of the Finddel repository. Every number below is computed by
that script from the files in this folder.

## What this is
Finddel finds insertions, deletions and replacements (InDels) between the cells of a population and their assembled
genome, from PacBio HiFi metagenome reads. Some of these InDels are integrative elements of CPR bacteria
(Patescibacteria) that carry a **LOOT RNA** (Rfam RF03000, a structured RNA of unknown function described from the
candidate phyla Latescibacteria, OD1, OP11 and TM7) next to a **large serine recombinase (LSR)**, the integrase of the element. This folder holds one
annotated sequence per such InDel.

| file | content |
|---|---|
| `gbk/LOOT_LSR_NN__<genome>__<record>.gbk` | one GenBank file per InDel segment ({len(files)} files) |
| `all_loot_lsr_indels.gbk` | the same {len(files)} records in one multi-record GenBank file |
| `manifest.txt` | tab-separated table, one row per LOOT RNA ({len(M)} rows): the record, its evidence, the LOOT, its recombinase, their arrangement |
| `not_included.txt` | InDels with a LOOT RNA but no LSR gene in the segment ({len(dropped)}), with the reason |

## Which InDels
- {len(files)} segments of {nrec} Finddel records in {len({m['genome_id'] for m in M})} genomes. Source: {cnt(files, 'source')}.
- Record types: {cnt(files, 'type')}. Host class (GTDB): {cnt(files, 'tax_class')}.
- Selection: every complete insertion / deletion / replacement >= 500 bp of the release `{RELNAME}`
  ({len(rows):,} records on {len(rtax):,} circular genomes of {len({r['dataset'] for r in rows.values()})} datasets) was searched with the RF03000 covariance model at the Rfam
  gathering threshold ({GA} bits). All hits are in CPR genomes. Four LOOT elements of the curated Saccharibacteria round
  (six curated genomes x 30 rice-field samples) that no release record carries were added, one representative record
  each. A segment is included when a large serine recombinase gene lies in it (at least half of the gene inside).
- A replacement (REP) has two segments, the removed and the inserted one; a file is written for each segment that holds a
  LOOT RNA and an LSR (the file name ends in `_removed` or `_inserted`).

## What a file shows
- **Sequence** = the allele that carries the segment: the InDel segment plus {FLANK:,} bp of the genome on each side. For a
  deletion this is genome sequence throughout. For an insertion the middle part is the sequence Finddel assembled from
  the reads and the flanks are the genome at the insertion site. The COMMENT block gives the coordinates.
- `mobile_element`: the InDel segment, with the Finddel evidence (FILTER, supporting reads, allele frequency, identity of
  the supporting reads).
- `ncRNA` LOOT RNA: bit score, the nearest LSR with distance and strand, the next gene on the LOOT strand.
- `CDS`: pyrodigal genes with translation, the Pfam 36 domains (name, description, residues, bit score) and the proMGE
  recombinase subfamily when one matches. The `product` is a Pfam domain name, not a curated function.
- `tRNA`: tRNAscan-SE; a tRNA within 100 bp of a segment end is marked as the candidate integration target
  ({trna} of {len(files)} segments have one).
- `repeat_region`: the two copies of the junction homology when the segment ends can be shifted by >= 3 bp.

## What to keep in mind
- **The same element appears in several files.** The {len(files)} segments form {len(order)} sequence clusters (>= 95 % identity over
  >= 80 % of both segments); {len(multi)} clusters have more than one record (the same element in related genomes or samples,
  or two alleles at one site). Use `cluster` in the manifest to take one per element.
- **Nested records.** A short segment can lie inside a longer record of the same genome (for example LOOT_LSR_16 inside
  LOOT_LSR_17); both carry the same LOOT RNA and recombinase and are in different clusters.
- **Two LOOT RNAs.** {len(two)} segments carry two LOOT RNAs, each with its own LSR (two manifest rows per file).
- **Arrangement** (per LOOT RNA, {len(M)} rows): {cnt(M, 'arrangement')}. Distance between the LOOT RNA and its LSR:
  {gaps[0]:,}-{gaps[-1]:,} bp, median {gaps[len(gaps) // 2]:,} bp.
- **The recombinase often crosses the segment end** ({cnt(M, 'lsr_position')}): part of the gene then lies in the genome flank next to the integration site.
- **LSR rule**: Pfam Recombinase, or Resolvase with Zn_ribbon_recom, or Resolvase in a protein >= 350 aa, all at the Pfam
  gathering threshold. Domain sets of the {len(M)} recombinases: {cnt(M, 'lsr_pfam')}.
- **Inserted segments are read assemblies**, not polished genome sequence; FILTER WEAK_CLOSURE marks the less certain ones
  (FILTER of the {len(files)} segments: {cnt(files, 'filter')}).
- **Allele frequency** is the fraction of reads at the site that support the InDel in that sample; an element may also
  persist as a free circle, which read depth does not show.
- **Taxonomy** strings are copied from the release table, which mixes two GTDB releases: the same element can carry two
  class names in two genomes.
- Coordinates are 1-based closed. Genomes are circular contigs; a window may pass the contig origin.

## Clusters
| cluster | records | segment bp | LOOT_LSR numbers | genomes |
|---|---|---|---|---|
{clu_lines}

## Methods
pyrodigal 3 (meta mode) on each window; HMMER hmmsearch `--cut_ga` against Pfam 36 and against the proMGE / TRdb
recombinase subfamily HMMs; Infernal cmsearch `--cut_ga` with RF03000 (Rfam 15.1); tRNAscan-SE `-B`; minimap2 `-x asm20`
all-against-all of the segments for the clusters (single linkage). Finddel: one-genome mapping of all HiFi reads of the
sample (identity >= 0.98), analysis identity 0.995, minimum support 2 reads.
"""
open(f"{OUT}/README.md", "w").write(readme)
print(f"records {len(recs)}, windows {len(wins)}, written {len(kept)}, not included {len(dropped)}, clusters {len(order)}")
for w, why in dropped:
    print("  dropped", w["r"]["uid"], w["side"], why)
