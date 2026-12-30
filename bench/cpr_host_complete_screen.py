#!/usr/bin/env python
"""Screen of ALL complete NCBI genomes for integrative elements shared between CPR (Patescibacteria, mostly oral
Saccharibacteria) and bacteria of lineages that host CPR episymbionts (shuai 2026-11-21). Extension of the 27-pair
screen known_cpr_host_lsr.py (in backup/lsr_exploratory_scripts_2026-12-28 of the data root since 2026-12-28); positive control = Saccharibacteria FS15P vs Arachnia propionica F0700.

Work dir W = /groups/banfield/projects/multienv/findel/known_cpr_hosts/2026-11-21_complete
Sub-commands (python -I bench/cpr_host_complete_screen.py <cmd>; resumable; all in env sv_bench unless said):
  meta      NCBI datasets v2 dataset_report for the taxa (complete genomes), W/tables/ncbi_reports.jsonl
  download  genomes -> W/genomes/<acc>/{genome.fna,genomic.gff,protein.faa}; reuses known_cpr_hosts/2026-11-21 by symlink
  genomes   genomes.tsv (+ length check against the NCBI report, skani dereplication of one species when huge)
  nucl      CPR x host minimap2 asm20 -> blocks, rRNA/tRNA filter, blastn refinement  (tables/blocks*.tsv)
  classify  flank test, genes, recombinases, tRNA, sibling empty-site test, families
  protein   six-frame LSR sets of both sides + mmseqs CPR vs host / CPR
  report-tables  markdown fragments
All coordinates 1-based closed. NCBI is sent nothing but taxon names and accessions.
"""
import argparse
import collections
import csv
import glob
import gzip
import io
import json
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import zipfile

KN = "/groups/banfield/projects/multienv/findel/known_cpr_hosts"
OLD = f"{KN}/2026-11-21"
W = f"{KN}/2026-11-21_complete"
G = f"{W}/genomes"
T = f"{W}/tables"
WK = f"{W}/work"
BIN = "/shared/software/bin"
THREADS = 8
API = "https://api.ncbi.nlm.nih.gov/datasets/v2"

CPR_TAXA = ["Candidatus Saccharibacteria", "Patescibacteria group",
            # complete CPR genomes the two names above miss (found by checking the manifest accessions, 2026-11-21)
            "Candidatus Nanosynbacter", "Candidatus Absconditabacteria", "Minisyncoccia"]
HOST_TAXA = ["Actinomycetaceae", "Propionibacteriaceae", "Gordonia", "Leucobacter", "Cellulosimicrobium"]


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, executable="/bin/bash", **kw)


def http(url, data=None, tries=6, binary=False):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json",
                                                                   "User-Agent": "curl/8"})
            with urllib.request.urlopen(req, timeout=600) as r:
                b = r.read()
            return b if binary else b.decode()
        except Exception as e:  # noqa
            code = getattr(e, "code", 0)
            if k == tries - 1 or (code and code not in (429, 500, 502, 503, 504)):
                raise
            time.sleep(5 * (k + 1))


# ---------------------------------------------------------------- meta
def cmd_meta():
    out = f"{T}/ncbi_reports.jsonl"
    seen = {}
    for side, taxa in (("cpr", CPR_TAXA), ("host", HOST_TAXA)):
        for tx in taxa:
            tok = ""
            n = 0
            while True:
                url = (f"{API}/genome/taxon/{urllib.parse.quote(tx)}/dataset_report?"
                       f"filters.assembly_level=complete_genome&filters.assembly_source=all&page_size=1000")
                if tok:
                    url += "&page_token=" + urllib.parse.quote(tok)
                d = json.loads(http(url))
                for r in d.get("reports", []):
                    r["_side"] = side
                    r["_taxon_query"] = tx
                    seen.setdefault(r["accession"], r)
                    n += 1
                tok = d.get("next_page_token", "")
                time.sleep(0.4)
                if not tok:
                    break
            print(side, tx, n, flush=True)
    with open(out, "w") as f:
        for r in seen.values():
            f.write(json.dumps(r) + "\n")
    print("distinct reports", len(seen))


def load_reports():
    return [json.loads(l) for l in open(f"{T}/ncbi_reports.jsonl")]


def manifest():
    rows = list(csv.DictReader(open(f"{OLD}/manifest.tsv"), delimiter="\t"))
    return [r for r in rows if r["accession"] not in ("NA", "")]


def pick_accessions():
    """one accession per assembly: the RefSeq (GCF) twin when the report has one, else the GenBank one"""
    reps = load_reports()
    acc = {}
    for r in reps:
        a = r["accession"]
        p = r.get("paired_accession")
        use = p if p and p.startswith("GCF") else a
        # the report of a GCA with a GCF twin describes the same assembly
        if use not in acc or r["accession"].startswith("GCF"):
            acc[use] = r
    return acc


# ---------------------------------------------------------------- download
def cmd_download():
    acc = pick_accessions()
    man = {r["accession"]: r for r in manifest()}
    os.makedirs(G, exist_ok=True)
    todo = []
    for a in list(acc) + [m for m in man if m not in acc]:
        d = f"{G}/{a}"
        if os.path.exists(f"{d}/genome.fna") and os.path.getsize(f"{d}/genome.fna") > 0:
            continue
        od = f"{OLD}/genomes/{a}"
        if os.path.exists(f"{od}/genome.fna"):
            os.makedirs(d, exist_ok=True)
            for fn in ("genome.fna", "genomic.gff", "protein.faa"):
                if os.path.exists(f"{od}/{fn}") and not os.path.exists(f"{d}/{fn}"):
                    os.symlink(f"{od}/{fn}", f"{d}/{fn}")
            continue
        todo.append(a)
    print("to download", len(todo), flush=True)
    B = 20
    for i in range(0, len(todo), B):
        batch = todo[i:i + B]
        body = json.dumps({"accessions": batch,
                           "include_annotation_type": ["GENOME_FASTA", "GENOME_GFF", "PROT_FASTA"]}).encode()
        try:
            z = http(f"{API}/genome/download", data=body, binary=True)
        except Exception as e:  # noqa
            print("FAILED batch", batch[0], e, flush=True)
            for a in batch:
                try:
                    z = http(f"{API}/genome/accession/{a}/download?include_annotation_type=GENOME_FASTA"
                             f"&include_annotation_type=GENOME_GFF&include_annotation_type=PROT_FASTA", binary=True)
                    unpack(z, [a])
                except Exception as e2:  # noqa
                    print("FAILED", a, e2, flush=True)
            continue
        unpack(z, batch)
        print("downloaded", i + len(batch), "/", len(todo), flush=True)
        time.sleep(1)


def unpack(zbytes, accs):
    zf = zipfile.ZipFile(io.BytesIO(zbytes))
    for name in zf.namelist():
        m = re.match(r"ncbi_dataset/data/(GC[AF]_\d+\.\d+)/(.+)$", name)
        if not m:
            continue
        a, fn = m.groups()
        if fn.endswith(".fna") or fn.endswith(".fa"):
            tgt = "genome.fna"
        elif fn == "genomic.gff":
            tgt = "genomic.gff"
        elif fn == "protein.faa":
            tgt = "protein.faa"
        else:
            continue
        d = f"{G}/{a}"
        os.makedirs(d, exist_ok=True)
        with open(f"{d}/{tgt}", "wb") as f:
            f.write(zf.read(name))


# ---------------------------------------------------------------- genomes
def fasta_lengths(path):
    L = collections.OrderedDict()
    n = None
    with open(path) as f:
        for line in f:
            if line[0] == ">":
                n = line[1:].split()[0]
                L[n] = 0
            else:
                L[n] += len(line.strip())
    return L


def biosample_attr(r):
    at = {a["name"].lower(): a.get("value", "") for a in r.get("assembly_info", {}).get("biosample", {}).get("attributes", [])}
    return at


def cmd_genomes():
    acc = pick_accessions()
    man = {r["accession"]: r for r in manifest()}
    rows = []
    for a, r in acc.items():
        if not os.path.exists(f"{G}/{a}/genome.fna"):
            continue
        rows.append((a, r, r["_side"]))
    for a, m in man.items():
        if a not in acc and os.path.exists(f"{G}/{a}/genome.fna"):
            rows.append((a, None, m["role"]))
    out = []
    for a, r, side in rows:
        L = fasta_lengths(f"{G}/{a}/genome.fna")
        tot = sum(L.values())
        if r:
            org = r["organism"]["organism_name"]
            strain = (r["organism"].get("infraspecific_names") or {}).get("strain") or \
                     (r["organism"].get("infraspecific_names") or {}).get("isolate", "")
            tx = r["organism"]["tax_id"]
            nlen = int(r["assembly_stats"]["total_sequence_length"])
            lev = r["assembly_info"]["assembly_level"]
            at = biosample_attr(r)
            src = at.get("isolation_source") or at.get("isolation source", "")
            hostf = at.get("host") or at.get("lab_host") or ""
            labh = at.get("lab_host", "")
        else:
            m = man[a]
            org, strain, tx, nlen, lev = m["organism"], m["strain"], "", tot, m["assembly_level"]
            src, hostf, labh = m["habitat"], "", ""
        out.append(dict(accession=a, side=side, organism=org, strain=strain, taxid=tx, family="", genus="",
                        length=tot, ncbi_length=nlen, length_ok="yes" if tot == nlen else "NO",
                        replicons=len(L), level=lev, isolation_source=src, host=hostf, lab_host=labh,
                        in_manifest="yes" if a in man else "", path=f"{G}/{a}"))
    # lineage (family / genus) from taxids via datasets taxonomy
    tids = sorted({str(o["taxid"]) for o in out if o["taxid"]})
    lin = {}
    for i in range(0, len(tids), 200):
        d = json.loads(http(f"{API}/taxonomy/taxon/{','.join(tids[i:i + 200])}/dataset_report?page_size=1000"))
        for t in d.get("reports", []):
            tx = t["taxonomy"]
            lin[str(tx["tax_id"])] = tx.get("classification", {})
        time.sleep(0.4)
    for o in out:
        c = lin.get(str(o["taxid"]), {})
        o["family"] = c.get("family", {}).get("name", "")
        o["genus"] = c.get("genus", {}).get("name", "") or o["organism"].split()[0]
        if o["in_manifest"] and not o["family"]:
            o["genus"] = o["organism"].split()[0]
    out.sort(key=lambda o: (o["side"], o["organism"], o["accession"]))
    cols = list(out[0].keys())
    with open(f"{T}/genomes.tsv", "w") as f:
        w = csv.DictWriter(f, cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(len(out), collections.Counter(o["side"] for o in out), "length mismatches",
          sum(o["length_ok"] == "NO" for o in out))




# ---------------------------------------------------------------- shared helpers
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
SRHMM = f"{WK}/sr_tr.hmm"          # Resolvase PF00239, Recombinase PF07508, Zn_ribbon_recom PF13408, Phage_integrase PF00589
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def read_fa(path):
    d = collections.OrderedDict()
    n = None
    with open(path) as f:
        for line in f:
            if line[0] == ">":
                n = line[1:].split()[0]
                d[n] = []
            else:
                d[n].append(line.strip())
    return collections.OrderedDict((k, "".join(v).upper()) for k, v in d.items())


def rc(s):
    return s.translate(COMP)[::-1]


def genomes_df(keep=True):
    df = pd.read_csv(f"{T}/genomes.tsv", sep="\t", dtype=str).fillna("")
    df["length"] = df["length"].astype(int)
    return df


def union_len(iv):
    iv = sorted(iv)
    tot, ce = 0, None
    cs = None
    for s, e in iv:
        if cs is None:
            cs, ce = s, e
        elif s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    if cs is not None:
        tot += ce - cs + 1
    return tot


def merge_iv(iv, gap=0):
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + gap + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


_GFF = {}


def gff_feats(acc):
    if acc in _GFF:
        return _GFF[acc]
    p = f"{G}/{acc}/genomic.gff"
    L = []
    if os.path.exists(p):
        for line in open(p):
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("CDS", "rRNA", "tRNA", "tmRNA", "ncRNA"):
                continue
            at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            prod = urllib.parse.unquote(at.get("product", at.get("Name", "")))
            L.append(dict(contig=f[0], type=f[2], start=int(f[3]), end=int(f[4]), strand=f[6], product=prod,
                          pseudo=at.get("pseudo", "") == "true" or "partial" in at.get("note", ""), prot=at.get("Name", ""),
                          tag=at.get("locus_tag", at.get("ID", ""))))
    _GFF[acc] = L
    return L


def rna_iv(acc):
    d = collections.defaultdict(list)
    for g in gff_feats(acc):
        if g["type"] in ("rRNA", "tRNA", "tmRNA"):
            d[g["contig"]].append((g["start"], g["end"]))
    return d


# six-frame ORFs -----------------------------------------------------------------------------------------
_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
_AA = np.frombuffer(("KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF" + "X").encode(), np.uint8)


def six_frame_orfs(seq, minaa):
    """ORFs between stop codons (stop to stop, trimmed to the first Met), >= minaa aa; 1-based closed forward
    coordinates (stop codon included); yields (start, end, strand, protein)."""
    L = len(seq)
    out = []
    for strand, s in (("+", seq), ("-", rc(seq))):
        arr = _CODE[np.frombuffer(s.encode(), np.uint8)]
        for f in range(3):
            n = (L - f) // 3
            if n < minaa:
                continue
            a = arr[f:f + 3 * n].reshape(n, 3)
            valid = (a < 4).all(1)
            idx = np.where(valid, a[:, 0].astype(np.int32) * 16 + a[:, 1] * 4 + a[:, 2], 64)
            aa = _AA[idx]
            stops = np.flatnonzero(aa == 42)
            bounds = np.concatenate(([-1], stops, [n]))
            for i in range(len(bounds) - 1):
                p0, p1 = bounds[i] + 1, bounds[i + 1]       # aa positions p0..p1-1
                if p1 - p0 < minaa:
                    continue
                seg = aa[p0:p1].tobytes()
                k = seg.find(b"M")
                if k < 0 or len(seg) - k < minaa:
                    continue
                q0 = p0 + k
                nt0 = f + 3 * q0                              # 0-based on the strand
                nt1 = f + 3 * p1 + 3 if p1 < n else f + 3 * p1  # include the stop codon
                nt1 = min(nt1, L)
                if strand == "+":
                    st, en = nt0 + 1, nt1
                else:
                    st, en = L - nt1 + 1, L - nt0
                out.append((st, en, strand, seg[k:].decode()))
    return out


def hmm_scores(faa, tag):
    """hmmsearch --cut_ga of the four Pfam models; returns {orf_id: {model: bits}} (domain-independent full-seq)"""
    tbl = f"{WK}/{tag}.tbl"
    sh(f"{BIN}/hmmsearch --cut_ga --cpu {THREADS} --noali --tblout {tbl} {SRHMM} {faa} > /dev/null")
    res = collections.defaultdict(dict)
    for line in open(tbl):
        if line[0] == "#":
            continue
        f = line.split()
        res[f[0]][f[2]] = float(f[5])
    return res


def classify_sr(m, length):
    """serine recombinase = Resolvase plus Recombinase or Zn_ribbon_recom (all above GA); LSR additionally >= 400 aa"""
    sr = "Resolvase" in m and ("Recombinase" in m or "Zn_ribbon_recom" in m)
    ssr = "Resolvase" in m and not sr
    tyr = "Phage_integrase" in m
    lsr = sr and length >= 400
    return ("LSR" if lsr else "SR" if sr else "res" if ssr else "") , tyr


# ---------------------------------------------------------------- genomes: skani species
def cmd_species():
    df = genomes_df()
    cpr = df[df.side == "cpr"]
    lst = f"{WK}/cpr_list.txt"
    open(lst, "w").write("".join(f"{G}/{a}/genome.fna\n" for a in cpr.accession))
    sh(f"{BIN}/skani triangle -l {lst} -t {THREADS} -E --min-af 15 -o {WK}/cpr_skani.tsv 2> {WK}/cpr_skani.log")
    par = {a: a for a in cpr.accession}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    rows = []
    for l in list(open(f"{WK}/cpr_skani.tsv"))[1:]:
        f = l.split("\t")
        a = re.search(r"(GC[AF]_\d+\.\d+)", f[0]).group(1)
        b = re.search(r"(GC[AF]_\d+\.\d+)", f[1]).group(1)
        ani = float(f[2])
        rows.append((a, b, ani, float(f[3]), float(f[4])))
        if ani >= 95 and min(float(f[3]), float(f[4])) >= 50:
            par[find(a)] = find(b)
    cl = collections.defaultdict(list)
    for a in cpr.accession:
        cl[find(a)].append(a)
    out = []
    for i, (k, v) in enumerate(sorted(cl.items(), key=lambda kv: (-len(kv[1]), kv[0]))):
        for a in v:
            out.append((a, f"S{i + 1:03d}", len(v)))
    pd.DataFrame(out, columns=["accession", "species_cluster", "cluster_size"]).to_csv(f"{T}/cpr_species.tsv", sep="\t",
                                                                                       index=False)
    print("CPR genomes", len(cpr), "species clusters (ANI >= 95, AF >= 50)", len(cl))


def relatives_map(min_ani=90.0, min_af=40.0):
    """relatives for the empty-site test: other CPR genomes with skani ANI >= 90 and both AF >= 40 (the HMT-488 clade is
    92-95 % ANI, below the 95 % species line)"""
    rel = collections.defaultdict(list)
    for l in list(open(f"{WK}/cpr_skani.tsv"))[1:]:
        f = l.split("\t")
        a = re.search(r"(GC[AF]_\d+\.\d+)", f[0]).group(1)
        b = re.search(r"(GC[AF]_\d+\.\d+)", f[1]).group(1)
        if float(f[2]) >= min_ani and min(float(f[3]), float(f[4])) >= min_af and a != b:
            rel[a].append(b)
            rel[b].append(a)
    return rel


def species_map():
    d = pd.read_csv(f"{T}/cpr_species.tsv", sep="\t")
    return dict(zip(d.accession, d.species_cluster))


# ---------------------------------------------------------------- nucl: CPR x host minimap2 asm20
MIN_ALN, MIN_ID = 500, 0.80
CHUNK_BP = 450_000_000


def prep_fastas():
    df = genomes_df()
    cpr = f"{WK}/cpr_all.fa"
    chunks = []
    if not os.path.exists(cpr + ".done"):
        with open(cpr, "w") as o:
            for a in df[df.side == "cpr"].accession:
                for n, s in read_fa(f"{G}/{a}/genome.fna").items():
                    o.write(f">{a}|{n}\n{s}\n")
        open(cpr + ".done", "w").write("ok")
    if not os.path.exists(f"{WK}/host_chunks.done"):
        k, tot, o = 0, 0, None
        for a in df[df.side == "host"].accession:
            if o is None or tot > CHUNK_BP:
                if o:
                    o.close()
                k += 1
                tot = 0
                o = open(f"{WK}/host_chunk_{k}.fa", "w")
            for n, s in read_fa(f"{G}/{a}/genome.fna").items():
                o.write(f">{a}|{n}\n{s}\n")
                tot += len(s)
        o.close()
        open(f"{WK}/host_chunks.done", "w").write(str(k))
    k = int(open(f"{WK}/host_chunks.done").read())
    return cpr, [f"{WK}/host_chunk_{i}.fa" for i in range(1, k + 1)]


def parse_paf(path, same_ok=True):
    rows = []
    for line in open(path):
        f = line.split("\t")
        blk = int(f[10])
        if blk < MIN_ALN:
            continue
        idt = int(f[9]) / blk
        if idt < MIN_ID:
            continue
        qa, qc = f[0].split("|", 1) if "|" in f[0] else (f[0], f[0])
        ta, tc = f[5].split("|", 1) if "|" in f[5] else (f[5], f[5])
        if not same_ok and qa == ta:
            continue
        rows.append((qa, qc, int(f[2]) + 1, int(f[3]), f[4], ta, tc, int(f[7]) + 1, int(f[8]), blk, idt, int(f[1]),
                     int(f[6])))
    return rows


PAFCOLS = ["qacc", "qcontig", "qs", "qe", "strand", "tacc", "tcontig", "ts", "te", "blk", "idt", "qlen", "tlen"]


def cmd_align():
    cpr, chunks = prep_fastas()
    os.makedirs(f"{WK}/paf", exist_ok=True)
    jobs = [(c, f"{WK}/paf/host_{i + 1}.paf") for i, c in enumerate(chunks)] + [(cpr, f"{WK}/paf/cpr_cpr.paf")]
    for tgt, out in jobs:
        if os.path.exists(out + ".done"):
            continue
        t0 = time.time()
        sh(f"/home/shuaiw/miniconda3/envs/finddel/bin/minimap2 -cx asm20 --secondary=yes -N 50 -p 0.1 -t {THREADS} "
           f"{tgt} {cpr} > {out} 2> {out}.log")
        open(out + ".done", "w").write("ok")
        print("minimap2", tgt, round(time.time() - t0), "s", flush=True)
    rows = []
    for tgt, out in jobs[:-1]:
        rows += parse_paf(out)
    pd.DataFrame(rows, columns=PAFCOLS).to_csv(f"{T}/aln_cpr_host.tsv", sep="\t", index=False)
    pd.DataFrame(parse_paf(jobs[-1][1], same_ok=False), columns=PAFCOLS).to_csv(f"{T}/aln_cpr_cpr.tsv", sep="\t",
                                                                                 index=False)
    print("alignments", len(rows))


def make_blocks(aln, qgap=2000, tgap=10000):
    """merge alignments of one (cpr contig, host contig, strand) less than qgap apart on the CPR side"""
    out = []
    aln = aln.sort_values(["qacc", "qcontig", "tacc", "tcontig", "strand", "qs"])
    for key, g in aln.groupby(["qacc", "qcontig", "tacc", "tcontig", "strand"], sort=False):
        cur = None
        for r in g.itertuples():
            if cur and r.qs - cur["qe"] <= qgap and (abs(r.ts - cur["te"]) <= tgap or abs(r.te - cur["ts"]) <= tgap):
                cur["qe"] = max(cur["qe"], r.qe)
                cur["ts"], cur["te"] = min(cur["ts"], r.ts), max(cur["te"], r.te)
                cur["q_iv"].append((r.qs, r.qe))
                cur["m"] += r.idt * r.blk
                cur["b"] += r.blk
                cur["n"] += 1
                cur["idmin"] = min(cur["idmin"], r.idt)
                cur["idmax"] = max(cur["idmax"], r.idt)
            else:
                if cur:
                    out.append(cur)
                cur = dict(qacc=key[0], qcontig=key[1], tacc=key[2], tcontig=key[3], strand=key[4], qs=r.qs, qe=r.qe,
                           ts=r.ts, te=r.te, q_iv=[(r.qs, r.qe)], m=r.idt * r.blk, b=r.blk, n=1, idmin=r.idt,
                           idmax=r.idt, qlen=r.qlen, tlen=r.tlen)
        if cur:
            out.append(cur)
    for c in out:
        c["aligned_bp"] = union_len(c["q_iv"])
        c["identity"] = c["m"] / c["b"]
        del c["q_iv"], c["m"], c["b"]
    return pd.DataFrame(out)


def frac_overlap(s, e, ivs):
    if not ivs:
        return 0.0
    cov = union_len([(max(s, a), min(e, b)) for a, b in ivs if b >= s and a <= e])
    return cov / (e - s + 1)


def cmd_blocks():
    aln = pd.read_csv(f"{T}/aln_cpr_host.tsv", sep="\t")
    bl = make_blocks(aln)
    gdf = genomes_df().set_index("accession")
    # annotation-based rRNA / tRNA overlap, both sides
    qf, tf = [], []
    for r in bl.itertuples():
        qf.append(frac_overlap(r.qs, r.qe, rna_iv(r.qacc).get(r.qcontig, [])))
        tf.append(frac_overlap(r.ts, r.te, rna_iv(r.tacc).get(r.tcontig, [])))
    bl["rna_frac_q"], bl["rna_frac_t"] = qf, tf
    # rRNA reference from every annotated rRNA >= 1 kb, blast of the CPR-side block sequences
    ref = f"{WK}/rrna_ref.fa"
    if not os.path.exists(ref):
        with open(ref, "w") as o:
            for a in gdf.index:
                feats = [g for g in gff_feats(a) if g["type"] == "rRNA" and g["end"] - g["start"] >= 900]
                if not feats:
                    continue
                fa = read_fa(f"{G}/{a}/genome.fna")
                for i, g in enumerate(feats):
                    s = fa[g["contig"]][g["start"] - 1:g["end"]]
                    o.write(f">{a}|{i}|{g['product'].replace(' ', '_')}\n{s if g['strand'] == '+' else rc(s)}\n")
        sh(f"makeblastdb -in {ref} -dbtype nucl -out {ref} > /dev/null" if False else
           f"{BIN}/makeblastdb -in {ref} -dbtype nucl > /dev/null")
    # unique CPR-side spans
    spans = bl[["qacc", "qcontig", "qs", "qe"]].drop_duplicates()
    qfa = f"{WK}/block_q.fa"
    seqs = {}
    with open(qfa, "w") as o:
        cache = {}
        for r in spans.itertuples():
            if r.qacc not in cache:
                cache = {r.qacc: read_fa(f"{G}/{r.qacc}/genome.fna")}
            o.write(f">{r.qacc}|{r.qcontig}|{r.qs}|{r.qe}\n{cache[r.qacc][r.qcontig][r.qs - 1:r.qe]}\n")
    sh(f"{BIN}/blastn -task megablast -query {qfa} -db {ref} -evalue 1e-10 -perc_identity 80 -num_threads {THREADS} "
       f"-outfmt '6 qseqid qstart qend pident length' > {WK}/block_rrna.tsv")
    cov = collections.defaultdict(list)
    for l in open(f"{WK}/block_rrna.tsv"):
        f = l.split()
        if int(f[4]) >= 100:
            cov[f[0]].append((min(int(f[1]), int(f[2])), max(int(f[1]), int(f[2]))))
    rr = []
    for r in bl.itertuples():
        k = f"{r.qacc}|{r.qcontig}|{r.qs}|{r.qe}"
        rr.append(frac_overlap(1, r.qe - r.qs + 1, cov.get(k, [])))
    bl["rrna_blast_frac"] = rr
    bl["rna_removed"] = (bl[["rna_frac_q", "rna_frac_t", "rrna_blast_frac"]].max(axis=1) >= 0.5)
    bl.to_csv(f"{T}/blocks_all.tsv", sep="\t", index=False)
    print("blocks", len(bl), "removed as rRNA / tRNA", int(bl.rna_removed.sum()), "kept", int((~bl.rna_removed).sum()))


def cmd_checks():
    """host vs itself, CPR vs sibling, via the same minimap2 settings"""
    gdf = genomes_df()
    out = []
    for name, a, b in (("host vs itself F0700", "GCF_005696855.1", "GCF_005696855.1"),
                       ("CPR FS15P vs sibling CM006", "GCF_010202115.1", "GCF_013100825.1"),
                       ("CPR FS15P vs FS15P", "GCF_010202115.1", "GCF_010202115.1")):
        sh(f"/home/shuaiw/miniconda3/envs/finddel/bin/minimap2 -cx asm20 --secondary=yes -N 50 -p 0.1 -t 4 "
           f"{G}/{b}/genome.fna {G}/{a}/genome.fna > {WK}/chk.paf 2>/dev/null")
        rows = parse_paf(f"{WK}/chk.paf")
        n = len(rows)
        qlen = sum(r[11] for r in {(r[0], r[1]): r for r in rows}.values()) or 1
        cov = union_len([(r[2], r[3]) for r in rows])
        ids = [r[10] for r in rows]
        out.append(f"{name}: {n} alignments >= 500 bp, query covered {cov} of {qlen} bp ({100 * cov / qlen:.1f} %), "
                   f"identity median {np.median(ids):.4f}" if rows else f"{name}: none")
    # positive control: blastn FS15P vs F0700, aligned bp inside the two element windows (extent known from the
    # 2026-11-21 report: copy 1 119,057-140,050, copy 2 795,050-817,006)
    bo = subprocess.run(f"{BIN}/blastn -task blastn -dust no -evalue 1e-10 -query {G}/GCF_010202115.1/genome.fna "
                        f"-subject {G}/GCF_005696855.1/genome.fna -outfmt '6 qstart qend sstart send pident length' "
                        f"-max_hsps 500", shell=True, capture_output=True, text=True, executable="/bin/bash").stdout
    hs = [(min(int(f[0]), int(f[1])), max(int(f[0]), int(f[1])), int(f[2]), int(f[3]), float(f[4]), int(f[5]))
          for f in (l.split("\t") for l in bo.splitlines()) if float(f[4]) >= 70 and int(f[5]) >= 100]
    for name, a, b in (("copy 1 (tRNA-Val)", 119057, 140050), ("copy 2 (tRNA-Ile)", 795050, 817006)):
        w = [h for h in hs if h[1] >= a and h[0] <= b]
        cov = union_len([(max(a, h[0]), min(b, h[1])) for h in w])
        ident = sum(h[4] * h[5] for h in w) / max(1, sum(h[5] for h in w))
        hostpos = sorted({(h[2], h[3]) for h in w})
        out.append(f"positive control blastn FS15P vs F0700, {name}: {cov} bp of the window {a}-{b} aligned ({len(w)} HSPs >= "
                   f"70 % / 100 bp, weighted identity {ident:.1f} %, F0700 span {min(min(x) for x in hostpos)}-"
                   f"{max(max(x) for x in hostpos)})")
    # six-frame SR search must contain the two FS15P LSR reading frames
    sr = pd.read_csv(f"{T}/sr_all.tsv", sep="\t")
    for lab, st, en in (("copy 2 LSR NCBI 815,040-817,049", 815040, 817049), ("copy 1 LSR 138,210-140,120", 138210, 140120)):
        x = sr[(sr.side == "cpr") & sr.id.str.startswith("GCF_010202115.1|") & (sr.source == "sixframe")]
        hit = []
        for r in x.itertuples():
            a_, b_ = [int(v) for v in r.id.split("|")[2].split("-")]
            if b_ == en and a_ <= st + 60:
                hit.append(f"{r.id.split('|')[2]} {r.aa} aa {r.cls} [{r.bits}]")
        out.append(f"six-frame SR search, FS15P {lab}: " + ("; ".join(hit) if hit else "NOT FOUND"))
    open(f"{T}/checks_selfsibling.txt", "w").write("\n".join(out) + "\n")
    print("\n".join(out))




# ---------------------------------------------------------------- classify: regions
def binomial(org):
    w = [x for x in re.sub(r"[()\[\]]", "", org).split() if x not in ("Candidatus",)]
    return " ".join(w[:2])


def regions_from_blocks(bl, gap=2000):
    out = []
    for (a, c), g in bl.groupby(["qacc", "qcontig"]):
        cur = None
        for r in g.sort_values("qs").itertuples():
            if cur and r.qs - cur["end"] <= gap:
                cur["end"] = max(cur["end"], r.qe)
                cur["blocks"].append(r)
            else:
                if cur:
                    out.append(cur)
                cur = dict(cpr=a, contig=c, start=r.qs, end=r.qe, blocks=[r])
        if cur:
            out.append(cur)
    return out


def summarize_region(reg, gdf):
    per = collections.defaultdict(list)
    for b in reg["blocks"]:
        per[b.tacc].append(b)
    best, bb = None, -1
    rows = []
    for t, bs in per.items():
        ab = sum(b.aligned_bp for b in bs)
        idn = sum(b.identity * b.aligned_bp for b in bs) / ab
        rows.append((t, ab, idn))
        if ab > bb:
            best, bb, bid = t, ab, idn
    orgs = {t: gdf.loc[t, "organism"] for t in per if t in gdf.index}
    return dict(best_host=best, best_host_org=orgs.get(best, ""), best_aligned_bp=bb, best_identity=round(bid, 4),
                id_min=round(min(b.idmin for b in reg["blocks"]), 4), id_max=round(max(b.idmax for b in reg["blocks"]), 4),
                n_host_genomes=len(per), n_host_species=len({binomial(o) for o in orgs.values()}),
                n_host_genera=len({binomial(o).split()[0] for o in orgs.values()}),
                host_species=";".join(sorted({binomial(o) for o in orgs.values()}))[:300])


def cmd_regions():
    bl = pd.read_csv(f"{T}/blocks_all.tsv", sep="\t")
    gdf = genomes_df().set_index("accession")
    regs_pre = regions_from_blocks(bl)
    kept = bl[~bl.rna_removed]
    regs = regions_from_blocks(kept)
    print("regions before rRNA/tRNA filter", len(regs_pre), "after", len(regs))
    # contig host-likeness: kept-block coverage of each CPR contig
    cov = {}
    for (a, c), g in kept.groupby(["qacc", "qcontig"]):
        cov[(a, c)] = union_len(list(zip(g.qs, g.qe))) / g.qlen.iloc[0]
    aln_h = pd.read_csv(f"{T}/aln_cpr_host.tsv", sep="\t")
    aln_c = pd.read_csv(f"{T}/aln_cpr_cpr.tsv", sep="\t")
    hidx = {k: list(zip(g.qs, g.qe)) for k, g in aln_h.groupby(["qacc", "qcontig"])}
    cidx = {k: list(zip(g.qs, g.qe)) for k, g in aln_c.groupby(["qacc", "qcontig"])}
    rows = []
    for i, r in enumerate(sorted(regs, key=lambda r: (r["cpr"], r["contig"], r["start"]))):
        d = summarize_region(r, gdf)
        a, c, s, e = r["cpr"], r["contig"], r["start"], r["end"]
        clen = r["blocks"][0].qlen
        d.update(region_id=f"R{i + 1:04d}", cpr=a, contig=c, start=s, end=e, length=e - s + 1, contig_len=clen,
                 contig_host_frac=round(cov.get((a, c), 0), 3))
        # flank test: host cover of the kept-block alignments vs other-CPR cover of the CPR-CPR alignments
        hk = list(zip(kept[(kept.qacc == a) & (kept.qcontig == c)].qs, kept[(kept.qacc == a) & (kept.qcontig == c)].qe))
        for side, (fs, fe) in (("L", (max(1, s - 5000), s - 1)), ("R", (e + 1, min(clen, e + 5000)))):
            if fe - fs + 1 < 1000:
                d[f"flank{side}_len"], d[f"flank{side}_host"], d[f"flank{side}_cpr"] = max(0, fe - fs + 1), "", ""
                continue
            d[f"flank{side}_len"] = fe - fs + 1
            d[f"flank{side}_host"] = round(frac_overlap(fs, fe, hk), 3)
            d[f"flank{side}_cpr"] = round(frac_overlap(fs, fe, cidx.get((a, c), [])), 3)
        rows.append(d)
    df = pd.DataFrame(rows)

    def verdict(r):
        if r.contig_host_frac >= 0.5:
            return "host-like replicon"
        fl = [(r[f"flank{s}_host"], r[f"flank{s}_cpr"]) for s in "LR" if r[f"flank{s}_host"] != ""]
        if not fl:
            return "no flank (contig end)"
        if all(h < 0.2 or h < c for h, c in fl):
            return "CPR-like flanks"
        return "host-like flank"
    df["flank_verdict"] = df.apply(verdict, axis=1)
    df.to_csv(f"{T}/regions_raw.tsv", sep="\t", index=False)
    print(df.flank_verdict.value_counts().to_string())


def blastn_extent(qfa, subject, qoff):
    """blastn -task blastn -dust no of the region (+ margins) against ONE host genome; returns largest merged block"""
    out = subprocess.run(f"{BIN}/blastn -task blastn -dust no -evalue 1e-10 -query {qfa} -subject {subject} "
                         f"-outfmt '6 qstart qend sstart send pident length sseqid' -max_hsps 200",
                         shell=True, capture_output=True, text=True, executable="/bin/bash").stdout
    h = []
    for l in out.splitlines():
        f = l.split("\t")
        qs, qe = sorted((int(f[0]), int(f[1])))
        if float(f[4]) >= 70 and int(f[5]) >= 100:
            h.append((f[6], qs, qe, int(f[2]), int(f[3]), float(f[4]), int(f[5])))
    best = None
    for sid in {x[0] for x in h}:
        hs = sorted(x for x in h if x[0] == sid)
        hs.sort(key=lambda x: x[1])
        cur = None
        blocks = []
        for x in hs:
            if cur and x[1] - cur["qe"] <= 2000 and min(x[3], x[4]) - max(cur["sid"]) <= 20000 and \
                    min(cur["sid"]) - max(x[3], x[4]) <= 20000:
                cur["qe"] = max(cur["qe"], x[2])
                cur["iv"].append((x[1], x[2]))
                cur["w"].append((x[5], x[6]))
                cur["sid"].extend((x[3], x[4]))
            else:
                if cur:
                    blocks.append(cur)
                cur = dict(sid=[x[3], x[4]], qs=x[1], qe=x[2], iv=[(x[1], x[2])], w=[(x[5], x[6])], ctg=sid)
        if cur:
            blocks.append(cur)
        for b in blocks:
            b["aln"] = union_len(b["iv"])
            if best is None or b["aln"] > best["aln"]:
                best = b
    if not best:
        return None
    pid = sum(p * n for p, n in best["w"]) / sum(n for p, n in best["w"])
    return dict(qs=best["qs"] + qoff, qe=best["qe"] + qoff, aln=best["aln"], pident=round(pid, 2), host_contig=best["ctg"],
                host_s=min(best["sid"]), host_e=max(best["sid"]))


def cmd_refine():
    df = pd.read_csv(f"{T}/regions_raw.tsv", sep="\t", dtype={"best_host": str})
    os.makedirs(f"{WK}/regions", exist_ok=True)
    rows = []
    cache = {}
    for r in df.itertuples():
        if r.cpr not in cache:
            cache = {r.cpr: read_fa(f"{G}/{r.cpr}/genome.fna")}
        seq = cache[r.cpr][r.contig]
        ws, we = max(1, r.start - 1500), min(len(seq), r.end + 1500)
        qfa = f"{WK}/regions/{r.region_id}_win.fa"
        open(qfa, "w").write(f">{r.region_id}\n{seq[ws - 1:we]}\n")
        x = blastn_extent(qfa, f"{G}/{r.best_host}/genome.fna", ws - 1)
        if x:
            ns, ne = min(r.start, x["qs"]), max(r.end, x["qe"])
            rows.append(dict(region_id=r.region_id, bn_start=x["qs"], bn_end=x["qe"], bn_aligned=x["aln"],
                             bn_pident=x["pident"], host_contig=x["host_contig"], host_start=x["host_s"], host_end=x["host_e"],
                             fin_start=ns, fin_end=ne))
        else:
            rows.append(dict(region_id=r.region_id, fin_start=r.start, fin_end=r.end))
        # final sequence for family clustering
        s2, e2 = rows[-1]["fin_start"], rows[-1]["fin_end"]
        open(f"{WK}/regions/{r.region_id}.fa", "w").write(f">{r.region_id}\n{seq[s2 - 1:e2]}\n")
    out = df.merge(pd.DataFrame(rows), on="region_id")
    out["fin_len"] = out.fin_end - out.fin_start + 1
    out.to_csv(f"{T}/regions_refined.tsv", sep="\t", index=False)
    print("refined", len(out))


# ---------------------------------------------------------------- classify: genes, recombinases, tRNA, siblings
def window_orfs_hmm(df):
    faa = f"{WK}/region_orfs.faa"
    meta = {}
    cache = {}
    with open(faa, "w") as o:
        for r in df.itertuples():
            if r.cpr not in cache:
                cache = {r.cpr: read_fa(f"{G}/{r.cpr}/genome.fna")}
            seq = cache[r.cpr][r.contig]
            ws, we = max(1, r.fin_start - 2000), min(len(seq), r.fin_end + 2000)
            for st, en, sd, pr in six_frame_orfs(seq[ws - 1:we], 100):
                oid = f"{r.region_id}|{st + ws - 1}-{en + ws - 1}|{sd}"
                o.write(f">{oid}\n{pr}\n")
                meta[oid] = (st + ws - 1, en + ws - 1, sd, len(pr))
    sc = hmm_scores(faa, "region_orfs")
    res = collections.defaultdict(list)
    for oid, m in sc.items():
        cls, tyr = classify_sr(m, meta[oid][3])
        if cls or tyr:
            st, en, sd, ln = meta[oid]
            res[oid.split("|")[0]].append(dict(start=st, end=en, strand=sd, aa=ln, cls=cls or "", tyrosine=bool(tyr),
                                               bits=";".join(f"{k}={v:.0f}" for k, v in sorted(m.items()))))
    return res


def trna_near(acc, contig, s, e, gap=300):
    out = []
    for g in gff_feats(acc):
        if g["contig"] == contig and g["type"] == "tRNA":
            if g["end"] >= s - gap and g["start"] <= s + 0 and True:
                out.append(("left", g["product"], g["start"], g["end"], g["strand"]))
            elif g["start"] <= e + gap and g["end"] >= e:
                out.append(("right", g["product"], g["start"], g["end"], g["strand"]))
            elif s <= g["start"] and g["end"] <= e and (g["start"] - s <= gap or e - g["end"] <= gap):
                out.append(("inside_end", g["product"], g["start"], g["end"], g["strand"]))
    return out


def sibling_test(row, sibs):
    seq = read_fa(f"{G}/{row.cpr}/genome.fna")[row.contig]
    ws, we = max(1, row.fin_start - 7000), min(len(seq), row.fin_end + 7000)
    qfa = f"{WK}/regions/{row.region_id}_sib.fa"
    open(qfa, "w").write(f">q\n{seq[ws - 1:we]}\n")
    lf, rf = (ws, row.fin_start - 1), (row.fin_end + 1, we)
    res = {}
    for sb in sibs:
        out = subprocess.run(f"{BIN}/blastn -task blastn -evalue 1e-20 -query {qfa} -subject {G}/{sb}/genome.fna "
                             f"-outfmt '6 qstart qend sstart send pident length sseqid' -max_hsps 100", shell=True,
                             capture_output=True, text=True, executable="/bin/bash").stdout
        hs = []
        for l in out.splitlines():
            f = l.split("\t")
            if float(f[4]) >= 80 and int(f[5]) >= 200:
                qs, qe = sorted((int(f[0]), int(f[1])))
                hs.append((qs + ws - 1, qe + ws - 1, int(f[2]), int(f[3]), f[6]))

        def cov(a, b):
            return union_len([(max(a, x[0]), min(b, x[1])) for x in hs if x[1] >= a and x[0] <= b]) / max(1, b - a + 1) \
                if b >= a else 0.0
        cl, cr, ce = cov(*lf), cov(*rf), cov(row.fin_start, row.fin_end)
        if ce >= 0.5:
            res[sb] = "present"
        elif cl >= 0.4 and cr >= 0.4 and ce < 0.2:
            L_ = [x for x in hs if x[0] < row.fin_start and x[1] <= row.fin_start + 200]   # microhomology at the junction
            R_ = [x for x in hs if x[1] > row.fin_end and x[0] >= row.fin_end - 200]
            if L_ and R_:
                a = max(L_, key=lambda x: x[1])
                b = min(R_, key=lambda x: x[0])
                same = a[4] == b[4] and ((a[3] > a[2]) == (b[3] > b[2]))
                gap = (b[2] - a[3]) if a[3] > a[2] else (a[3] - b[2])
                res[sb] = "empty" if same and abs(gap) <= 3000 else "not testable"
            else:
                res[sb] = "not testable"
        else:
            res[sb] = "not testable"
    return res


def cmd_classify():
    df = pd.read_csv(f"{T}/regions_refined.tsv", sep="\t", dtype={"best_host": str})
    gdf = genomes_df().set_index("accession")
    sp = species_map()
    members = relatives_map()
    man = list(csv.DictReader(open(f"{OLD}/manifest.tsv"), delimiter="\t"))
    pair_host = collections.defaultdict(list)
    for m in man:
        if m["role"] == "cpr":
            pair_host[m["accession"]] += [h for h in man if h["pair_id"] == m["pair_id"] and h["role"] == "host"]
    srs = window_orfs_hmm(df)
    out = []
    for r in df.itertuples():
        feats = [g for g in gff_feats(r.cpr) if g["contig"] == r.contig and g["type"] == "CDS" and g["end"] >= r.fin_start
                 and g["start"] <= r.fin_end]
        genes = "; ".join(f"{g['start']}-{g['end']}({g['strand']}){'[pseudo]' if g['pseudo'] else ''} {g['product']}"
                          for g in feats)
        kw = [k for k in ("transposase", "integrase", "recombinase", "phage", "restriction", "methyltransferase", "toxin",
                          "conjugal", "relaxase", "type IV", "mobile", "IS", "CRISPR", "resolvase", "tRNA", "ribosomal")
              if re.search(k, genes, re.I)]
        tr = trna_near(r.cpr, r.contig, r.fin_start, r.fin_end)
        sr = srs.get(r.region_id, [])
        sibs = members.get(r.cpr, [])
        st = sibling_test(r, sibs) if sibs and r.flank_verdict == "CPR-like flanks" else {}
        cnt = collections.Counter(st.values())
        # own host
        ph = pair_host.get(r.cpr, [])
        own = "no cultivation host recorded"
        if ph:
            bo = binomial(gdf.loc[r.best_host, "organism"]) if r.best_host in gdf.index else ""
            if any(h["accession"] == r.best_host for h in ph):
                own = "own cultivation host genome"
            elif any(binomial(h["organism"]) == bo for h in ph):
                own = "same species as the own host"
            elif any(binomial(h["organism"]).split()[0] == bo.split()[0] for h in ph):
                own = "same genus as the own host"
            else:
                own = "other genus than the own host"
        d = r._asdict()
        d.pop("Index")
        d.update(cpr_species=sp[r.cpr], cpr_org=gdf.loc[r.cpr, "organism"], cpr_strain=gdf.loc[r.cpr, "strain"],
                 cpr_host_field=gdf.loc[r.cpr, "host"] or gdf.loc[r.cpr, "lab_host"],
                 best_host_strain=gdf.loc[r.best_host, "strain"] if r.best_host in gdf.index else "",
                 best_host_family=gdf.loc[r.best_host, "family"] if r.best_host in gdf.index else "",
                 n_genes=len(feats), keywords=",".join(kw), genes=genes[:3000],
                 recombinases=" | ".join(f"{x['start']}-{x['end']}({x['strand']}) {x['aa']}aa {x['cls'] or ''}"
                                         f"{'TYR' if x['tyrosine'] else ''} [{x['bits']}]" for x in sr),
                 has_LSR=any(x["cls"] == "LSR" for x in sr), has_SR=any(x["cls"] in ("LSR", "SR") for x in sr),
                 has_tyr=any(x["tyrosine"] for x in sr),
                 trna=";".join(f"{a}:{b}:{c}-{d_}({e})" for a, b, c, d_, e in tr),
                 n_siblings=len(sibs), sib_empty=cnt["empty"], sib_present=cnt["present"],
                 sib_untestable=cnt["not testable"], own_host_status=own)
        out.append(d)
    o = pd.DataFrame(out)
    o.to_csv(f"{T}/regions_classified.tsv", sep="\t", index=False)
    print("classified", len(o))




# ---------------------------------------------------------------- protein level
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

LSR_MINAA_CPR, LSR_MINAA_HOST = 150, 300


def orf_job(a):
    acc, minaa = a
    out = f"{WK}/orfs/{acc}.faa"
    if os.path.exists(out + ".done"):
        return acc, int(open(out + ".done").read())
    n = 0
    with open(out, "w") as o:
        for c, s in read_fa(f"{G}/{acc}/genome.fna").items():
            for st, en, sd, pr in six_frame_orfs(s, minaa):
                o.write(f">{acc}|{c}|{st}-{en}|{sd}\n{pr}\n")
                n += 1
    open(out + ".done", "w").write(str(n))
    return acc, n


def stream_fa(path, keep=None):
    n, buf = None, []
    for line in open(path):
        if line[0] == ">":
            if n is not None and (keep is None or n in keep):
                yield n, "".join(buf)
            n, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if n is not None and (keep is None or n in keep):
        yield n, "".join(buf)


def cmd_lsr():
    os.makedirs(f"{WK}/orfs", exist_ok=True)
    df = genomes_df()
    jobs = [(a, LSR_MINAA_CPR if s == "cpr" else LSR_MINAA_HOST) for a, s in zip(df.accession, df.side)]
    with ProcessPoolExecutor(THREADS) as ex:
        tot = collections.Counter()
        for acc, n in ex.map(orf_job, jobs, chunksize=4):
            tot[df.set_index("accession").loc[acc, "side"]] += n
    print("six-frame ORFs", dict(tot), flush=True)
    recs = []
    for side in ("cpr", "host"):
        faa = f"{WK}/orfs_{side}.faa"
        with open(faa, "w") as o:
            for a in df[df.side == side].accession:
                o.write(open(f"{WK}/orfs/{a}.faa").read())
            # NCBI proteins as well (ids prefixed ncbi|)
            for a in df[df.side == side].accession:
                p = f"{G}/{a}/protein.faa"
                if os.path.exists(p):
                    for n, s in stream_fa(p):
                        o.write(f">ncbi|{a}|{n}\n{s}\n")
        sc = hmm_scores(faa, f"orfs_{side}")
        keep = {k for k, m in sc.items() if classify_sr(m, 10 ** 6)[0] or classify_sr(m, 10 ** 6)[1]}
        for n, s in stream_fa(faa, keep):
            cls, tyr = classify_sr(sc[n], len(s))
            recs.append(dict(side=side, id=n, aa=len(s), cls=cls, tyrosine=tyr, bits=";".join(f"{k}={v:.0f}" for k, v in
                                                                                         sorted(sc[n].items())),
                             seq=s, source="ncbi" if n.startswith("ncbi|") else "sixframe"))
        print(side, "hits", sum(r["side"] == side for r in recs), flush=True)
    d = pd.DataFrame(recs)
    # drop NCBI proteins that are contained in a six-frame ORF of the same genome (same gene)
    keepi = []
    six = collections.defaultdict(list)
    for r in d[d.source == "sixframe"].itertuples():
        six[r.id.split("|")[0]].append(r.seq)
    for r in d.itertuples():
        if r.source == "ncbi":
            acc = r.id.split("|")[1]
            keepi.append(not any(r.seq[1:] in x or x[1:] in r.seq for x in six.get(acc, [])))
        else:
            keepi.append(True)
    d = d[keepi].copy()
    d["acc"] = [i.split("|")[1] if i.startswith("ncbi|") else i.split("|")[0] for i in d.id]
    d.drop(columns="seq").to_csv(f"{T}/sr_all.tsv", sep="\t", index=False)
    for side in ("cpr", "host"):
        with open(f"{WK}/lsr_{side}.faa", "w") as o:
            for r in d[(d.side == side) & (d.cls == "LSR")].itertuples():
                o.write(f">{r.id}\n{r.seq}\n")
    print(d.groupby(["side", "cls", "source"]).size().to_string())


def cmd_mmseqs():
    sp = species_map()
    gdf = genomes_df().set_index("accession")
    tmp = f"{WK}/mmtmp"
    os.makedirs(tmp, exist_ok=True)
    fmt = "query,target,pident,alnlen,qlen,tlen,qcov,tcov,bits,evalue"
    for tag, tgt in (("host", f"{WK}/lsr_host.faa"), ("cpr", f"{WK}/lsr_cpr.faa")):
        out = f"{T}/mmseqs_cpr_vs_{tag}.tsv"
        sh(f"{BIN}/mmseqs easy-search {WK}/lsr_cpr.faa {tgt} {out}.raw {tmp} -s 7.5 -e 1e-5 --threads {THREADS} "
           f"--max-seqs 2000 --format-output {fmt} -v 1 && rm -rf {tmp}/*")
        h = pd.read_csv(out + ".raw", sep="\t", names=fmt.split(","))
        h.to_csv(out, sep="\t", index=False)
    meta = pd.read_csv(f"{T}/sr_all.tsv", sep="\t")
    meta = meta.set_index("id")
    hh = pd.read_csv(f"{T}/mmseqs_cpr_vs_host.tsv", sep="\t")
    hc = pd.read_csv(f"{T}/mmseqs_cpr_vs_cpr.tsv", sep="\t")

    def acc_of(i):
        return i.split("|")[1] if i.startswith("ncbi|") else i.split("|")[0]
    hc["qa"], hc["ta"] = hc["query"].map(acc_of), hc["target"].map(acc_of)
    hc["same_species"] = hc.qa.map(sp) == hc.ta.map(sp)
    hc = hc[~hc.same_species]
    hh["qa"], hh["ta"] = hh["query"].map(acc_of), hh["target"].map(acc_of)
    best_h = hh.sort_values("bits", ascending=False).drop_duplicates("query")
    best_c = hc.sort_values("bits", ascending=False).drop_duplicates("query")
    q = meta[(meta.side == "cpr") & (meta.cls == "LSR")].reset_index()
    q = q.rename(columns={"id": "query", "acc": "qa"})
    q = q.merge(best_h[["query", "target", "pident", "qcov", "tcov", "ta"]].rename(
        columns={"target": "best_host", "pident": "host_id", "qcov": "host_qcov", "tcov": "host_tcov", "ta": "host_acc"}),
        on="query", how="left")
    q = q.merge(best_c[["query", "target", "pident", "qcov", "tcov"]].rename(
        columns={"target": "best_cpr_other", "pident": "cpr_other_id", "qcov": "cpr_qcov", "tcov": "cpr_tcov"}),
        on="query", how="left")
    q["host_organism"] = q.host_acc.map(lambda a: gdf.loc[a, "organism"] if isinstance(a, str) and a in gdf.index else "")
    q["cpr_species"] = q.qa.map(sp)
    q["cpr_organism"] = q.qa.map(lambda a: gdf.loc[a, "organism"])
    q["host_type"] = (q.host_id.fillna(0) >= q.cpr_other_id.fillna(0) + 5) & (q.host_id.fillna(0) >= 40)
    q.to_csv(f"{T}/protein_lsr_table.tsv", sep="\t", index=False)
    sel = hh[(hh.pident >= 60) & (hh.qcov >= 0.7) & (hh.tcov >= 0.7)].sort_values("pident", ascending=False)
    sel["cpr_organism"] = sel.qa.map(lambda a: gdf.loc[a, "organism"])
    sel["host_organism"] = sel.ta.map(lambda a: gdf.loc[a, "organism"] if a in gdf.index else "")
    sel.to_csv(f"{T}/protein_pairs_ge60.tsv", sep="\t", index=False)
    print("CPR LSRs", len(q), "with a host hit", int(q.host_id.notna().sum()), "pairs >= 60 % / 70 % cov", len(sel),
          "host-type", int(q.host_type.sum()))
    print(q.host_id.describe().to_string())



# ---------------------------------------------------------------- deepdive: protein-level extent of every region
def window_proteins(acc, contig, s, e):
    """NCBI proteins of CDS features overlapping s..e on contig; {prot_id: (start, end, strand, product, seq)}"""
    prots = {n.split()[0]: (n, sq) for n, sq in stream_fa(f"{G}/{acc}/protein.faa")} if os.path.exists(f"{G}/{acc}/protein.faa") else {}
    out = {}
    for g in gff_feats(acc):
        if g["type"] == "CDS" and g["contig"] == contig and g["end"] >= s and g["start"] <= e and g["prot"] in prots:
            out[g["prot"]] = (g["start"], g["end"], g["strand"], g["product"], prots[g["prot"]][1])
    return out


def cmd_deepdive():
    df = pd.read_csv(f"{T}/regions_classified.tsv", sep="\t", dtype={"best_host": str}).fillna("")
    os.makedirs(f"{WK}/dd", exist_ok=True)
    rows = []
    for r in df.itertuples():
        if not r.host_contig:
            continue
        cw = window_proteins(r.cpr, r.contig, r.fin_start - 20000, r.fin_end + 20000)
        hw = window_proteins(r.best_host, r.host_contig, int(r.host_start) - 20000, int(r.host_end) + 20000)
        if not cw or not hw:
            rows.append(dict(region_id=r.region_id, n_cpr_prot=len(cw), n_host_prot=len(hw)))
            continue
        qf, tf = f"{WK}/dd/{r.region_id}_q.faa", f"{WK}/dd/{r.region_id}_t.faa"
        open(qf, "w").write("".join(f">{k}\n{v[4]}\n" for k, v in cw.items()))
        open(tf, "w").write("".join(f">{k}\n{v[4]}\n" for k, v in hw.items()))
        out = subprocess.run(f"{BIN}/blastp -query {qf} -subject {tf} -evalue 1e-5 -outfmt '6 qseqid sseqid pident qcovs scovs length' "
                             f"-max_hsps 1", shell=True, capture_output=True, text=True, executable="/bin/bash").stdout
        best = {}
        for l in out.splitlines():
            f = l.split("\t")
            if float(f[2]) >= 40 and float(f[3]) >= 60 and float(f[4]) >= 60:
                if f[0] not in best or float(f[2]) > best[f[0]][1]:
                    best[f[0]] = (f[1], float(f[2]))
        pos = sorted((cw[k][0], cw[k][1], k, cw[k][3], v[1]) for k, v in best.items())
        rows.append(dict(region_id=r.region_id, n_cpr_prot=len(cw), n_host_prot=len(hw), n_shared_prot=len(best),
                         shared_span_cpr=f"{pos[0][0]}-{pos[-1][1]}" if pos else "",
                         shared_span_bp=(pos[-1][1] - pos[0][0] + 1) if pos else 0,
                         shared_genes=" | ".join(f"{a}-{b} {d} {pid:.0f}%" for a, b, k, d, pid in pos)[:2500]))
    pd.DataFrame(rows).to_csv(f"{T}/regions_deepdive.tsv", sep="\t", index=False)
    print("deepdive", len(rows))



# ---------------------------------------------------------------- loci, families, events
def cmd_families():
    c = pd.read_csv(f"{T}/regions_classified.tsv", sep="\t", dtype={"best_host": str}).fillna("")
    dd = pd.read_csv(f"{T}/regions_deepdive.tsv", sep="\t").fillna("")
    c = c.merge(dd, on="region_id", how="left")
    sp = species_map()
    gdf = genomes_df().set_index("accession")
    blocks = pd.read_csv(f"{T}/blocks_all.tsv", sep="\t")
    blocks = blocks[~blocks.rna_removed]
    # 1. loci: regions of one CPR contig less than 10 kb apart (the divergent middle of an element breaks blocks)
    loci = []
    for (a, ct), g in c.sort_values("fin_start").groupby(["cpr", "contig"]):
        cur = None
        for r in g.itertuples():
            if cur and r.fin_start - cur["end"] <= 10000:
                cur["end"] = max(cur["end"], r.fin_end)
                cur["regions"].append(r.region_id)
            else:
                if cur:
                    loci.append(cur)
                cur = dict(cpr=a, contig=ct, start=r.fin_start, end=r.fin_end, regions=[r.region_id])
        if cur:
            loci.append(cur)
    cr = c.set_index("region_id")
    relmap = relatives_map()
    rows = []
    for i, L in enumerate(loci):
        rg = cr.loc[L["regions"]]
        hosts = set()
        for x in rg.itertuples():
            b = blocks[(blocks.qacc == L["cpr"]) & (blocks.qcontig == L["contig"]) & (blocks.qe >= x.fin_start) &
                       (blocks.qs <= x.fin_end)]
            hosts |= set(b.tacc)
        orgs = [binomial(gdf.loc[h, "organism"]) for h in hosts if h in gdf.index]
        top = rg.sort_values("best_aligned_bp", ascending=False).iloc[0]
        # empty-site test on the LOCUS (element extent), against relatives (skani ANI >= 90 %)
        import types
        rel_l = relmap.get(L["cpr"], [])
        st_ = sibling_test(types.SimpleNamespace(cpr=L["cpr"], contig=L["contig"], fin_start=L["start"], fin_end=L["end"],
                                                 region_id=f"L{i + 1:03d}"), rel_l) if rel_l else {}
        rc_ = collections.Counter(st_.values())
        rows.append(dict(locus_id=f"L{i + 1:03d}", cpr=L["cpr"], cpr_strain=top.cpr_strain, cpr_org=top.cpr_org,
                         cpr_species=sp[L["cpr"]], contig=L["contig"], start=L["start"], end=L["end"],
                         length=L["end"] - L["start"] + 1, regions=",".join(L["regions"]),
                         aligned_bp=int(rg.best_aligned_bp.sum()), id_best=float(rg.best_identity.max()),
                         id_min=float(rg.id_min.min()), n_host_genomes=len(hosts), n_host_species=len(set(orgs)),
                         n_host_genera=len({o.split()[0] for o in orgs}), host_species=";".join(sorted(set(orgs)))[:250],
                         best_host=top.best_host, best_host_org=top.best_host_org, best_host_strain=top.best_host_strain,
                         shared_span_bp=int(rg.shared_span_bp.max()) if rg.shared_span_bp.max() != "" else 0,
                         n_shared_prot=int(rg.n_shared_prot.max()) if rg.n_shared_prot.max() != "" else 0,
                         has_LSR=bool(rg.has_LSR.any()), has_SR=bool(rg.has_SR.any()), has_tyr=bool(rg.has_tyr.any()),
                         recombinases=" | ".join(x for x in rg.recombinases.unique() if x),
                         trna=";".join(x for x in rg.trna.unique() if x),
                         genes=" || ".join(x for x in rg.genes.unique() if x)[:3500],
                         keywords=",".join(sorted({k for x in rg.keywords for k in str(x).split(",") if k})),
                         flank_verdict=";".join(sorted(set(rg.flank_verdict))), n_relatives=len(rel_l),
                         rel_empty=rc_["empty"], rel_present=rc_["present"], rel_untestable=rc_["not testable"],
                         rel_empty_strains=",".join(gdf.loc[k, "strain"] for k, v in st_.items() if v == "empty"),
                         own_host_status=top.own_host_status))
    L = pd.DataFrame(rows)
    # 2. families: blastn of locus sequences, >= 80 % identity over >= 50 % of the shorter
    os.makedirs(f"{WK}/fam", exist_ok=True)
    fa = f"{WK}/fam/loci.fa"
    cache = {}
    with open(fa, "w") as o:
        for r in L.itertuples():
            if r.cpr not in cache:
                cache = {r.cpr: read_fa(f"{G}/{r.cpr}/genome.fna")}
            o.write(f">{r.locus_id}\n{cache[r.cpr][r.contig][r.start - 1:r.end]}\n")
    out = subprocess.run(f"{BIN}/blastn -task blastn -dust no -evalue 1e-10 -query {fa} -subject {fa} "
                         f"-outfmt '6 qseqid sseqid qstart qend pident length' -max_hsps 500", shell=True, capture_output=True,
                         text=True, executable="/bin/bash").stdout
    ln = dict(zip(L.locus_id, L.length))
    iv = collections.defaultdict(list)
    for l in out.splitlines():
        f = l.split("\t")
        if f[0] != f[1] and float(f[4]) >= 80:
            iv[(f[0], f[1])].append((min(int(f[2]), int(f[3])), max(int(f[2]), int(f[3]))))
    par = {x: x for x in L.locus_id}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for (a, b), v in iv.items():
        if union_len(v) >= 0.5 * min(ln[a], ln[b]):
            par[find(a)] = find(b)
    L["family"] = [find(x) for x in L.locus_id]
    fam_ids = {f: f"F{i + 1:02d}" for i, f in enumerate(sorted(set(L.family), key=lambda f: (-sum(L.family == f), f)))}
    L["family"] = L.family.map(fam_ids)
    # 3. sites: outer 3 kb flanks of the loci, same side hit >= 95 % over >= 1 kb within one species cluster
    fl = f"{WK}/fam/flanks.fa"
    with open(fl, "w") as o:
        cache = {}
        for r in L.itertuples():
            if r.cpr not in cache:
                cache = {r.cpr: read_fa(f"{G}/{r.cpr}/genome.fna")}
            sq = cache[r.cpr][r.contig]
            o.write(f">{r.locus_id}|L\n{sq[max(0, r.start - 3001):r.start - 1]}\n>{r.locus_id}|R\n{sq[r.end:r.end + 3000]}\n")
    out = subprocess.run(f"{BIN}/blastn -task blastn -evalue 1e-10 -query {fl} -subject {fl} "
                         f"-outfmt '6 qseqid sseqid pident length' -max_hsps 1", shell=True, capture_output=True, text=True,
                         executable="/bin/bash").stdout
    par2 = {x: x for x in L.locus_id}

    def find2(x):
        while par2[x] != x:
            par2[x] = par2[par2[x]]
            x = par2[x]
        return x
    spm = dict(zip(L.locus_id, L.cpr_species))
    for l in out.splitlines():
        f = l.split("\t")
        a, sa = f[0].split("|")
        b, sb = f[1].split("|")
        if a != b and sa == sb and float(f[2]) >= 95 and int(f[3]) >= 1000 and spm[a] == spm[b]:
            par2[find2(a)] = find2(b)
    L["site"] = [find2(x) for x in L.locus_id]
    L["event"] = [f"{f}/{spm[l]}/{find2(l)}" for f, l in zip(L.family, L.locus_id)]
    L.to_csv(f"{T}/loci.tsv", sep="\t", index=False)
    ev = L.groupby("event").agg(family=("family", "first"), species=("cpr_species", "first"), loci=("locus_id", ",".join),
                                strains=("cpr_strain", lambda x: ",".join(sorted(set(x)))), length=("length", "max"))
    ev.to_csv(f"{T}/events.tsv", sep="\t")
    print("loci", len(L), "families", L.family.nunique(), "site-level events", len(ev))
    print(L.groupby("family").agg(n=("locus_id", "size"), species=("cpr_species", "nunique"), strains=("cpr_strain", lambda x: ",".join(x))).to_string())


# ---------------------------------------------------------------- protein pairs: contexts
def locus_of_orf(i):
    """(acc, contig, start, end, strand) of an ORF id"""
    if i.startswith("ncbi|"):
        _, a, pid = i.split("|", 2)
        for g in gff_feats(a):
            if g["prot"] == pid:
                return a, g["contig"], g["start"], g["end"], g["strand"]
        return a, "", 0, 0, "+"
    a, c, co, st = i.split("|")
    s, e = co.split("-")
    return a, c, int(s), int(e), st


def context_line(i, flank=15000):
    a, c, s, e, st = locus_of_orf(i)
    trna = [f"{g['product']}({g['strand']}) {g['start']}-{g['end']} gap_to_ORF {max(0, g['start'] - e, s - g['end'])}"
            for g in gff_feats(a) if g["type"] == "tRNA" and g["contig"] == c and g["start"] <= e + 300 and g["end"] >= s - 300]
    prods = [g["product"] for g in gff_feats(a) if g["type"] == "CDS" and g["contig"] == c and g["end"] >= s - flank and
             g["start"] <= e + flank]
    key = {k: sum(bool(re.search(k, p, re.I)) for p in prods) for k in
           ("replication-relaxation", "type IV secretion|T4SS|conjugal|TraG", "methyltransferase", "ImmA|IrrE", "helix-turn-helix",
            "transposase", "integrase|recombinase", "phage|capsid|terminase")}
    return a, c, s, e, ";".join(trna), key, len(prods)


def cmd_context():
    p = pd.read_csv(f"{T}/protein_pairs_ge60.tsv", sep="\t")
    cprs, hosts = sorted(set(p["query"])), sorted(set(p["target"]))
    gdf = genomes_df().set_index("accession")
    rows = []
    for side, ids in (("cpr", cprs), ("host", hosts)):
        for i in ids:
            a, c, s, e, tr, key, n = context_line(i)
            rows.append(dict(side=side, id=i, acc=a, organism=gdf.loc[a, "organism"] if a in gdf.index else "", strain=gdf.loc[a, "strain"] if a in gdf.index else "",
                             contig=c, start=s, end=e, trna=tr, n_cds_15kb=n, **{k.split("|")[0]: v for k, v in key.items()}))
    pd.DataFrame(rows).to_csv(f"{T}/protein_pairs_context.tsv", sep="\t", index=False)
    print("contexts", len(rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    a = ap.parse_args()
    globals()["cmd_" + a.cmd.replace("-", "_")]()
