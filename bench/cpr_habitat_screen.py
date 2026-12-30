#!/usr/bin/env python
"""Habitat-wide CPR screen, summarize step (shuai 2026-11-21).

Turns the PAF files of scripts/run_cpr_habitat_screen_slurm.sh (all contigs of one assembly mapped against the CPR
contig set of the habitat group, minimap2 -cx asm20 -N 50) into one big table: blocks >= 1 kb and >= 85 % identity
between a CPR contig and a non-CPR (or unclassified) contig of the same habitat group, with serine-recombinase (LSR)
calls on both sides and the InDel status from the release VCFs.

usage: python bench/cpr_habitat_screen.py <run dir> [threads]
  run dir  /groups/banfield/projects/multienv/findel/cpr_habitat_screen/2026-11-21 (manifest.tsv, cpr_contigs.tsv, paf/)
  Works on whatever PAFs are finished (<paf>.done) and marks the report PARTIAL otherwise. Caches in <run dir>/work
  (lsr_cache.tsv, rrna_cache.tsv): a rerun only computes new regions / families.
Output in <run dir>: big_table.tsv, families.tsv, noncpr_candidates.tsv, summary_by_group.tsv, and the report
/home/shuaiw/Finddel/ladder/reports/cpr_habitat_screen_2026-11-21.md.
All coordinates 1-based closed (PAF starts are 0-based: +1 once at reading).

Rules are those of bench/cpr_host_screen.py and bench/cpr_host_screen_indel_status.py (copied, not imported).
"""
import collections
import concurrent.futures as cf
import csv
import glob
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile

import pysam
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix

csv.field_size_limit(1 << 30)
RELEASE = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-20"
RRNA_CM_SRC = "/groups/banfield/projects/multienv/findel/cpr_host_screen/2026-11-21/work/rrna.cm"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
CMSCAN = shutil.which("cmscan") or "/shared/software/bin/cmscan"
REPORT = "/home/shuaiw/Finddel/ladder/reports/cpr_habitat_screen_2026-11-21.md"

MAX_GAP = 2000
MIN_BLOCK = 1000
MIN_ID = 0.85
CPR_COVER = 0.5
MIN_FLANK = 5000
RELIABLE_LEN = 300000
RELIABLE_CIRC_LEN = 200000
END_DIST = 1500
FLANK = 2000
CPR_PHYLA = ("Patescibacteriota", "Patescibacteria")
LSR_RANK = {"in_block": 4, "flank_2kb": 3, "partial_in_block": 2, "partial_flank_2kb": 1, "none": 0}
IND_RANK = {"complete_indel": 3, "bnd_only": 2, "spanning_only": 1, "none": 0, "not_a_release_genome": -1}
CHUNK_BP = 8_000_000
CHUNK_N = 2000

BIG_COLS = ["group", "family", "cpr_sample", "cpr_environment", "cpr_contig", "cpr_length", "cpr_circular",
            "cpr_release_genome_id", "cpr_gtdb", "cpr_start", "cpr_end", "partner_sample", "partner_environment",
            "partner_contig", "partner_length", "partner_class", "partner_reliable", "partner_gtdb",
            "partner_release_genome_id", "partner_start", "partner_end", "strand", "block_len", "identity",
            "n_alignments", "same_sample", "same_environment", "partner_block_at_contig_end", "cpr_lsr",
            "cpr_lsr_genes", "partner_lsr", "partner_lsr_genes", "cpr_indel_status", "cpr_complete_records",
            "cpr_bnd_records", "partner_indel_status", "partner_complete_records", "rrna",
            "cpr_spanning_records", "partner_bnd_records", "partner_spanning_records", "partner_phylum"]


# ---------------------------------------------------------------- helpers
def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def rank_name(cls, prefix):
    for f in (cls or "").split(";"):
        if f.startswith(prefix):
            return f[len(prefix):]
    return ""


def phylum_of(cls):
    return rank_name(cls, "p__")


def lowest_named(cls):
    for p in ("s__", "g__", "f__", "o__", "c__", "p__", "d__"):
        n = rank_name(cls, p)
        if n:
            return p + n
    return ""


def union_len(ivs):
    tot, c0, c1 = 0, None, None
    for s, e in sorted(ivs):
        if c1 is None or s > c1 + 1:
            if c1 is not None:
                tot += c1 - c0 + 1
            c0, c1 = s, e
        else:
            c1 = max(c1, e)
    if c1 is not None:
        tot += c1 - c0 + 1
    return tot


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0) + 1)


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[b] = a


def counts(vals):
    return ";".join("%s:%d" % kv for kv in collections.Counter(vals).most_common())


# ---------------------------------------------------------------- PAF -> blocks
def read_paf(path, sample):
    """List of (q, qlen, qs, qe, strand, t, ts, te, matches, cols), 1-based closed; self alignments dropped."""
    out = []
    with open(path) as fh:
        for line in fh:
            f = line.split("\t", 11)
            if len(f) < 12:
                continue
            cols = int(f[10])
            if cols < 1000:
                continue
            if f[5] == sample + "|" + f[0]:
                continue
            out.append((f[0], int(f[1]), int(f[2]) + 1, int(f[3]), f[4], f[5], int(f[7]) + 1, int(f[8]), int(f[9]), cols))
    return out


def merge_blocks(alns):
    """Alignments of one (query, target, strand) closer than MAX_GAP on both sequences form one block.
    Sorted sweep over the query start: an alignment whose query gap to the next one already reaches MAX_GAP stays
    that far from every later one (the gap only grows), so it leaves the active list for good."""
    groups = collections.defaultdict(list)
    for a in alns:
        groups[(a[0], a[5], a[4])].append(a)
    blocks = []
    for (q, t, st), lst in groups.items():
        lst.sort(key=lambda a: a[2])
        n = len(lst)
        d = DSU(n)
        active = []
        for j in range(n):
            b = lst[j]
            keep = []
            for i in active:
                a = lst[i]
                if b[2] - a[3] - 1 >= MAX_GAP:       # query gap >= MAX_GAP for this and every later alignment
                    continue
                keep.append(i)
                gq = max(a[2], b[2]) - min(a[3], b[3]) - 1
                gt = max(a[6], b[6]) - min(a[7], b[7]) - 1
                if gq < MAX_GAP and gt < MAX_GAP:
                    d.union(i, j)
            keep.append(j)
            active = keep
        comp = collections.defaultdict(list)
        for i in range(n):
            comp[d.find(i)].append(lst[i])
        for c in comp.values():
            m = sum(x[8] for x in c)
            cols = sum(x[9] for x in c)
            blocks.append(dict(q=q, t=t, strand=st, qlen=c[0][1], qs=min(x[2] for x in c), qe=max(x[3] for x in c),
                               ts=min(x[6] for x in c), te=max(x[7] for x in c), ident=m / cols, n_aln=len(c)))
    for b in blocks:
        b["len"] = b["qe"] - b["qs"] + 1
    return blocks


# ---------------------------------------------------------------- LSR (rule of cpr_host_screen_indel_status.py)
def lsr_chunk(task):
    """task = (list of (rid, fasta, contig, a, b, s, e), hmm path). Returns {rid: (status, [genes])}."""
    regions, hmm = task
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR", "/tmp")) as wd:
        fa = wd + "/r.fa"
        handles, off, blk = {}, {}, {}
        with open(fa, "w") as fh:
            for rid, fasta, ctg, a, b, s, e in regions:
                if fasta not in handles:
                    handles[fasta] = pysam.FastaFile(fasta)
                fh.write(">%s\n%s\n" % (rid, handles[fasta].fetch(ctg, a - 1, b)))
                off[rid], blk[rid] = a, (s, e)
        subprocess.run(["pyrodigal", "-p", "meta", "-i", fa, "-a", wd + "/r.faa", "-f", "gff", "-o", wd + "/r.gff"],
                       check=True, capture_output=True)
        subprocess.run(["hmmsearch", "--cut_ga", "--cpu", "1", "--tblout", wd + "/t.tbl", "-o", os.devnull, hmm,
                        wd + "/r.faa"], check=True)
        dom = collections.defaultdict(set)
        for line in open(wd + "/t.tbl"):
            if line[0] != "#":
                f = line.split()
                dom[f[0]].add(f[2])
        best = {rid: ("none", []) for rid in off}
        for line in open(wd + "/r.gff"):
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            gid = f[0] + "_" + re.search(r"ID=([^;]+)", f[8]).group(1).split("_")[-1]
            d = dom.get(gid)
            if not d or not (d & {"Resolvase", "Recombinase"}):
                continue
            rid = f[0]
            gs, ge = int(f[3]) + off[rid] - 1, int(f[4]) + off[rid] - 1
            s, e = blk[rid]
            full = {"Resolvase", "Recombinase"} <= d
            inside = gs <= e and ge >= s
            st = ("in_block" if inside else "flank_2kb") if full else \
                ("partial_in_block" if inside else "partial_flank_2kb")
            cur, genes = best[rid]
            genes.append("%d-%d:%s:%daa:%s" % (gs, ge, f[6], (ge - gs + 1) // 3, "+".join(sorted(d))))
            best[rid] = (st if LSR_RANK[st] > LSR_RANK[cur] else cur, genes)
        return best


def run_lsr(regions, work, threads):
    """regions: {key: (fasta, contig, s, e, contig length)} -> {key: (status, genes string)}; cached in work."""
    os.makedirs(work, exist_ok=True)
    cache_path = work + "/lsr_cache.tsv"
    cache = {}
    if os.path.exists(cache_path):
        with open(cache_path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2:
                    cache[f[0]] = (f[1], f[2] if len(f) > 2 else "")
    todo = [k for k in regions if k not in cache]
    print("LSR regions: %d unique, %d cached, %d to compute" % (len(regions), len(regions) - len(todo), len(todo)),
          flush=True)
    if todo:
        hmm = work + "/lsr.hmm"
        if not os.path.exists(hmm):
            tmp = hmm + ".tmp"
            with open(tmp, "w") as fh:
                for m in ("Resolvase", "Recombinase", "Zn_ribbon_recom"):
                    fh.write(subprocess.run(["hmmfetch", PFAM, m], capture_output=True, text=True,
                                            check=True).stdout)
            os.replace(tmp, hmm)
        todo.sort(key=lambda k: -(regions[k][3] - regions[k][2]))
        chunks, cur, keys, curbp = [], [], [], 0
        for k in todo:
            fasta, ctg, s, e, clen = regions[k]
            a, b = max(1, s - FLANK), min(clen, e + FLANK)
            cur.append(("r%d" % len(cur), fasta, ctg, a, b, s, e))
            keys.append(k)
            curbp += b - a + 1
            if curbp >= CHUNK_BP or len(cur) >= CHUNK_N:
                chunks.append((cur, keys))
                cur, keys, curbp = [], [], 0
        if cur:
            chunks.append((cur, keys))
        done_n = 0
        with cf.ProcessPoolExecutor(max_workers=threads) as ex, open(cache_path, "a") as out:
            futs = {ex.submit(lsr_chunk, (c, hmm)): (c, ks) for c, ks in chunks}
            for fut in cf.as_completed(futs):
                res = fut.result()
                c, ks = futs[fut]
                for (rid, *_), k in zip(c, ks):
                    st, genes = res[rid]
                    cache[k] = (st, ";".join(genes))
                    out.write("%s\t%s\t%s\n" % (k, st, cache[k][1]))
                out.flush()
                done_n += 1
                print("  LSR chunk %d / %d" % (done_n, len(chunks)), flush=True)
    return cache


# ---------------------------------------------------------------- InDel status (from the indel_status script)
def load_vcf(path):
    recs = []
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.split("\t")
        info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
        pos = int(f[1])
        recs.append((pos, int(info.get("END", pos)), strip_id_prefix(f[2]), info.get("SVTYPE", ""),
                     info.get("AF", ""), info.get("SUPPORT", "")))
    return recs


def indel_status(recs, s, e):
    comp, bnd, span = [], [], []
    for pos, end, rid, typ, af, sup in recs:
        lab = "%s:%d-%d:AF%s:n%s" % (rid, pos, end, af, sup)
        if typ == "BND":
            if s <= pos <= e or min(abs(pos - s), abs(pos - e)) <= 500:
                bnd.append(lab)
        elif pos < s - 2000 and end > e + 2000:
            span.append(lab)
        elif pos <= e and end >= s:
            comp.append(lab)
    st = "complete_indel" if comp else "bnd_only" if bnd else "spanning_only" if span else "none"
    return st, ";".join(comp), ";".join(bnd), ";".join(span)


# ---------------------------------------------------------------- rRNA (cache format of cpr_host_screen.py)
def run_rrna(fam_reps, work, threads):
    """fam_reps: {family: seq} -> {family: 'model1,model2'}; cache work/rrna_cache.tsv (md5 of the sequence)."""
    os.makedirs(work, exist_ok=True)
    if not os.path.exists(CMSCAN):
        return {f: "NA" for f in fam_reps}
    for p in glob.glob(RRNA_CM_SRC + "*"):
        dst = os.path.join(work, os.path.basename(p))
        if not os.path.exists(dst):
            shutil.copy(p, dst)
    cache_path = work + "/rrna_cache.tsv"
    cache = {}
    if os.path.exists(cache_path):
        with open(cache_path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                cache[f[0]] = f[1] if len(f) > 1 else ""
    key = {f: hashlib.md5(seq.encode()).hexdigest() for f, seq in fam_reps.items()}
    todo = {key[f]: fam_reps[f] for f in fam_reps if key[f] not in cache}
    print("rRNA: %d family representatives, %d to scan" % (len(fam_reps), len(todo)), flush=True)
    if todo:
        items = list(todo.items())
        procs, tbls = [], []
        n = max(1, min(threads, len(items)))
        for c in range(n):
            fa = "%s/family_reps.hab.%d.fa" % (work, c)
            with open(fa, "w") as fh:
                for k, seq in items[c::n]:
                    fh.write(">%s\n%s\n" % (k, seq))
            tbl = "%s/family_reps.hab.%d.rrna.tbl" % (work, c)
            procs.append(subprocess.Popen([CMSCAN, "--rfam", "--cut_ga", "--nohmmonly", "--cpu", "1", "--tblout", tbl,
                                           "--fmt", "2", work + "/rrna.cm", fa], stdout=subprocess.DEVNULL))
            tbls.append(tbl)
        for pr in procs:
            if pr.wait() != 0:
                raise RuntimeError("cmscan failed")
        found = collections.defaultdict(set)
        for tbl in tbls:
            for line in open(tbl):
                if not line.startswith("#"):
                    f = line.split()
                    found[f[3]].add(f[1])
        with open(cache_path, "a") as fh:
            for k in todo:
                cache[k] = ",".join(sorted(found.get(k, ())))
                fh.write("%s\t%s\n" % (k, cache[k]))
    return {f: cache[key[f]] for f in fam_reps}


# ---------------------------------------------------------------- main
def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    R = sys.argv[1].rstrip("/")
    threads = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    work = R + "/work"
    os.makedirs(work, exist_ok=True)

    manifest = read_tsv(R + "/manifest.tsv")
    cpr_rows = read_tsv(R + "/cpr_contigs.tsv")
    cpr_by_name = {r["name_in_index"]: r for r in cpr_rows}
    cpr_set = {(r["sample"], r["contig"]) for r in cpr_rows}
    # a sample can have two assemblies in the manifest (soil_1 / soil_2: the curated file and the run2 assembly), so
    # the assembly of a contig is found by its name in the .fai, not by the sample alone
    asm_by_sample = collections.defaultdict(list)
    for m in manifest:
        if m["assembly"] not in asm_by_sample[m["sample"]]:
            asm_by_sample[m["sample"]].append(m["assembly"])
    _fai = {}

    def asm_of(sample, contig):
        c = asm_by_sample[sample]
        if len(c) == 1:
            return c[0]
        for x in c:
            if x not in _fai:
                _fai[x] = {l.split("\t")[0] for l in open(x + ".fai")}
            if contig in _fai[x]:
                return x
        raise KeyError("contig %s of sample %s is in none of its assemblies" % (contig, sample))
    genomes = read_tsv(RELEASE + "/genomes.tsv")
    rel_by_sc = {(g["sample"], g["contig"]): g for g in genomes}
    rel_by_id = {g["genome_id"]: g for g in genomes}

    tasks = [m for m in manifest if m["map"] == "yes"]
    done, pending = [], []
    for m in tasks:
        p = "%s/paf/%03d.%s.paf" % (R, int(m["idx"]), m["sample"])
        (done if os.path.exists(p + ".done") and os.path.exists(p) else pending).append((m, p))
    n_done, n_tasks = len(done), len(tasks)
    print("PAF files done: %d / %d mapping tasks" % (n_done, n_tasks), flush=True)

    # ---- per assembly: classes and blocks
    rows = []                      # one dict per kept block
    class_counts = collections.Counter()
    gtdb_nomatch = []
    for m, p in done:
        sample = m["sample"]
        alns = read_paf(p, sample)
        table = {}
        tabs = [t for t in m["gtdb_tables"].split(",") if t]
        for t in tabs:
            for r in read_tsv(t):
                table.setdefault(r["user_genome"], r["classification"])
        by_q = collections.defaultdict(list)
        qlen_of = {}
        for a in alns:
            qlen_of[a[0]] = a[1]
            if a[8] / a[9] >= MIN_ID and a[5] in cpr_by_name:
                by_q[a[0]].append(a)
        if tabs and qlen_of and not any(c in table for c in qlen_of):
            gtdb_nomatch.append((m["idx"], sample))
        meta = {}
        for q, qlen in qlen_of.items():
            lst = by_q.get(q, ())
            union = union_len([(a[2], a[3]) for a in lst]) if lst else 0
            gt = table.get(q)
            ph = phylum_of(gt)
            rel = rel_by_sc.get((sample, q))
            rel_ph = rel["tax_phylum"] if rel else ""
            circ = q.endswith("_C")
            if (sample, q) in cpr_set or ph in CPR_PHYLA or rel_ph in CPR_PHYLA or union / qlen >= CPR_COVER:
                cls = "cpr"
            elif qlen - union < MIN_FLANK:
                cls = "no_flank"
            elif rel_ph or ph:
                cls = "non_cpr"
            else:
                cls = "unclassified"
            reliable = cls == "non_cpr" and (qlen >= RELIABLE_LEN or (circ and qlen >= RELIABLE_CIRC_LEN))
            gfull = rel["taxonomy"] if rel is not None and rel["taxonomy"] else (gt or "")
            meta[q] = (cls, reliable, qlen, gfull, rel)
            class_counts[(m["group"], cls, reliable)] += 1
        alns = [a for a in alns if meta[a[0]][0] != "cpr"]
        for b in merge_blocks(alns):
            if b["len"] < MIN_BLOCK or b["ident"] < MIN_ID:
                continue
            cls, reliable, qlen, gfull, rel = meta[b["q"]]
            c = cpr_by_name[b["t"]]
            rows.append(dict(
                group=m["group"], cpr_sample=c["sample"], cpr_environment=c["environment"], cpr_contig=c["contig"],
                cpr_length=int(c["length"]), cpr_circular=c["circular"], cpr_release_genome_id=c["release_genome_id"],
                cpr_gtdb=c["gtdb"], cpr_start=b["ts"], cpr_end=b["te"], partner_sample=sample,
                partner_environment=m["environment"], partner_contig=b["q"], partner_length=qlen,
                partner_class=cls, partner_reliable="yes" if reliable else "no", partner_gtdb=gfull,
                partner_release_genome_id=rel["genome_id"] if rel else "", partner_start=b["qs"],
                partner_end=b["qe"], strand=b["strand"], block_len=b["len"], identity=round(b["ident"], 4),
                n_alignments=b["n_aln"], same_sample="yes" if c["sample"] == sample else "no",
                same_environment="yes" if c["environment"] == m["environment"] else "no",
                partner_block_at_contig_end="yes" if (b["qs"] <= END_DIST or b["qe"] >= qlen - END_DIST) else "no",
                partner_phylum=phylum_of(gfull)))
        print("  %03d %s: %d non-cpr alignments, %d contigs, %d rows so far" % (int(m["idx"]), sample, len(alns),
                                                                             len(meta), len(rows)), flush=True)
        del alns

    # ---- LSR on both sides
    regions = {}
    for r in rows:
        for side in ("cpr", "partner"):
            k = "%s|%s:%d-%d" % (r[side + "_sample"], r[side + "_contig"], r[side + "_start"], r[side + "_end"])
            r[side + "_key"] = k
            if k not in regions:
                regions[k] = (asm_of(r[side + "_sample"], r[side + "_contig"]), r[side + "_contig"], r[side + "_start"],
                              r[side + "_end"], r[side + "_length"])
    lsr = run_lsr(regions, work, threads)
    for r in rows:
        for side in ("cpr", "partner"):
            r[side + "_lsr"], r[side + "_lsr_genes"] = lsr[r[side + "_key"]]

    # ---- InDel status
    vcfs = {}

    def status_of(gid, s, e):
        if not gid:
            return ("not_a_release_genome", "", "", "")
        if gid not in vcfs:
            vcfs[gid] = load_vcf(RELEASE + "/" + rel_by_id[gid]["vcf"])
        return indel_status(vcfs[gid], s, e)

    for r in rows:
        (r["cpr_indel_status"], r["cpr_complete_records"], r["cpr_bnd_records"],
         r["cpr_spanning_records"]) = status_of(r["cpr_release_genome_id"], r["cpr_start"], r["cpr_end"])
        (r["partner_indel_status"], r["partner_complete_records"], r["partner_bnd_records"],
         r["partner_spanning_records"]) = status_of(r["partner_release_genome_id"], r["partner_start"],
                                                    r["partner_end"])

    # ---- families per group: sorted interval sweeps on the CPR contig and on the partner contig
    by_group = collections.defaultdict(list)
    for r in rows:
        by_group[r["group"]].append(r)
    fam_members = {}
    for g, grows in by_group.items():
        n = len(grows)
        dsu = DSU(n)
        for side in ("cpr", "partner"):
            per = collections.defaultdict(list)
            for k, r in enumerate(grows):
                per[(r[side + "_sample"], r[side + "_contig"])].append((r[side + "_start"], r[side + "_end"], k))
            for lst in per.values():
                lst.sort()
                for x in range(len(lst)):
                    s0, e0, k0 = lst[x]
                    for y in range(x + 1, len(lst)):
                        s1, e1, k1 = lst[y]
                        if s1 > e0:
                            break
                        if dsu.find(k0) != dsu.find(k1) and \
                                overlap(s0, e0, s1, e1) >= 0.5 * min(e0 - s0 + 1, e1 - s1 + 1):
                            dsu.union(k0, k1)
        comps = collections.defaultdict(list)
        for k in range(n):
            comps[dsu.find(k)].append(grows[k])
        ordered = sorted(comps.values(), key=lambda rs: -max(r["identity"] * r["block_len"] for r in rs))
        for j, rs in enumerate(ordered, 1):
            fid = "%s_H%04d" % (g, j)
            fam_members[fid] = rs
            for r in rs:
                r["family"] = fid

    # ---- rRNA on the CPR side of the best block of each family
    fas, fam_reps = {}, {}
    for fid, rs in fam_members.items():
        rep = max(rs, key=lambda r: r["identity"] * r["block_len"])
        smp = asm_of(rep["cpr_sample"], rep["cpr_contig"])
        if smp not in fas:
            fas[smp] = pysam.FastaFile(smp)
        fam_reps[fid] = fas[smp].fetch(rep["cpr_contig"], rep["cpr_start"] - 1, rep["cpr_end"])
    rrna = run_rrna(fam_reps, work, threads) if fam_reps else {}
    for fid, rs in fam_members.items():
        for r in rs:
            r["rrna"] = rrna.get(fid, "")

    # ---- big_table.tsv
    rows.sort(key=lambda r: (r["group"], r["family"], -r["identity"] * r["block_len"]))
    with open(R + "/big_table.tsv", "w") as fh:
        fh.write("\t".join(BIG_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in BIG_COLS) + "\n")

    # ---- families.tsv
    fam_out = []
    for fid, rs in fam_members.items():
        nonc = [r for r in rs if r["partner_class"] == "non_cpr"]
        cand = [r for r in nonc if r["partner_block_at_contig_end"] == "no"]
        fam_out.append(dict(
            group=rs[0]["group"], family=fid, n_blocks=len(rs),
            n_cpr_contigs=len({(r["cpr_sample"], r["cpr_contig"]) for r in rs}),
            cpr_classes=counts(rank_name(r["cpr_gtdb"], "c__") or "NA" for r in rs),
            partner_classes=counts(r["partner_class"] for r in rs),
            partner_phyla=counts(r["partner_phylum"] or "NA" for r in rs),
            partner_genera=counts(rank_name(r["partner_gtdb"], "g__") or lowest_named(r["partner_gtdb"]) or "NA"
                                  for r in rs),
            max_identity=max(r["identity"] for r in rs), max_len=max(r["block_len"] for r in rs),
            cpr_lsr=max((r["cpr_lsr"] for r in rs), key=lambda s: LSR_RANK[s]),
            partner_lsr=max((r["partner_lsr"] for r in rs), key=lambda s: LSR_RANK[s]),
            best_cpr_indel_status=max((r["cpr_indel_status"] for r in rs), key=lambda s: IND_RANK[s]),
            best_partner_indel_status=max((r["partner_indel_status"] for r in rs), key=lambda s: IND_RANK[s]),
            n_same_sample=sum(1 for r in rs if r["same_sample"] == "yes"),
            n_reliable_noncpr_contigs=len({(r["partner_sample"], r["partner_contig"]) for r in nonc
                                           if r["partner_reliable"] == "yes"}),
            n_noncpr_blocks=len(nonc), n_noncpr_blocks_not_at_end=len(cand),
            all_at_contig_end="yes" if all(r["partner_block_at_contig_end"] == "yes" for r in rs) else "no",
            rrna=",".join(sorted({r["rrna"] for r in rs if r["rrna"]})),
            cand_max_identity=max((r["identity"] for r in cand), default=0),
            cand_max_len=max((r["block_len"] for r in cand), default=0),
            cand_score=max((r["identity"] * min(r["block_len"], 20000) for r in cand), default=0),
            cpr_genomes=";".join(sorted({r["cpr_release_genome_id"] or r["cpr_sample"] + "|" + r["cpr_contig"]
                                         for r in rs})[:5])))
    fcols = ["group", "family", "n_blocks", "n_cpr_contigs", "cpr_classes", "partner_classes", "partner_phyla",
             "partner_genera", "max_identity", "max_len", "cpr_lsr", "partner_lsr", "best_cpr_indel_status",
             "best_partner_indel_status", "n_same_sample", "n_reliable_noncpr_contigs", "all_at_contig_end", "rrna",
             "n_noncpr_blocks", "n_noncpr_blocks_not_at_end", "cand_max_identity", "cand_max_len", "cpr_genomes"]
    fam_out.sort(key=lambda f: (f["group"], f["family"]))
    with open(R + "/families.tsv", "w") as fh:
        fh.write("\t".join(fcols) + "\n")
        for f in fam_out:
            fh.write("\t".join(str(f[c]) for c in fcols) + "\n")
    cands = [f for f in fam_out if f["n_noncpr_blocks_not_at_end"] > 0 and not f["rrna"]]
    cands.sort(key=lambda f: -f["cand_score"])
    ccols = fcols + ["cand_score"]
    with open(R + "/noncpr_candidates.tsv", "w") as fh:
        fh.write("\t".join(ccols) + "\n")
        for f in cands:
            fh.write("\t".join(str(round(f[c], 2) if c == "cand_score" else f[c]) for c in ccols) + "\n")

    # ---- summary_by_group.tsv
    summ = []
    for g in dict.fromkeys(m["group"] for m in manifest):
        ms = [m for m in manifest if m["group"] == g]
        cl = collections.Counter(r["partner_class"] for r in by_group.get(g, ()))
        gf = [f for f in fam_out if f["group"] == g]
        summ.append(dict(group=g, assemblies_total=len(ms), mapping_tasks=sum(1 for m in ms if m["map"] == "yes"),
                         assemblies_mapped=sum(1 for m, _ in done if m["group"] == g),
                         cpr_contigs=sum(1 for r in cpr_rows if r["group"] == g),
                         blocks_non_cpr=cl["non_cpr"], blocks_unclassified=cl["unclassified"],
                         blocks_no_flank=cl["no_flank"], families=len(gf),
                         families_with_cpr_lsr=sum(1 for f in gf if f["cpr_lsr"] != "none"),
                         families_with_partner_lsr=sum(1 for f in gf if f["partner_lsr"] != "none"),
                         families_with_lsr_both_sides=sum(1 for f in gf if f["cpr_lsr"] != "none"
                                                          and f["partner_lsr"] != "none"),
                         noncpr_candidates=sum(1 for f in cands if f["group"] == g)))
    scols = list(summ[0].keys())
    with open(R + "/summary_by_group.tsv", "w") as fh:
        fh.write("\t".join(scols) + "\n")
        for s in summ:
            fh.write("\t".join(str(s[c]) for c in scols) + "\n")

    write_report(R, n_done, n_tasks, pending, gtdb_nomatch, class_counts, rows, fam_out, cands, summ, manifest)
    print("blocks %d, families %d, candidates %d" % (len(rows), len(fam_out), len(cands)))


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def write_report(R, n_done, n_tasks, pending, gtdb_nomatch, class_counts, rows, fams, cands, summ, manifest):
    L = ["# CPR habitat screen: blocks shared between CPR contigs and all other contigs of the same habitat group", ""]
    if n_done < n_tasks:
        L.append("**PARTIAL: %d of %d mapping tasks done at generation time.** Numbers cover only those assemblies; "
                 "rerun `python bench/cpr_habitat_screen.py %s` when the mapping finishes." % (n_done, n_tasks, R))
    else:
        L.append("Complete: %d of %d mapping tasks done." % (n_done, n_tasks))
    L += ["", "Run dir: %s. Tables: big_table.tsv, families.tsv, noncpr_candidates.tsv, summary_by_group.tsv. "
              "Generated by /home/shuaiw/Finddel/bench/cpr_habitat_screen.py (mapping: "
              "scripts/run_cpr_habitat_screen_slurm.sh, prepare: bench/cpr_habitat_screen_prepare.py). All "
              "coordinates 1-based closed." % R, ""]
    L += ["## Method and limits", "",
          "- Target = the CPR contig set of a habitat group (every contig GTDB-Tk places in Patescibacteriota, circular "
          "or linear, plus the CPR genomes of release complete_indels_2026-11-20); query = ALL contigs of each assembly "
          "of the group; minimap2 -cx asm20 -N 50, alignments >= 1 kb kept. Alignments of one (query contig, CPR "
          "contig, strand) less than 2 kb apart on both sequences are merged into a block (identity = sum matches / "
          "sum columns); blocks >= 1 kb and >= 85 % are kept. The query contig that is the same contig of the same "
          "sample as the target is skipped.",
          "- Partner (query) contig class, in order: cpr (in the CPR set of its own sample, GTDB phylum Patescibacteriota "
          "/ Patescibacteria, release taxonomy CPR, or its alignments to CPR contigs at >= 85 % cover >= 50 % of it): "
          "counted and dropped; no_flank (length minus that union < 5 kb); non_cpr (another GTDB phylum, or the release "
          "taxonomy of a complete non-CPR genome); unclassified. reliable = non_cpr and (>= 300 kb, or `_C` and >= 200 "
          "kb). Every class except cpr is in the table.",
          "- A block within 1.5 kb of a partner contig end is flagged (partner_block_at_contig_end): three false "
          "candidates of the earlier screen were exactly this. A group can merge several environments "
          "(same_environment tells).",
          "- LSR: block +- 2 kb is cut from both contigs, pyrodigal -p meta, Pfam 36 Resolvase / Recombinase / "
          "Zn_ribbon_recom with --cut_ga; LSR = one gene with Resolvase AND Recombinase; categories in_block > "
          "flank_2kb > partial_in_block > partial_flank_2kb > none. A recombinase farther than 2 kb is not seen.",
          "- InDel status only for CPR contigs / partner contigs that are complete genomes of the release (VCF of the "
          "release; complete_indel > bnd_only > spanning_only > none); other contigs are `not_a_release_genome` "
          "(not 'no InDel').",
          "- Families: blocks of one habitat group whose intervals overlap >= 50 % of the shorter on the same CPR "
          "contig, or on the same partner contig, transitively; id = <group>_H<nnnn> ordered by max identity x length. "
          "rRNA: Infernal cmscan (Rfam rRNA, GA cutoff) on the CPR-side sequence of the best block of a family; "
          "family-level flag, not a removal. Candidates = families with a non_cpr block not at a partner contig end and "
          "no rRNA flag, sorted by max identity x min(length, 20 kb) over those blocks.",
          "- Limits: the asm20 floor is about 80-85 % identity, so divergent homologs are not seen. Per-contig GTDB "
          "needs marker genes, so short contigs are unclassified, and some assemblies have no table (below). A CPR "
          "query contig whose primary alignment is to itself hides its small hits to other CPR contigs (irrelevant "
          "for non-CPR partners). Blocks are not read-verified; a block at a partner contig end is suspect. "
          "A shared block shows gene flow, not by itself a host.", ""]
    L += ["## Counts", "", "Mapping tasks done: %d / %d." % (n_done, n_tasks), ""]
    L.append("Mapping tasks not done yet: %s." % (", ".join("%03d %s" % (int(m["idx"]), m["sample"])
                                                          for m, _ in pending) or "none"))
    L.append("")
    nb = collections.Counter(r["partner_class"] for r in rows)
    L.append("Blocks in the table: %d (%s). Families: %d; with an LSR on the CPR side: %d; on the partner side: %d; "
             "both: %d; non_cpr candidates (not at a contig end, no rRNA): %d." % (
                 len(rows), ", ".join("%s %d" % kv for kv in sorted(nb.items())), len(fams),
                 sum(1 for f in fams if f["cpr_lsr"] != "none"), sum(1 for f in fams if f["partner_lsr"] != "none"),
                 sum(1 for f in fams if f["cpr_lsr"] != "none" and f["partner_lsr"] != "none"), len(cands)))
    L.append("")
    L.append(md_table(list(summ[0].keys()), [list(s.values()) for s in summ]))
    L.append("")
    tot = collections.Counter()
    for (g, c, rel), v in class_counts.items():
        tot[(c, rel)] += v
    L.append("Query contigs with at least one alignment >= 1 kb (any identity), by class: " + ", ".join(
        "%s%s %d" % (c, " reliable" if rel else "", v) for (c, rel), v in sorted(tot.items())) + ".")
    L.append("")
    nogt = [(int(m["idx"]), m["sample"]) for m in manifest if m["map"] == "yes" and not m["gtdb_tables"]]
    L.append("Mapped assemblies with no GTDB table in the manifest (partner contigs there are unclassified unless a "
             "release genome): %s." % (", ".join("%03d %s" % x for x in nogt) or "none"))
    L.append("")
    L.append("Done assemblies with a table but none of their aligned contigs in it: %s." % (
        ", ".join("%03d %s" % (int(i), s) for i, s in gtdb_nomatch) or "none"))
    L.append("")
    L.append("## Non-CPR candidate families (first 100 of %d, full list in noncpr_candidates.tsv)" % len(cands))
    L.append("")
    L.append(md_table(["family", "blocks", "CPR contigs", "partner classes", "partner phylum / genus (top)", "max id",
                       "max bp", "CPR LSR", "partner LSR", "CPR indel", "partner indel", "same-sample",
                       "reliable contigs"],
                      [(f["family"], f["n_blocks"], f["n_cpr_contigs"], f["partner_classes"],
                        f["partner_phyla"].split(";")[0] + " / " + f["partner_genera"].split(";")[0],
                        f["max_identity"], f["max_len"], f["cpr_lsr"], f["partner_lsr"], f["best_cpr_indel_status"],
                        f["best_partner_indel_status"], f["n_same_sample"], f["n_reliable_noncpr_contigs"])
                       for f in cands[:100]]))
    L.append("")
    os.makedirs(os.path.dirname(REPORT), exist_ok=True)
    with open(REPORT, "w") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
