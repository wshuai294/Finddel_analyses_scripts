#!/usr/bin/env python
"""Relate Corkscrew genes to the indels of a Finddel release.

Corkscrew proteins (tandem 15 aa repeats, often fused to an HNH / GIY-YIG nuclease) are detected by a colleague's
script (corkscrew/sp-workbench/corkscrew/scripts/search/scan_proteins_corkscrew.py, run unmodified). This script
prepares its input proteins from a release and relates its hits to the release records.

  proteins REL WORK   pyrodigal (meta) genes of every release genome, plus the genes of every inserted sequence
                      (INS and the inserted side of a REP) called in its 5 kb context -> WORK/chunks/
  merge WORK n        the n chunks -> WORK/proteins_all.faa, WORK/genes.tsv
  relate REL WORK SHARE
                      WORK/corkscrew_out/corkscrew_hits.tsv x release records (>= 500 bp) and the small (50 to 499 bp)
                      complete VCF records -> tables and allele sequences in SHARE

All coordinates are 1-based closed intervals. Coordinates of inserted-source genes are relative to the insertion:
position 1 = the first inserted base (a gene starting in the left flank has start <= 0). A gap between a gene and a
record is the number of bases between them, taken the shorter way around the circular genome. Genes are called on the
linearized contig, so a gene across the origin of a circle is split or cut.

usage (env finddel):
  python share_corkscrew_indels.py proteins REL WORK [--threads N] [--chunk i/n] [--genomes id1,id2,...]
  python share_corkscrew_indels.py merge WORK n
  python share_corkscrew_indels.py relate REL WORK SHARE [--flank 5000]
"""
import argparse
import bisect
import collections
import csv
import math
import os
import re
import shutil
import sys
import threading
import time
from multiprocessing.pool import ThreadPool

import pyrodigal
import pysam

CONTEXT_FLANK = 5000          # flank of an inserted sequence for gene calling (as in release_ie_context.py)
MAX_RECORD_BP = 100000        # release records and their removed intervals are shorter than this
SMALL_MIN, SMALL_MAX = 50, 500
REL_CLASSES = ("inside_deleted", "inside_inserted", "indel_inside_gene", "crosses_boundary", "flank")
PRIORITY = {"inside_deleted": 0, "inside_inserted": 0, "indel_inside_gene": 1, "crosses_boundary": 2, "flank": 3}
OVERLAPPING = ("inside_deleted", "inside_inserted", "indel_inside_gene", "crosses_boundary")
GENE_COLS = ["protein_id", "source", "genome_id", "contig", "start", "end", "strand", "partial", "aa_len",
             "record_uid", "inserted_bp", "ins_class"]
MOB_COLS = ["class_in_element", "tRNA", "tRNA_junction_class", "cluster", "is_representative", "cluster_records"]
MOBILITY = "indel_mobility_gene_2026-12-22_sides/records.tsv"

csv.field_size_limit(sys.maxsize)


def read_tsv(fn):
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def write_tsv(fn, rows, cols):
    with open(fn + ".tmp", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    os.replace(fn + ".tmp", fn)


def read_fasta(fn):
    seqs, name = {}, None
    with open(fn) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip()
                seqs[name] = []
            else:
                seqs[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


# ---------------------------------------------------------------------------------------------------- proteins

def split_chunks(genomes, n):
    """greedy split by total bp: largest genome first, into the lightest chunk (ties: lowest index)"""
    chunks, load = [[] for _ in range(n)], [0] * n
    for g in sorted(genomes, key=lambda g: (-int(g["genome_length"]), g["genome_id"])):
        i = load.index(min(load))
        chunks[i].append(g)
        load[i] += int(g["genome_length"])
    return chunks


def gene_row(pid, source, g, start, end, gene, prot, **extra):
    row = dict(protein_id=pid, source=source, genome_id=g["genome_id"], contig=g["contig"], start=start, end=end,
               strand="+" if gene.strand == 1 else "-", partial=int(gene.partial_begin) + int(gene.partial_end),
               aa_len=len(prot), record_uid="", inserted_bp="", ins_class="")
    row.update(extra)
    return row


def context_genes(finder, g, r, inserted, genome):
    """genes of left flank + inserted + right flank that overlap the insertion, in insertion-relative coordinates"""
    pos = int(r["vcf_pos"])
    rs = pos if r["type"] == "INS" else int(r["end"])
    left = genome[max(0, pos - CONTEXT_FLANK):pos]
    right = genome[rs:rs + CONTEXT_FLANK]
    full = left + inserted + right
    a, n = len(left), len(inserted)
    out = []
    for k, gene in enumerate(finder.find_genes(full.encode()), 1):
        s, e = gene.begin - a, gene.end - a                  # 1 = first inserted base
        overlap = min(e, n) - max(s, 1) + 1
        if overlap < 1:
            continue
        if overlap / (e - s + 1) >= 0.5:
            cl = "in_element"
        elif s <= 1 and e >= n:
            cl = "spans_insert"
        else:
            cl = "cross_left" if s < 1 else "cross_right"
        prot = gene.translate().rstrip("*")
        pid = f"INS_{g['genome_id']}_{r['record_id']}_g{k:03d}"
        out.append((gene_row(pid, "inserted", g, s, e, gene, prot, record_uid=r["record_uid"], inserted_bp=n,
                             ins_class=cl), prot))
    return out


def cmd_proteins(args):
    t0 = time.time()
    genomes = read_tsv(f"{args.rel}/genomes.tsv")
    if args.genomes:
        want = set(args.genomes.split(","))
        genomes = [g for g in genomes if g["genome_id"] in want]
        missing = want - {g["genome_id"] for g in genomes}
        if missing:
            sys.exit(f"genome ids not in the release: {sorted(missing)}")
    i, n = (int(x) for x in args.chunk.split("/"))
    if not 1 <= i <= n:
        sys.exit(f"bad --chunk {args.chunk}")
    chunk = split_chunks(genomes, n)[i - 1]
    ids = {g["genome_id"] for g in chunk}
    seqs = read_fasta(f"{args.rel}/complete_indels_ge500bp.fna")
    records = collections.defaultdict(list)
    n_no_seq = 0
    for r in read_tsv(f"{args.rel}/complete_indels_ge500bp.tsv"):
        if r["genome_id"] not in ids or r["type"] not in ("INS", "REP"):
            continue
        s = seqs.get(r["record_uid"] + ("|inserted" if r["type"] == "REP" else ""), "")
        if s:
            records[r["genome_id"]].append((r, s))
        else:
            n_no_seq += 1
    del seqs

    outdir = f"{args.work}/chunks"
    os.makedirs(outdir, exist_ok=True)
    done = f"{outdir}/chunk_{i}.done"
    if os.path.exists(done):
        os.remove(done)
    finder = pyrodigal.GeneFinder(meta=True)
    local = threading.local()

    def work(g):
        if not hasattr(local, "fa"):
            local.fa = {}
        fa = local.fa.get(g["genome_fasta"])
        if fa is None:
            fa = local.fa[g["genome_fasta"]] = pysam.FastaFile(g["genome_fasta"])
        genome = fa.fetch(g["contig"]).upper()
        fa.close()
        del local.fa[g["genome_fasta"]]
        t = time.time()
        found = finder.find_genes(genome.encode())
        seconds = time.time() - t
        out = []
        for k, gene in enumerate(found, 1):
            prot = gene.translate().rstrip("*")
            out.append((gene_row(f"{g['genome_id']}_g{k:05d}", "genome", g, gene.begin, gene.end, gene, prot), prot))
        n_genome = len(out)
        for r, s in records.get(g["genome_id"], []):
            out.extend(context_genes(finder, g, r, s, genome))
        return out, len(genome), seconds, n_genome

    faa, tsv = f"{outdir}/proteins_{i}.faa", f"{outdir}/genes_{i}.tsv"
    bp = n_genome = n_inserted = 0
    call_seconds = 0.0
    with open(faa + ".tmp", "w") as ff, open(tsv + ".tmp", "w") as ft, ThreadPool(args.threads) as pool:
        ft.write("\t".join(GENE_COLS) + "\n")
        for out, length, seconds, ng in pool.imap(work, chunk):
            bp += length
            call_seconds += seconds
            n_genome += ng
            n_inserted += len(out) - ng
            for row, prot in out:
                extra = f" record={row['record_uid']} ins_class={row['ins_class']}" if row["source"] == "inserted" else ""
                ff.write(f">{row['protein_id']} source={row['source']} genome={row['genome_id']} "
                         f"contig={row['contig']} start={row['start']} end={row['end']} strand={row['strand']} "
                         f"partial={row['partial']}{extra}\n{prot}\n")
                ft.write("\t".join(str(row[c]) for c in GENE_COLS) + "\n")
    os.replace(faa + ".tmp", faa)
    os.replace(tsv + ".tmp", tsv)
    with open(done + ".tmp", "w") as fh:
        fh.write(f"{i}/{n}\n")
    os.replace(done + ".tmp", done)
    n_contexts = sum(len(v) for v in records.values())
    rate = bp / 1e6 / call_seconds if call_seconds else 0.0
    print(f"chunk {i}/{n}: genomes {len(chunk)}, total bp {bp}, genome genes {n_genome}, inserted genes {n_inserted}, "
          f"contexts {n_contexts} (records without an inserted sequence: {n_no_seq}), seconds {time.time() - t0:.1f}, "
          f"genome gene calling {rate:.3f} Mb/s per thread ({args.threads} threads)")


# ---------------------------------------------------------------------------------------------------- merge

def cmd_merge(args):
    outdir = f"{args.work}/chunks"
    bad = []
    for i in range(1, args.n + 1):
        fn = f"{outdir}/chunk_{i}.done"
        if not os.path.exists(fn) or open(fn).read().strip() != f"{i}/{args.n}":
            bad.append(i)
    if bad:
        sys.exit(f"merge: chunks without a .done mark of a {args.n}-chunk run in {outdir}: {bad}")
    faa, tsv = f"{args.work}/proteins_all.faa", f"{args.work}/genes.tsv"
    ids = set()
    n_faa = 0
    n_source = collections.Counter()
    genomes = set()
    with open(faa + ".tmp", "w") as ff, open(tsv + ".tmp", "w") as ft:
        ft.write("\t".join(GENE_COLS) + "\n")
        for i in range(1, args.n + 1):
            with open(f"{outdir}/proteins_{i}.faa") as fh:
                for line in fh:
                    n_faa += line.startswith(">")
                    ff.write(line)
            with open(f"{outdir}/genes_{i}.tsv") as fh:
                if fh.readline().rstrip("\n").split("\t") != GENE_COLS:
                    sys.exit(f"merge: unexpected header in chunk {i}")
                for line in fh:
                    f = line.split("\t", 3)
                    if f[0] in ids:
                        sys.exit(f"merge: duplicate protein id {f[0]}")
                    ids.add(f[0])
                    n_source[f[1]] += 1
                    genomes.add(f[2])
                    ft.write(line)
    if n_faa != len(ids):
        sys.exit(f"merge: {n_faa} proteins but {len(ids)} gene rows")
    os.replace(faa + ".tmp", faa)
    os.replace(tsv + ".tmp", tsv)
    print(f"merged {args.n} chunks: genomes {len(genomes)}, proteins {n_faa} "
          f"(genome {n_source['genome']}, inserted {n_source['inserted']}), ids unique")


# ---------------------------------------------------------------------------------------------------- relate

def circular_gap(gs, ge, a, b, length):
    """bases between [gs, ge] and the interval [a, b] on a circle of `length` (b = a - 1 for a junction)"""
    return min(max(a + k - ge - 1, gs - (b + k) - 1, 0) for k in (0, -length, length))


def relation(gs, ge, rec, length, flank):
    """(relation, distance_bp, fraction of the gene inside the removed interval) of a genome gene, or None"""
    glen = ge - gs + 1
    if rec["junction"] is None:
        a, b = rec["start"], rec["end"]
        overlap = max(0, min(ge, b) - max(gs, a) + 1)
        if gs <= a and b <= ge and glen > b - a + 1:
            return "indel_inside_gene", 0, overlap / glen
        if overlap / glen >= 0.5:
            return "inside_deleted", 0, overlap / glen
        if overlap:
            return "crosses_boundary", 0, overlap / glen
    else:
        p = rec["junction"]
        if gs <= p < ge:
            return "indel_inside_gene", 0, 0.0
        a, b = p + 1, p
    gap = circular_gap(gs, ge, a, b, length)
    return ("flank", gap, 0.0) if gap <= flank else None


def make_record(uid, typ, start, end, vcf_pos, removed_bp, inserted_bp):
    """the geometry of a record: a removed interval (junction None) or a junction between p and p + 1"""
    junction = vcf_pos if typ == "INS" or (typ == "REP" and removed_bp == 0) else None
    return dict(record_uid=uid, type=typ, start=start, end=end, vcf_pos=vcf_pos, removed_bp=removed_bp,
                inserted_bp=inserted_bp, junction=junction)


def array_interval(gs, ge, strand, arr_start, arr_end):
    if strand == "+":
        return gs + 3 * (arr_start - 1), gs + 3 * arr_end - 1
    return ge - 3 * arr_end + 1, ge - 3 * (arr_start - 1)


def touches(s, e, rec):
    """the array [s, e] touches the removed interval or the junction of a record (genome coordinates)"""
    if rec["junction"] is None:
        return int(s <= rec["end"] and e >= rec["start"])
    return int(any(s <= x <= e for x in (rec["junction"], rec["junction"] + 1)))


class Index:
    """release records of one genome, sorted by start"""

    def __init__(self, records):
        self.records = sorted(records, key=lambda r: (r["start"], r["record_uid"]))
        self.starts = [r["start"] for r in self.records]

    def near(self, gs, ge, length, flank):
        lo, hi = gs - flank - MAX_RECORD_BP, ge + flank + 1
        windows = [(lo, hi)]
        if lo < 1:
            windows.append((lo + length, length + 1))         # records near the contig end
        if hi > length:
            windows.append((0, hi - length))                  # records near the contig start
        found = set()
        for x, y in windows:
            found.update(range(bisect.bisect_left(self.starts, x), bisect.bisect_right(self.starts, y)))
        return [self.records[i] for i in sorted(found)]


def info(field, key):
    m = re.search(rf"(?:^|;){key}=([^;]+)", field)
    return m.group(1) if m else ""


def flag(field, key):
    return bool(re.search(rf"(?:^|;){key}(?:;|$)", field))


def small_records(vcf, genome_id):
    """complete INS / DEL / REP records of 50 to 499 bp, coordinates as release_complete_indels.py derives them"""
    out = []
    with open(vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            typ = info(f[7], "SVTYPE")
            if typ not in ("INS", "DEL", "REP") or "LOWER_BOUND" in f[6] or flag(f[7], "LOWER_BOUND"):
                continue
            svlen, inslen = info(f[7], "SVLEN"), info(f[7], "INSLEN")
            size = abs(int(svlen)) if re.fullmatch(r"-?\d+", svlen or "") else 0
            ins = int(inslen) if inslen.isdigit() else 0
            ev = max(size, ins)
            if not SMALL_MIN <= ev < SMALL_MAX:
                continue
            pos = int(f[1])
            end = int(info(f[7], "END") or pos)
            ref, alt = f[3], f[4]
            symbolic = alt.startswith("<") or alt in (".", "*")
            removed = inserted = ""
            resolved = not symbolic
            if resolved:
                if typ in ("DEL", "REP"):
                    removed = ref[1:].upper()
                    resolved = len(removed) == end - pos
                if typ in ("INS", "REP"):
                    inserted = (alt[1:] if alt[0] == ref[0] else alt).upper()
            rec = make_record(f"{genome_id}|{f[2]}", typ, pos if typ == "INS" else pos + 1,
                              pos if typ == "INS" else end, pos, end - pos if typ in ("DEL", "REP") else 0,
                              (len(inserted) if inserted else ins) if typ in ("INS", "REP") else 0)
            rec.update(record_id=f[2], event_bp=ev, filter=f[6], support=info(f[7], "SUPPORT"), af=info(f[7], "AF"),
                       read_identity_median=info(f[7], "ID_MEDIAN"), resolved=resolved,
                       removed_seq=removed if resolved else "", inserted_seq=inserted if resolved else "")
            out.append(rec)
    return out


def fisher(a, b, c, d):
    """odds ratio and two-sided Fisher exact p of the table [[a, b], [c, d]]"""
    odds = (a * d) / (b * c) if b * c else (float("inf") if a * d else float("nan"))
    n, row, col = a + b + c + d, a + b, a + c
    if n == 0:
        return odds, 1.0

    def lchoose(x, y):
        return math.lgamma(x + 1) - math.lgamma(y + 1) - math.lgamma(x - y + 1)

    def logp(k):
        return lchoose(col, k) + lchoose(n - col, row - k) - lchoose(n, row)

    observed = logp(a)
    p = sum(math.exp(x) for x in map(logp, range(max(0, row + col - n), min(row, col) + 1)) if x <= observed + 1e-7)
    return odds, min(p, 1.0)


def wrap(s):
    return "".join(s[i:i + 80] + "\n" for i in range(0, len(s), 80))


def write_allele(path, rec, genome, contig, flank, removed, inserted):
    """two alleles of one record; returns the alleles.tsv geometry. Aborts when an equality fails."""
    pos, typ, length = rec["vcf_pos"], rec["type"], len(genome)
    after = pos if typ == "INS" else rec["vcf_pos"] + rec["removed_bp"]       # last reference base of the event
    left = genome[max(0, pos - flank):pos]
    right = genome[after:after + flank]
    w0, w1 = pos - len(left) + 1, after + len(right)
    uid = rec["record_uid"]
    if typ == "DEL":
        alleles = [("occupied", "yes", left + removed + right, removed), ("empty", "no", left + right, "")]
        assembled = "occupied"
    elif typ == "INS":
        alleles = [("occupied", "no", left + inserted + right, inserted), ("empty", "yes", left + right, "")]
        assembled = "empty"
    else:
        alleles = [("genome_allele", "yes", left + removed + right, removed),
                   ("alternative_allele", "no", left + inserted + right, inserted)]
        assembled = "genome_allele"
    with open(path, "w") as fh:
        for name, in_genome, seq, element in alleles:
            where = f"junction={len(left)}" if name == "empty" else f"element={len(left) + 1}-{len(left) + len(element)}"
            fh.write(f">{uid}|{name} assembled_genome={in_genome} contig={contig} window={w0}-{w1} {where}\n{wrap(seq)}")

    # the three equalities, on the file as written
    written = {k.split()[0].rsplit("|", 1)[1]: v for k, v in read_fasta_headers(path)}
    window = genome[w0 - 1:w1]
    ok = written[assembled] == window
    if typ == "DEL":
        ok = ok and written["occupied"][:len(left)] + written["occupied"][len(left) + len(removed):] == written["empty"]
    elif typ == "INS":
        ok = ok and written["occupied"][:len(left)] + written["occupied"][len(left) + len(inserted):] == written["empty"]
    if not ok or w1 > length:
        sys.exit(f"allele check failed for {uid} ({typ}): {path}")
    return dict(window_start=w0, window_end=w1, left_flank_bp=len(left), right_flank_bp=len(right),
                assembled_allele=assembled, removed_bp=len(removed), inserted_bp=len(inserted))


def read_fasta_headers(fn):
    out = []
    with open(fn) as fh:
        for line in fh:
            if line.startswith(">"):
                out.append([line[1:].strip(), []])
            else:
                out[-1][1].append(line.strip())
    return [(k, "".join(v)) for k, v in out]


HIT_COLS = ["protein_id", "cohort", "n_repeats", "strict_hit", "prot_len", "source", "genome_id", "contig",
            "gene_start", "gene_end", "strand", "array_start", "array_end"]
TAX_COLS = ["tax_phylum", "tax_class", "tax_order", "tax_family", "tax_genus", "taxonomy"]
ANNOT_EXTRA = ["source", "genome_id", "contig", "gene_start", "gene_end", "strand", "partial", "array_start",
               "array_end", "record_uid_of_insert", "dataset", "habitat", "sample", "host_group"] + TAX_COLS + [
    "genome_length", "best_relation", "n_release_records_overlapping", "n_release_records_flank", "nearest_record_uid",
    "nearest_record_distance_bp", "n_small_records_overlapping", "genome_fasta"]
PAIR_COLS = HIT_COLS + ["record_uid", "type", "record_start", "record_end", "event_bp", "removed_bp", "inserted_bp",
                        "relation", "distance_bp", "gene_fraction_inside", "in_array", "event_bp_mod_45",
                        "event_bp_mod_3", "filter", "support", "af", "read_identity_median", "closure", "sv_class"] + [
    "mobility_" + c for c in MOB_COLS] + ["dataset", "habitat", "sample", "host_group", "taxonomy", "allele_file"]
SMALL_COLS = HIT_COLS + ["record_uid", "type", "record_start", "record_end", "event_bp", "removed_bp", "inserted_bp",
                         "relation", "gene_fraction_inside", "in_array", "event_bp_mod_45", "event_bp_mod_3", "filter",
                         "support", "af", "read_identity_median", "removed_seq", "inserted_seq", "habitat", "sample",
                         "host_group", "taxonomy", "vcf", "allele_file"]
ALLELE_COLS = ["record_uid", "set", "type", "file", "genome_fasta", "contig", "window_start", "window_end",
               "left_flank_bp", "right_flank_bp", "element_bp", "removed_bp", "inserted_bp", "assembled_allele",
               "hits", "hit_allele"]


def pair_row(hit, rec, rel, fraction, in_array):
    row = {c: hit[c] for c in HIT_COLS}
    row.update(record_uid=rec["record_uid"], type=rec["type"], record_start=rec["start"], record_end=rec["end"],
               event_bp=rec["event_bp"], removed_bp=rec["removed_bp"], inserted_bp=rec["inserted_bp"], relation=rel,
               gene_fraction_inside=f"{fraction:.3f}", in_array=in_array, event_bp_mod_45=rec["event_bp"] % 45,
               event_bp_mod_3=rec["event_bp"] % 3, filter=rec["filter"], support=rec["support"], af=rec["af"],
               read_identity_median=rec["read_identity_median"])
    return row


def cmd_relate(args):
    rel_dir, work, share, flank = args.rel, args.work, args.share, args.flank
    genomes = {g["genome_id"]: g for g in read_tsv(f"{rel_dir}/genomes.tsv")}
    by_genome = collections.defaultdict(list)
    by_uid = {}
    for r in read_tsv(f"{rel_dir}/complete_indels_ge500bp.tsv"):
        rec = make_record(r["record_uid"], r["type"], int(r["start"]), int(r["end"]), int(r["vcf_pos"]),
                          int(r["removed_bp"] or 0), int(r["inserted_bp"] or 0))
        rec.update({c: r[c] for c in ("record_id", "filter", "support", "af", "read_identity_median", "closure",
                                      "sv_class")}, event_bp=int(r["event_bp"]))
        by_genome[r["genome_id"]].append(rec)
        by_uid[r["record_uid"]] = rec
    index = {g: Index(v) for g, v in by_genome.items()}

    with open(f"{work}/corkscrew_out/corkscrew_hits.tsv", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        colin_cols = reader.fieldnames
        colin = {r["protein_id"]: r for r in reader}

    # every gene once: its best relation; the hits keep their details
    n_genes = collections.Counter()           # (host_group, source, class) -> genes
    n_hit = collections.Counter()
    scope_genomes = collections.defaultdict(set)
    hit_genomes = collections.defaultdict(set)
    seen_genomes = set()
    hits, pairs = [], []
    none_class = f"no_indel_within_{flank}bp"
    with open(f"{work}/genes.tsv") as fh:
        if fh.readline().rstrip("\n").split("\t") != GENE_COLS:
            sys.exit("unexpected header in genes.tsv")
        for line in fh:
            gene = dict(zip(GENE_COLS, line.rstrip("\n").split("\t")))
            gid, source = gene["genome_id"], gene["source"]
            g = genomes[gid]
            gs, ge, length = int(gene["start"]), int(gene["end"]), int(g["genome_length"])
            related = []                      # (record, relation, distance, fraction inside)
            if source == "genome":
                idx = index.get(gid)
                if idx:
                    for rec in idx.near(gs, ge, length, flank):
                        x = relation(gs, ge, rec, length, flank)
                        if x:
                            related.append((rec,) + x)
            else:
                rec = by_uid[gene["record_uid"]]
                name = {"in_element": "inside_inserted", "spans_insert": "indel_inside_gene",
                        "cross_left": "crosses_boundary", "cross_right": "crosses_boundary"}[gene["ins_class"]]
                overlap = min(ge, int(gene["inserted_bp"])) - max(gs, 1) + 1
                related.append((rec, name, 0, overlap / (ge - gs + 1)))
            best = min((x[1] for x in related), key=PRIORITY.get, default=none_class)
            n_genes[g["host_group"], best] += 1
            seen_genomes.add(gid)
            scope_genomes[g["host_group"]].add(gid)
            c = colin.get(gene["protein_id"])
            if c is None:
                continue
            n_hit[g["host_group"], best] += 1
            hit_genomes[g["host_group"]].add(gid)
            arr = array_interval(gs, ge, gene["strand"], int(c["arr_start"]), int(c["arr_end"]))
            hit = dict(c)
            hit.update({k: g[k] for k in ["dataset", "habitat", "sample", "host_group", "genome_length",
                                          "genome_fasta"] + TAX_COLS})
            hit.update(source=source, genome_id=gid, contig=gene["contig"], gene_start=gs, gene_end=ge,
                       strand=gene["strand"], partial=gene["partial"], array_start=arr[0], array_end=arr[1],
                       record_uid_of_insert=gene["record_uid"], best_relation=best,
                       n_release_records_overlapping=sum(x[1] in OVERLAPPING for x in related),
                       n_release_records_flank=sum(x[1] == "flank" for x in related),
                       n_small_records_overlapping=0 if source == "genome" else "")
            if source == "genome":
                nearest = []
                for rec in by_genome.get(gid, []):
                    x = relation(gs, ge, rec, length, length)
                    nearest.append((x[1], PRIORITY[x[0]], rec["start"], rec["record_uid"]))
                if nearest:
                    d, _, _, uid = min(nearest)
                    hit.update(nearest_record_uid=uid, nearest_record_distance_bp=d)
            else:
                hit.update(nearest_record_uid=gene["record_uid"], nearest_record_distance_bp=0)
            hits.append(hit)
            for rec, name, dist, fraction in related:
                if name == "flank":
                    in_array = ""
                elif source == "genome":
                    in_array = touches(arr[0], arr[1], rec)
                else:
                    n = int(gene["inserted_bp"])
                    in_array = int(any(arr[0] <= x <= arr[1] for x in (0, 1, n, n + 1)))
                row = pair_row(hit, rec, name, fraction, in_array)
                row.update(distance_bp=dist, closure=rec["closure"], sv_class=rec["sv_class"],
                           dataset=g["dataset"], habitat=g["habitat"], sample=g["sample"], host_group=g["host_group"],
                           taxonomy=g["taxonomy"], allele_file="", _rec=rec, _hit=hit)
                pairs.append(row)
    if len(seen_genomes) != len(genomes):
        print(f"WARNING: genes.tsv holds {len(seen_genomes)} of the {len(genomes)} release genomes")
    lost = set(colin) - {h["protein_id"] for h in hits}
    if lost:
        sys.exit(f"{len(lost)} hit ids are not in genes.tsv, for example {sorted(lost)[:3]}")

    mob_fn = os.path.join(os.path.dirname(os.path.abspath(rel_dir)), MOBILITY)
    mob = {(r["record_uid"], r["side"]): r for r in read_tsv(mob_fn)}
    for p in pairs:
        side = "inserted" if p["type"] == "INS" or p["source"] == "inserted" else "removed"
        m = mob.get((p["record_uid"], side), {})
        p.update({"mobility_" + c: m.get(c, "") for c in MOB_COLS})

    # small records of the genomes with a genome-source hit
    small = []
    genome_hits = collections.defaultdict(list)
    for h in hits:
        if h["source"] == "genome":
            genome_hits[h["genome_id"]].append(h)
    for gid, hs in genome_hits.items():
        g = genomes[gid]
        vcf = os.path.join(os.path.abspath(rel_dir), g["vcf"])
        if not os.path.exists(vcf):
            print(f"WARNING: no VCF for {gid}: {vcf}")
            continue
        recs = small_records(vcf, gid)
        length = int(g["genome_length"])
        for h in hs:
            for rec in recs:
                x = relation(h["gene_start"], h["gene_end"], rec, length, 0)
                if not x or x[0] not in OVERLAPPING:
                    continue
                row = pair_row(h, rec, x[0], x[2], touches(h["array_start"], h["array_end"], rec))
                row.update(removed_seq=rec["removed_seq"], inserted_seq=rec["inserted_seq"], habitat=g["habitat"],
                           sample=g["sample"], host_group=g["host_group"], taxonomy=g["taxonomy"], vcf=vcf,
                           allele_file="", _rec=rec, _hit=h)
                small.append(row)
                h["n_small_records_overlapping"] += 1

    os.makedirs(f"{share}/alleles", exist_ok=True)
    shutil.copytree(f"{work}/corkscrew_out", f"{share}/corkscrew_out", dirs_exist_ok=True)
    if os.path.exists(f"{share}/alleles.tsv"):                # files of an earlier run into the same folder
        for r in read_tsv(f"{share}/alleles.tsv"):
            old = os.path.join(share, r["file"])
            if os.path.exists(old):
                os.remove(old)

    # allele sequences of every record with a non-flank pair
    wanted = collections.defaultdict(list)
    for kind, rows in (("release", pairs), ("small", small)):
        for p in rows:
            if p["relation"] != "flank":
                wanted[p["genome_id"], p["record_uid"], kind].append(p)
    seqs = read_fasta(f"{rel_dir}/complete_indels_ge500bp.fna") if any(k[2] == "release" for k in wanted) else {}
    alleles = []
    n_no_seq = 0
    for (gid, uid, kind), rows in sorted(wanted.items()):
        g = genomes[gid]
        rec = rows[0]["_rec"]
        with pysam.FastaFile(g["genome_fasta"]) as fa:
            genome = fa.fetch(g["contig"]).upper()
        if kind == "small":
            if not rec["resolved"]:
                n_no_seq += 1
                continue
            removed, inserted = rec["removed_seq"], rec["inserted_seq"]
        else:
            removed = inserted = ""
            if rec["type"] == "DEL":
                removed = seqs.get(uid, "")
            elif rec["type"] == "INS":
                inserted = seqs.get(uid, "")
            else:
                removed, inserted = seqs.get(uid + "|removed", ""), seqs.get(uid + "|inserted", "")
            if (rec["removed_bp"] and not removed) or (rec["type"] != "DEL" and not inserted):
                n_no_seq += 1
                continue
        name = f"alleles/{gid}__{rec['record_id']}.fna"
        geo = write_allele(f"{share}/{name}", rec, genome, g["contig"], flank, removed, inserted)
        texts, where = [], []
        for p in rows:
            h = p["_hit"]
            if h["source"] == "genome":
                shift = 1 - geo["window_start"]               # genome position -> position in the assembled allele
                allele = geo["assembled_allele"]
            else:
                shift = geo["left_flank_bp"]                  # insertion-relative -> allele with the insertion
                allele = "alternative_allele" if rec["type"] == "REP" else "occupied"
            texts.append(f"{h['protein_id']}:{h['gene_start'] + shift}-{h['gene_end'] + shift}:{h['strand']}:"
                         f"{h['array_start'] + shift}-{h['array_end'] + shift}")
            where.append(allele)
            p["allele_file"] = name
        element = {"DEL": geo["removed_bp"], "INS": geo["inserted_bp"]}.get(
            rec["type"], f"{geo['removed_bp']},{geo['inserted_bp']}")
        alleles.append(dict(record_uid=uid, set=kind, type=rec["type"], file=name, genome_fasta=g["genome_fasta"],
                            contig=g["contig"], element_bp=element, hits=";".join(texts),
                            hit_allele=";".join(where), **geo))

    classes = list(REL_CLASSES) + [none_class]
    unions = {"inside_element": ("inside_deleted", "inside_inserted"), "any_overlap": OVERLAPPING}
    summary = []
    for scope in ["all"] + sorted(scope_genomes):
        groups = sorted(scope_genomes) if scope == "all" else [scope]
        total = sum(n_genes[s, c] for s in groups for c in classes)
        total_hit = sum(n_hit[s, c] for s in groups for c in classes)
        for cl in classes + list(unions):
            members = unions.get(cl, (cl,))
            k = sum(n_genes[s, c] for s in groups for c in members)
            a = sum(n_hit[s, c] for s in groups for c in members)
            odds, p = fisher(a, total_hit - a, k - a, total - total_hit - (k - a))
            summary.append(dict(
                scope=scope, n_genomes=sum(len(scope_genomes[s]) for s in groups),
                n_genomes_with_hit=sum(len(hit_genomes[s]) for s in groups), n_genes=total, n_hits=total_hit,
                **{"class": cl}, n_genes_in_class=k, n_hits_in_class=a,
                share_genes=f"{k / total:.6g}" if total else "", share_hits=f"{a / total_hit:.6g}" if total_hit else "",
                odds_ratio=f"{odds:.4g}", fisher_p=f"{p:.4g}"))

    write_tsv(f"{share}/corkscrew_hits_annotated.tsv", hits,
              colin_cols + [c for c in ANNOT_EXTRA if c not in colin_cols])
    write_tsv(f"{share}/corkscrew_indel_pairs.tsv", pairs, PAIR_COLS)
    write_tsv(f"{share}/corkscrew_small_indel_pairs.tsv", small, SMALL_COLS)
    write_tsv(f"{share}/alleles.tsv", alleles, ALLELE_COLS)
    write_tsv(f"{share}/summary.tsv", summary,
              ["scope", "n_genomes", "n_genomes_with_hit", "n_genes", "n_hits", "class", "n_genes_in_class",
               "n_hits_in_class", "share_genes", "share_hits", "odds_ratio", "fisher_p"])
    count = collections.Counter(h["genome_id"] for h in hits)
    gen_rows = [dict(g, vcf=os.path.join(os.path.abspath(rel_dir), g["vcf"]), n_hits=count[gid])
                for gid, g in genomes.items() if gid in count]
    write_tsv(f"{share}/genomes.tsv", gen_rows, list(next(iter(genomes.values()))) + ["n_hits"])

    def digest(title, counter):
        print(title + ": " + (", ".join(f"{' / '.join(k)} = {v}" for k, v in sorted(counter.items())) or "none"))

    print(f"hits: {len(hits)} in {len(count)} genomes")
    digest("hits by source and cohort", collections.Counter((h["source"], h["cohort"]) for h in hits))
    digest("hits by best_relation and host_group",
           collections.Counter((h["best_relation"], h["host_group"]) for h in hits))
    digest("release pair rows by relation", collections.Counter((p["relation"],) for p in pairs))
    print(f"small record pairs: {len(small)}")
    print(f"allele files: {len(alleles)} (records without a resolved sequence: {n_no_seq})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    p = sub.add_parser("proteins")
    p.add_argument("rel")
    p.add_argument("work")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--chunk", default="1/1")
    p.add_argument("--genomes", default="")
    p.set_defaults(func=cmd_proteins)
    p = sub.add_parser("merge")
    p.add_argument("work")
    p.add_argument("n", type=int)
    p.set_defaults(func=cmd_merge)
    p = sub.add_parser("relate")
    p.add_argument("rel")
    p.add_argument("work")
    p.add_argument("share")
    p.add_argument("--flank", type=int, default=5000)
    p.set_defaults(func=cmd_relate)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
