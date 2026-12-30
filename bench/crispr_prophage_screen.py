#!/usr/bin/env python
"""Screen the batch runs for the Methanoperedens pattern: a polymorphic prophage and a spacer-level
polymorphism of a CRISPR array in the same genome, the changed spacers matching the prophage.

Steps (each writes its table into --out, a step is skipped when its table exists):
  collect   genomes.tsv            every genome of the given runs that has a <genome>.findel.vcf
  arrays    arrays.tsv, spacers.tsv  minced on every genome FASTA
  records   array_records.tsv      Finddel records that touch an array, with the spacers they add / remove
  targets   targets.fa, targets.tsv  the annotated record sequences (annot/ and annot_gap500/), with class
  blast     hits.tsv               spacers against targets (blastn-short), <= --max-edit over the whole spacer,
                                   hits inside an array of the target dropped
  report    genomes_summary.tsv, candidates.tsv

All coordinates are 1-based closed.
"""
import argparse
import collections
import csv
import glob
import os
import re
import subprocess
import sys
from multiprocessing import Pool

import edlib
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix, vcf_globs

BATCH = "/groups/banfield/projects/multienv/findel/batch"
RUNS = ["2026-11-05_a2a5675", "2026-11-09_f87bb97", "2026-11-10_bcb4dd0", "2026-11-11_014a30a",
        "2026-11-13_3323e5a"]
MINCED = "/shared/software/bin/minced"
VIRAL_CLASSES = {"prophage", "phage_satellite"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def read_fasta_headers(path):
    """[(full header, sequence)] for the insert FASTAs, whose first token is not unique."""
    out, head, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if head is not None:
                    out.append((head, "".join(buf)))
                head, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if head is not None:
        out.append((head, "".join(buf)))
    return out


def tsv_rows(path):
    with open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_tsv(path, rows, fields):
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------- collect
def collect(out, runs, skip):
    sample_of = {}
    for man in glob.glob(f"{BATCH}/*/manifest.tsv"):
        for r in tsv_rows(man):
            sample_of[(r["category"], r["genome_id"])] = (r["sample"], r.get("classification", ""))
    rows = []
    for run in runs:
        for vcf in sorted([v for p in vcf_globs(f"{BATCH}/runs/{run}/*/*/*") for v in glob.glob(p)]):
            gdir = os.path.dirname(vcf)
            cat, genome = gdir.split("/")[-2:]
            if cat in skip:
                continue
            fa = f"{BATCH}/{cat}/genomes/{genome}/{genome}.fa"
            if not os.path.exists(fa):
                print(f"no genome FASTA: {fa}", file=sys.stderr)
                continue
            sample, taxon = sample_of.get((cat, genome), ("", ""))
            rows.append(dict(run=run, category=cat, sample=sample, genome=genome, taxonomy=taxon, fa=fa,
                             vcf=vcf, dir=gdir))
    write_tsv(f"{out}/genomes.tsv", rows, ["run", "category", "sample", "genome", "taxonomy", "fa", "vcf", "dir"])
    print(f"collect: {len(rows)} genomes")


# ---------------------------------------------------------------- arrays
def run_minced(job):
    fa, txt = job
    if not os.path.exists(txt):
        subprocess.run([MINCED, fa, txt + ".tmp"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.replace(txt + ".tmp", txt)
    return txt


def parse_minced(txt):
    """[(contig, [(repeat_start, repeat, spacer)])], repeat_start 1-based."""
    arrays, contig, cur = [], None, None
    with open(txt) as fh:
        for line in fh:
            m = re.match(r"Sequence '(.+)' \(\d+ bp\)", line)
            if m:
                contig = m.group(1).split()[0]
                continue
            if line.startswith("CRISPR "):
                cur = []
                arrays.append((contig, cur))
                continue
            f = line.split()
            if cur is not None and f and f[0].isdigit() and len(f) >= 2 and re.fullmatch(r"[ACGTN]+", f[1]):
                spacer = f[2] if len(f) > 2 and re.fullmatch(r"[ACGTN]+", f[2]) else ""
                cur.append((int(f[0]), f[1], spacer))
            elif line.startswith("Repeats:"):
                cur = None
    return arrays


def kmers(s, k=8):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def redundant_fraction(spacers):
    """Fraction of spacers sharing half of their 8-mers with another one: a tandem repeat, not an array."""
    if len(spacers) < 2:
        return 0.0
    ks = [kmers(s) | kmers(rc(s)) for s in spacers]
    red = 0
    for i, a in enumerate(ks):
        if any(i != j and a and len(a & b) >= 0.5 * min(len(a), len(b)) for j, b in enumerate(ks)):
            red += 1
    return red / len(spacers)


def consensus(repeats):
    n = max(len(r) for r in repeats)
    full = [r for r in repeats if len(r) == n]
    return "".join(collections.Counter(col).most_common(1)[0][0] for col in zip(*full))


def arrays_step(out, threads):
    genomes = list(tsv_rows(f"{out}/genomes.tsv"))
    os.makedirs(f"{out}/minced", exist_ok=True)
    jobs = [(g["fa"], f"{out}/minced/{g['category']}__{g['genome']}.txt") for g in genomes]
    with Pool(threads) as pool:
        pool.map(run_minced, jobs, chunksize=4)
    arows, srows = [], []
    for g, (_, txt) in zip(genomes, jobs):
        for idx, (contig, units) in enumerate(parse_minced(txt), 1):
            if len(units) < 3:
                continue
            rep = consensus([u[1] for u in units])
            spacers = [u[2] for u in units if u[2]]
            start, end = units[0][0], units[-1][0] + len(units[-1][1]) - 1
            aid = f"{g['genome']}|a{idx}"
            arows.append(dict(array=aid, category=g["category"], genome=g["genome"], contig=contig, start=start,
                              end=end, n_repeats=len(units), repeat=rep, repeat_len=len(rep),
                              spacer_len_median=sorted(len(s) for s in spacers)[len(spacers) // 2] if spacers else 0,
                              redundant_fraction=round(redundant_fraction(spacers), 3)))
            for i, (pos, r, s) in enumerate(units, 1):
                if s:
                    s0 = pos + len(r)
                    srows.append(dict(spacer=f"{aid}|s{i}", array=aid, genome=g["genome"], contig=contig, start=s0,
                                      end=s0 + len(s) - 1, index=i, source="reference", record="", seq=s))
    write_tsv(f"{out}/arrays.tsv", arows, ["array", "category", "genome", "contig", "start", "end", "n_repeats",
                                           "repeat", "repeat_len", "spacer_len_median", "redundant_fraction"])
    write_tsv(f"{out}/spacers.tsv", srows, ["spacer", "array", "genome", "contig", "start", "end", "index", "source",
                                            "record", "seq"])
    print(f"arrays: {len(arows)} arrays in {len({a['genome'] for a in arows})} genomes, {len(srows)} spacers")


# ---------------------------------------------------------------- records
def parse_vcf(path):
    recs = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
            st = info.get("SVTYPE", "")
            if st not in ("INS", "DEL", "REP", "DUP"):
                continue
            recs.append(dict(contig=f[0], pos=int(f[1]), id=f[2], filter=f[6], svtype=st,
                             end=int(info.get("END", f[1])), svlen=abs(int(info.get("SVLEN", 0) or 0)),
                             inslen=int(info.get("INSLEN", 0) or 0), support=info.get("SUPPORT", ""),
                             af=info.get("AF", ""), id_median=info.get("ID_MEDIAN", ""),
                             lower_bound="LOWER_BOUND" in info))
    return recs


def insert_sequences(gdir, genome):
    """Inserted sequences of a genome: by record id from the annotation inputs, and by (position, size) from the
    run's insert FASTAs for the records below the annotation scope."""
    by_id, by_pos = {}, []
    for sub in ("annot", "annot_gap500"):
        fna = f"{gdir}/{sub}/work/{annotation_prefix(f'{gdir}/{sub}/work')}.fna"
        if os.path.exists(fna):
            for head, seq in read_fasta_headers(fna):
                if "alt_inserted_sequence" in head:
                    by_id.setdefault(head.split()[1], seq)  # ">fasta_id sv_id svtype ..."
    for name in (f"{genome}.ins.fa", f"{genome}.refined.tsv.ins.fa"):
        path = f"{gdir}/{name}"
        if os.path.exists(path):
            for head, seq in read_fasta_headers(path):
                m = re.match(r"\S+:(\d+)-(\d+) ", head)
                if m:
                    by_pos.append((int(m.group(1)), len(seq), seq))
    return by_id, by_pos


def find_repeats(seq, repeat):
    """Start, end (0-based, end exclusive) of every copy of the repeat in seq, on seq's strand."""
    k = max(3, int(0.15 * len(repeat)))
    hits = []
    res = edlib.align(repeat, seq, mode="HW", task="locations", k=k)
    for a, b in res.get("locations") or []:
        hits.append((a, b + 1))
    hits.sort()
    merged = []
    for a, b in hits:
        if merged and a < merged[-1][1] - len(repeat) // 2:
            continue
        merged.append((a, b))
    return merged


def alt_spacers(window, ins_from, ins_to, repeat):
    """Spacers of the alternative haplotype window that lie (>= half) in the inserted part [ins_from, ins_to)."""
    best = []
    for strand, rep in (("+", repeat), ("-", rc(repeat))):
        hits = find_repeats(window, rep)
        found = []
        for (a0, a1), (b0, b1) in zip(hits, hits[1:]):
            if 20 <= b0 - a1 <= 60:
                ov = min(b0, ins_to) - max(a1, ins_from)
                if ov >= 0.5 * (b0 - a1):
                    s = window[a1:b0]
                    found.append(s if strand == "+" else rc(s))
        if len(found) > len(best):
            best = found
    return best


def records_step(out):
    genomes = list(tsv_rows(f"{out}/genomes.tsv"))
    arrays = collections.defaultdict(list)
    for a in tsv_rows(f"{out}/arrays.tsv"):
        arrays[a["genome"]].append(a)
    ref_spacers = collections.defaultdict(list)
    for s in tsv_rows(f"{out}/spacers.tsv"):
        ref_spacers[s["array"]].append(s)
    rows, new_spacers, margin = [], [], 100
    for g in genomes:
        if g["genome"] not in arrays:
            continue
        recs = parse_vcf(g["vcf"])
        if not recs:
            continue
        ref = by_id = by_pos = None
        for a in arrays[g["genome"]]:
            a0, a1, unit = int(a["start"]), int(a["end"]), int(a["repeat_len"]) + int(a["spacer_len_median"])
            for r in recs:
                if r["contig"] != a["contig"] or r["end"] < a0 - margin or r["pos"] > a1 + margin:
                    continue
                if ref is None:
                    ref = read_fasta(g["fa"])
                    by_id, by_pos = insert_sequences(g["dir"], g["genome"])
                changed, kind = [], "other"
                if r["svtype"] in ("DEL", "DUP") or (r["svtype"] == "REP" and r["end"] - r["pos"] + 1 > 2 * unit):
                    lost = [s for s in ref_spacers[a["array"]]
                            if min(int(s["end"]), r["end"]) - max(int(s["start"]), r["pos"]) + 1
                            >= 0.5 * (int(s["end"]) - int(s["start"]) + 1)]
                    changed = [(s["spacer"], s["seq"], int(s["index"])) for s in lost]
                    covers = r["pos"] <= a0 and r["end"] >= a1
                    if covers and (r["end"] - r["pos"] + 1) > (a1 - a0 + 1) + 500:
                        kind = "array_inside_larger_event"
                    elif covers:
                        kind = "whole_array"
                    elif changed and r["svlen"] <= (len(changed) + 1.5) * unit:
                        kind = "spacer_units"
                    elif changed:
                        kind = "array_part_with_flank"
                seq = None
                if r["svtype"] in ("INS", "REP") and r["inslen"]:
                    seq = by_id.get(r["id"])
                    if seq is None:
                        cand = [c for c in by_pos if c[1] == r["inslen"] and abs(c[0] - r["pos"]) <= 2]
                        seq = cand[0][2] if cand else None
                    if seq is not None and len(seq) <= 50000:
                        chrom = ref[r["contig"]]
                        left = chrom[max(0, r["pos"] - 80):r["pos"]]
                        right = chrom[r["end"]:r["end"] + 80] if r["svtype"] == "INS" else chrom[r["end"]:r["end"] + 80]
                        window = left + seq + right
                        gained = alt_spacers(window, len(left) - 5, len(left) + len(seq) + 5, a["repeat"])
                        for i, s in enumerate(gained, 1):
                            name = f"{a['array']}|{r['id']}|alt{i}"
                            changed.append((name, s, 0))
                            new_spacers.append(dict(spacer=name, array=a["array"], genome=g["genome"],
                                                    contig=r["contig"], start=r["pos"], end=r["end"], index=0,
                                                    source="inserted", record=r["id"], seq=s))
                        if gained and kind == "other":
                            kind = "spacer_units" if len(seq) <= (len(gained) + 1.5) * unit else "insert_with_spacers"
                        elif kind == "other":
                            kind = "insertion_in_array"
                    elif kind == "other":
                        kind = "insertion_no_sequence"
                idx = sorted(c[2] for c in changed if c[2])
                n = int(a["n_repeats"])
                where = ""
                if idx:
                    where = "left_end" if idx[0] <= 2 else "right_end" if idx[-1] >= n - 2 else "internal"
                elif r["svtype"] in ("INS", "REP"):
                    where = ("left_end" if r["pos"] <= a0 + unit else "right_end" if r["pos"] >= a1 - unit
                             else "internal")
                rows.append(dict(category=g["category"], sample=g["sample"], genome=g["genome"], array=a["array"],
                                 array_start=a0, array_end=a1, n_repeats=n,
                                 redundant_fraction=a["redundant_fraction"], record=r["id"], svtype=r["svtype"],
                                 pos=r["pos"], end=r["end"], svlen=r["svlen"], inslen=r["inslen"],
                                 support=r["support"], af=r["af"], id_median=r["id_median"], filter=r["filter"],
                                 kind=kind, n_spacers_changed=len(changed), where=where,
                                 spacers=",".join(c[0] for c in changed)))
    fields = ["category", "sample", "genome", "array", "array_start", "array_end", "n_repeats", "redundant_fraction",
              "record", "svtype", "pos", "end", "svlen", "inslen", "support", "af", "id_median", "filter", "kind",
              "n_spacers_changed", "where", "spacers"]
    write_tsv(f"{out}/array_records.tsv", rows, fields)
    write_tsv(f"{out}/spacers_inserted.tsv", new_spacers, ["spacer", "array", "genome", "contig", "start", "end",
                                                           "index", "source", "record", "seq"])
    print(f"records: {len(rows)} record x array pairs in {len({r['genome'] for r in rows})} genomes; "
          + ", ".join(f"{k} {v}" for k, v in collections.Counter(r["kind"] for r in rows).most_common()))


# ---------------------------------------------------------------- targets
def is_viral(row):
    try:
        score, hall = float(row.get("gn_virus_score") or 0), int(row.get("gn_n_virus_hallmarks") or 0)
    except ValueError:
        score, hall = 0.0, 0
    if row.get("sv_class") in VIRAL_CLASSES:
        return row["sv_class"]
    if score >= 0.8 and hall >= 3:
        return "virus_like(geNomad)"
    return ""


def targets_step(out, min_len):
    genomes = list(tsv_rows(f"{out}/genomes.tsv"))
    rows, n = [], 0
    with open(f"{out}/targets.fa", "w") as fa:
        for g in genomes:
            seen = set()
            for sub in ("annot", "annot_gap500"):
                tsv, fna = f"{g['dir']}/{sub}/sv_annotation.tsv", f"{g['dir']}/{sub}/work/{annotation_prefix(g['dir'] + '/' + sub + '/work')}.fna"
                if not (os.path.exists(tsv) and os.path.exists(fna)):
                    continue
                seqs = read_fasta(fna)
                for r in tsv_rows(tsv):
                    fid = r.get("fasta_id") or r["sv_id"]
                    if fid in seen or fid not in seqs or len(seqs[fid]) < min_len:
                        continue
                    seen.add(fid)
                    tid = f"{g['genome']}|{fid}"
                    fa.write(f">{tid}\n{seqs[fid]}\n")
                    n += 1
                    rows.append(dict(target=tid, category=g["category"], sample=g["sample"], genome=g["genome"],
                                     record=r["sv_id"], svtype=r["svtype"], pos=r["pos"], end=r["end"],
                                     seq_len=len(seqs[fid]), support=r["support"], af=r["af"], filter=r["filter"],
                                     lower_bound=r.get("lower_bound", ""), sv_class=r["sv_class"],
                                     viral=is_viral(r), gn_virus_score=r.get("gn_virus_score", ""),
                                     gn_n_virus_hallmarks=r.get("gn_n_virus_hallmarks", ""),
                                     n_crispr=r.get("n_crispr", ""), top_products=r.get("top_products", "")[:200]))
    write_tsv(f"{out}/targets.tsv", rows, ["target", "category", "sample", "genome", "record", "svtype", "pos", "end",
                                           "seq_len", "support", "af", "filter", "lower_bound", "sv_class", "viral",
                                           "gn_virus_score", "gn_n_virus_hallmarks", "n_crispr", "top_products"])
    print(f"targets: {n} sequences, {sum(1 for r in rows if r['viral'])} viral")


# ---------------------------------------------------------------- blast
def blast_step(out, threads, max_edit):
    spacers = list(tsv_rows(f"{out}/spacers.tsv")) + list(tsv_rows(f"{out}/spacers_inserted.tsv"))
    arrays = {a["array"]: a for a in tsv_rows(f"{out}/arrays.tsv")}
    uniq = {}
    for s in spacers:
        uniq.setdefault(s["seq"], f"u{len(uniq)}")
    with open(f"{out}/spacers_unique.fa", "w") as fh:
        for seq, name in uniq.items():
            fh.write(f">{name}\n{seq}\n")
    if not os.path.exists(f"{out}/targets.fa.nsq") and not glob.glob(f"{out}/targets.fa.*nsq"):
        subprocess.run(["makeblastdb", "-in", f"{out}/targets.fa", "-dbtype", "nucl"], check=True,
                       stdout=subprocess.DEVNULL)
    raw = f"{out}/blast_raw.tsv"
    if not os.path.exists(raw):
        subprocess.run(["blastn", "-task", "blastn-short", "-query", f"{out}/spacers_unique.fa", "-db",
                        f"{out}/targets.fa", "-word_size", "8", "-evalue", "1", "-dust", "no", "-max_target_seqs",
                        "5000", "-num_threads", str(threads), "-outfmt",
                        "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send qlen",
                        "-out", raw + ".tmp"], check=True)
        os.replace(raw + ".tmp", raw)
    by_seq = collections.defaultdict(list)
    for s in spacers:
        by_seq[uniq[s["seq"]]].append(s)
    targets = read_fasta(f"{out}/targets.fa")
    rows, seen = [], set()
    with open(raw) as fh:
        for line in fh:
            q, t, _, alen, mm, gap, qs, qe, ss, se, qlen = line.split("\t")
            alen, mm, gap, qs, qe, ss, se, qlen = map(int, (alen, mm, gap, qs, qe, ss, se, qlen))
            edit = mm + gap + (qs - 1) + (qlen - qe)
            if edit > max_edit:
                continue
            lo, hi = min(ss, se), max(ss, se)
            flank = targets[t][max(0, lo - 1 - 70):hi + 70]
            for s in by_seq[q]:
                rep = arrays[s["array"]]["repeat"]
                k = int(0.2 * len(rep))
                in_array = any(edlib.align(x, flank, mode="HW", task="distance", k=k)["editDistance"] != -1
                               for x in (rep, rc(rep)))
                key = (s["spacer"], t, lo)
                if key in seen:
                    continue
                seen.add(key)
                rows.append(dict(spacer=s["spacer"], array=s["array"], spacer_genome=s["genome"],
                                 spacer_source=s["source"], spacer_record=s["record"], spacer_index=s["index"],
                                 target=t, target_start=lo, target_end=hi, edit=edit, spacer_len=qlen,
                                 target_in_array=int(in_array)))
    write_tsv(f"{out}/hits.tsv", rows, ["spacer", "array", "spacer_genome", "spacer_source", "spacer_record",
                                        "spacer_index", "target", "target_start", "target_end", "edit", "spacer_len",
                                        "target_in_array"])
    print(f"blast: {len(uniq)} unique spacers, {len(rows)} hits at <= {max_edit}, "
          f"{sum(1 for r in rows if not r['target_in_array'])} outside arrays")


# ---------------------------------------------------------------- report
def report_step(out, max_redundant):
    genomes = {g["genome"]: g for g in tsv_rows(f"{out}/genomes.tsv")}
    arrays = {a["array"]: a for a in tsv_rows(f"{out}/arrays.tsv")}
    good = {a for a, r in arrays.items() if float(r["redundant_fraction"]) <= max_redundant}
    targets = {t["target"]: t for t in tsv_rows(f"{out}/targets.tsv")}
    arec = [r for r in tsv_rows(f"{out}/array_records.tsv") if r["array"] in good]
    changed_by = {}
    for r in arec:
        for s in filter(None, r["spacers"].split(",")):
            changed_by.setdefault(s, []).append(r)
    viral_of = collections.defaultdict(list)
    for t in targets.values():
        if t["viral"] and int(t["seq_len"]) >= 5000:
            viral_of[t["genome"]].append(t)
    unit_recs = collections.defaultdict(list)
    for r in arec:
        if r["kind"] in ("spacer_units", "insert_with_spacers"):
            unit_recs[r["genome"]].append(r)
    cand = []
    for h in tsv_rows(f"{out}/hits.tsv"):
        if h["target_in_array"] == "1" or h["array"] not in good:
            continue
        t = targets[h["target"]]
        sg, tg = genomes[h["spacer_genome"]], genomes[t["genome"]]
        rel = ("same_genome" if sg["genome"] == tg["genome"] else "same_sample" if sg["sample"] == tg["sample"]
               and sg["sample"] else "same_category" if sg["category"] == tg["category"] else "other")
        recs = changed_by.get(h["spacer"], [])
        cand.append(dict(relation=rel, spacer_in_polymorphic_record=";".join(
            f"{r['record']}({r['svtype']} {r['svlen']} bp, {r['kind']}, {r['where']}, support {r['support']}, AF {r['af']})"
            for r in recs), spacer=h["spacer"], spacer_category=sg["category"], spacer_sample=sg["sample"],
            spacer_genome=sg["genome"], spacer_taxonomy=sg["taxonomy"], array_n_repeats=arrays[h["array"]]["n_repeats"],
            edit=h["edit"], target=h["target"], target_sample=tg["sample"], target_svtype=t["svtype"],
            target_pos=t["pos"], target_len=t["seq_len"], target_support=t["support"], target_af=t["af"],
            target_filter=t["filter"], target_class=t["sv_class"], target_viral=t["viral"],
            gn_virus_score=t["gn_virus_score"], gn_n_virus_hallmarks=t["gn_n_virus_hallmarks"],
            target_products=t["top_products"]))
    order = {"same_genome": 0, "same_sample": 1, "same_category": 2, "other": 3}
    cand.sort(key=lambda c: (order[c["relation"]], not c["spacer_in_polymorphic_record"], not c["target_viral"],
                             c["spacer_genome"], c["target"]))
    write_tsv(f"{out}/candidates.tsv", cand, list(cand[0].keys()) if cand else ["relation"])
    hit_same = collections.defaultdict(list)
    for c in cand:
        if c["relation"] == "same_genome":
            hit_same[c["spacer_genome"]].append(c)
    rows = []
    for gname, g in genomes.items():
        n_arr = sum(1 for a in good if arrays[a]["genome"] == gname)
        if not n_arr:
            continue
        hs = hit_same.get(gname, [])
        viral_hits = [c for c in hs if c["target_viral"]]
        tier = ""
        if any(c["spacer_in_polymorphic_record"] for c in viral_hits):
            tier = "1 changed spacers match a polymorphic prophage of the genome"
        elif viral_hits and unit_recs.get(gname):
            tier = "2 spacer polymorphism + another spacer of the genome matches its polymorphic prophage"
        elif viral_hits:
            tier = "3 a spacer matches a polymorphic prophage of the genome, no array record"
        elif unit_recs.get(gname) and viral_of.get(gname):
            tier = "4 spacer polymorphism and polymorphic prophage, no match"
        elif any(c["spacer_in_polymorphic_record"] for c in hs):
            tier = "5 changed spacers match a non-viral polymorphic element of the genome"
        if not tier and not unit_recs.get(gname) and not hs:
            continue
        rows.append(dict(tier=tier, category=g["category"], sample=g["sample"], genome=gname, taxonomy=g["taxonomy"],
                         n_arrays=n_arr, n_spacer_unit_records=len(unit_recs.get(gname, [])),
                         spacer_unit_records=";".join(f"{r['record']}:{r['svtype']}:{r['svlen']}:{r['where']}:AF{r['af']}"
                                                      for r in unit_recs.get(gname, [])),
                         n_viral_records=len(viral_of.get(gname, [])),
                         viral_records=";".join(f"{t['record']}:{t['svtype']}:{t['seq_len']}:AF{t['af']}"
                                                for t in viral_of.get(gname, [])),
                         n_same_genome_hits=len(hs), n_same_genome_viral_hits=len(viral_hits),
                         hit_targets=";".join(sorted({c["target"].split("|")[1] + ":" + c["target_class"] for c in hs}))))
    rows.sort(key=lambda r: (r["tier"] or "9", r["genome"]))
    write_tsv(f"{out}/genomes_summary.tsv", rows, list(rows[0].keys()) if rows else ["tier"])
    print("report: genomes with a clean array", sum(1 for g in genomes if any(arrays[a]["genome"] == g for a in good)))
    for k, v in sorted(collections.Counter(r["tier"] or "(array polymorphism or hit only)" for r in rows).items()):
        print(f"  {v:4d}  {k}")
    print("  hits outside arrays by relation:", dict(collections.Counter(c["relation"] for c in cand)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--runs", nargs="+", default=RUNS)
    ap.add_argument("--skip-categories", nargs="*", default=["phage"])
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--min-target-len", type=int, default=1000)
    ap.add_argument("--max-edit", type=int, default=2)
    ap.add_argument("--max-redundant", type=float, default=0.3,
                    help="arrays whose spacers resemble each other above this fraction are tandem repeats")
    ap.add_argument("--steps", nargs="+", default=["collect", "arrays", "records", "targets", "blast", "report"])
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    done = lambda name: os.path.exists(f"{a.out}/{name}")
    if "collect" in a.steps and not done("genomes.tsv"):
        collect(a.out, a.runs, set(a.skip_categories))
    if "arrays" in a.steps and not done("arrays.tsv"):
        arrays_step(a.out, a.threads)
    if "records" in a.steps and not done("array_records.tsv"):
        records_step(a.out)
    if "targets" in a.steps and not done("targets.tsv"):
        targets_step(a.out, a.min_target_len)
    if "blast" in a.steps and not done("hits.tsv"):
        blast_step(a.out, a.threads, a.max_edit)
    if "report" in a.steps:
        report_step(a.out, a.max_redundant)


if __name__ == "__main__":
    main()
