#!/usr/bin/env python
"""Merge the DefenseFinder runs of bench/defensefinder_genomes.py and assign the systems to InDel record sides.

Inputs (<OUT> = the output folder of defensefinder_genomes.py)
  <OUT>/chunks/chunk_XX.tsv                 plan of each chunk (a chunk is finished when <OUT>/chunk_XX/done exists)
  <OUT>/chunk_XX/{genes,genomes}.tsv        genes (genome coordinates, 1-based closed) and genome table
  <OUT>/chunk_XX/df/proteins_defense_finder_systems.tsv   systems of the whole-genome run
  <OUT>/context/done, <OUT>/context/df/context_proteins_defense_finder_systems.tsv   systems of the context run
  --release  complete_indels_<date>/    genomes.tsv, complete_indels_ge500bp.tsv (record start / end)
  --sides    indel_mobility_gene_<date>_sides/    records.tsv (one row per record side), context_genes.tsv

Gene placement rule (a system gene is `in`, `cross` or `out` of a record side)
  removed sides (DEL, and the removed side of a REP; source = genome): whole-genome run, genome coordinates against
    the record's [start, end] (1-based closed). `in` = the gene interval lies entirely inside the interval, `cross` =
    it overlaps the interval without being inside, `out` = otherwise. A record with start > end is a segment through
    the origin of the circular genome and is the union [start, genome_length] + [1, end] (`in` = inside either part,
    `cross` = overlaps the union otherwise); the number of such records is reported in summary.txt.
  inserted sides (INS, and the inserted side of a REP; source = context): context run, via context_genes.tsv:
    `in` = class in_element with empty part; `cross` = part cross_left / cross_right; `out` = everything else
    (flank, flank_edge) and every protein of the system that context_genes.tsv does not list.
  A system belongs to a record side when at least one of its genes is `in` or `cross`. Its placement is `inside`
  when every gene is `in`, else `spans_boundary`.
The `filter` column is carried, never applied. Record ids are copied verbatim (they keep the old spelling findel_).

Outputs, all in <OUT>/collect/ (tab-separated, header line, coordinates 1-based closed): genome_systems.tsv,
genome_summary.tsv, record_side_systems.tsv, record_sides.tsv, context_vs_genome.tsv, summary.txt.
A record side without a result in its source (genome in no finished chunk, record with no protein in the context fasta) has `NA`
in the count columns of record_sides.tsv and no row elsewhere.

Run: python bench/defensefinder_collect.py --out <OUT> [--release DIR] [--sides DIR] [--allow-incomplete]
Without --allow-incomplete the script stops when a chunk or the context run has no `done` marker.
"""
import argparse
import csv
import glob
import os
import sys
from collections import Counter, defaultdict

F = "/groups/banfield/projects/multienv/findel"
RELEASE_DEFAULT = f"{F}/release/complete_indels_2026-11-24"
SIDES_DEFAULT = f"{F}/release/indel_mobility_gene_2026-11-24_sides"
NA = "NA"


def die(msg):
    raise SystemExit(f"defensefinder_collect: {msg}")


def read_tsv(path):
    if not os.path.isfile(path):
        die(f"missing input file {path}")
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def status_genome(gstart, gend, segments):
    """in / cross / out of a gene interval against the segments of an element (1-based closed)."""
    if any(s <= gstart and gend <= e for s, e in segments):
        return "in"
    if any(gstart <= e and gend >= s for s, e in segments):
        return "cross"
    return "out"


def status_context(info):
    if info is None:
        return "out"
    cls, part = info
    if part in ("cross_left", "cross_right"):
        return "cross"
    if cls == "in_element" and part == "":
        return "in"
    return "out"


def classify(statuses):
    """(n_in, n_cross, n_out, placement or None) for the gene statuses of one system on one side."""
    n_in, n_cross = statuses.count("in"), statuses.count("cross")
    n_out = len(statuses) - n_in - n_cross
    if n_in + n_cross == 0:
        return n_in, n_cross, n_out, None
    return n_in, n_cross, n_out, ("inside" if n_in == len(statuses) else "spans_boundary")


def top(counter, n=25):
    return [f"  {k}\t{v}" for k, v in counter.most_common(n)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--release", default=RELEASE_DEFAULT)
    ap.add_argument("--sides", default=SIDES_DEFAULT)
    ap.add_argument("--allow-incomplete", action="store_true")
    a = ap.parse_args()
    odd = []                                    # lines for the "anything missing or odd" part of summary.txt

    # ---- which runs are finished
    plans = sorted(glob.glob(f"{a.out}/chunks/chunk_*.tsv"))
    if not plans:
        die(f"no chunk plan in {a.out}/chunks/")
    chunks = [os.path.basename(p)[:-4] for p in plans]
    done_chunks = [c for c in chunks if os.path.isfile(f"{a.out}/{c}/done")]
    missing_chunks = [c for c in chunks if c not in done_chunks]
    context_done = os.path.isfile(f"{a.out}/context/done")
    if (missing_chunks or not context_done) and not a.allow_incomplete:
        die("unfinished run: no done marker for " + ", ".join(
            [f"{c}" for c in missing_chunks] + ([] if context_done else ["context"]))
            + " (use --allow-incomplete to collect what is there)")
    if missing_chunks:
        odd.append(f"INCOMPLETE: chunks without done marker, not read: {', '.join(missing_chunks)}")
    if not context_done:
        odd.append("INCOMPLETE: context run has no done marker; context systems are used only if the file exists")

    # ---- release tables
    genomes = {r["genome_id"]: r for r in read_tsv(f"{a.release}/genomes.tsv")}
    rec_coords = {}
    for r in read_tsv(f"{a.release}/complete_indels_ge500bp.tsv"):
        rec_coords[r["record_uid"]] = (int(r["start"]), int(r["end"]), int(r["genome_length"]))
    sides = read_tsv(f"{a.sides}/records.tsv")

    # ---- whole-genome run
    gene_pos = {}                               # protein -> (start, end)
    genome_info = {}                            # genome_id -> genomes.tsv row of the run
    systems = []                                # system dicts (genome run)
    for c in done_chunks:
        for r in read_tsv(f"{a.out}/{c}/genes.tsv"):
            gene_pos[r["protein"]] = (int(r["start"]), int(r["end"]))
        for r in read_tsv(f"{a.out}/{c}/genomes.tsv"):
            genome_info[r["genome_id"]] = r
        for r in read_tsv(f"{a.out}/{c}/df/proteins_defense_finder_systems.tsv"):
            r["proteins"] = r["protein_in_syst"].split(",")
            r["chunk"] = c
            systems.append(r)
    for gid in genome_info:
        if gid not in genomes:
            odd.append(f"genome {gid} of the run is not in the release genomes.tsv")
    sys_by_genome = defaultdict(list)
    absent = set()
    for s in systems:
        coords = []
        for p in s["proteins"]:
            if p in gene_pos:
                coords.append(gene_pos[p])
            else:
                absent.add(p)
        if not coords:
            die(f"system {s['sys_id']}: none of its proteins is in genes.tsv")
        s["start"] = min(c[0] for c in coords)
        s["end"] = max(c[1] for c in coords)
        # genome id = the run's own genome whose genes carry the protein id prefix
        s["genome_id"] = s["proteins"][0].rsplit("_", 1)[0]
        sys_by_genome[s["genome_id"]].append(s)
    if absent:
        odd.append(f"{len(absent)} protein(s) of genome-run systems absent from genes.tsv (e.g. {sorted(absent)[:3]}); "
                   "such a gene is `out`")
    for gid in sys_by_genome:
        if gid not in genome_info:
            odd.append(f"systems of genome {gid} but no row in genomes.tsv of the chunk")

    # ---- context run
    ctx_systems = []
    ctx_sys_file = f"{a.out}/context/df/context_proteins_defense_finder_systems.tsv"
    if context_done or os.path.isfile(ctx_sys_file):
        for r in read_tsv(ctx_sys_file):
            r["proteins"] = r["protein_in_syst"].split(",")
            r["rec"] = r["proteins"][0].split("_")[0]
            ctx_systems.append(r)
    # recs that were in the context run = recs with a protein in the context fasta (the run may cover a subset)
    ctx_covered = set()
    faa = f"{a.out}/context/context_proteins.faa"
    if os.path.isfile(faa):
        with open(faa) as fh:
            for line in fh:
                if line[0] == ">":
                    ctx_covered.add(line[1:].split("_")[0].strip())
    elif context_done:
        die(f"missing input file {faa}")
    ctx_by_rec = defaultdict(list)
    for s in ctx_systems:
        ctx_by_rec[s["rec"]].append(s)
    cgenes = defaultdict(dict)                  # rec -> protein -> (class, part)
    with open(f"{a.sides}/context_genes.tsv", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["rec"] in ctx_by_rec:
                cgenes[r["rec"]][r["protein"]] = (r["class"], r["part"])

    # ---- assign systems to record sides
    n_wrap = 0
    no_genome_result = []
    side_rows = []                              # rows of record_side_systems.tsv
    side_res = {}                               # rec -> list of (system, placement) or None when no result
    genome_removed_sys = defaultdict(set)       # genome_id -> sys_ids in a removed element
    sys_nsides = Counter()
    cross_rows = []
    for sd in sides:
        rec, uid, gid = sd["rec"], sd["record_uid"], sd["genome_id"]
        if uid not in rec_coords:
            die(f"record {uid} of records.tsv is not in complete_indels_ge500bp.tsv")
        start, end, glen = rec_coords[uid]
        found = []                              # (system, n_in, n_cross, n_out, placement)
        if sd["side"] == "removed":
            if start > end:
                n_wrap += 1
                segs = [(start, glen), (1, end)]
            else:
                segs = [(start, end)]
            if gid not in genome_info:
                no_genome_result.append(rec)
                side_res[rec] = None
            else:
                for s in sys_by_genome.get(gid, []):
                    st = [status_genome(*gene_pos[p], segs) if p in gene_pos else "out" for p in s["proteins"]]
                    n_in, n_cr, n_out, pl = classify(st)
                    if pl:
                        found.append((s, n_in, n_cr, n_out, pl))
                        sys_nsides[s["sys_id"]] += 1
                        genome_removed_sys[gid].add(s["sys_id"])
                side_res[rec] = found
            source = "genome"
            # context cross-check (same rule as for inserted sides)
            if side_res[rec] is not None and rec in ctx_covered:
                cs = []
                for s in ctx_by_rec.get(rec, []):
                    st = [status_context(cgenes[rec].get(p)) for p in s["proteins"]]
                    if classify(st)[3]:
                        cs.append(s["subtype"])
                sg = sorted(f[0]["subtype"] for f in found)
                cs = sorted(cs)
                cross_rows.append([rec, uid, ",".join(sg), ",".join(cs), int(sg == cs)])
        else:
            source = "context"
            if rec not in ctx_covered:
                side_res[rec] = None
            else:
                for s in ctx_by_rec.get(rec, []):
                    miss = [p for p in s["proteins"] if p not in cgenes[rec]]
                    if miss:
                        odd.append(f"{rec} system {s['sys_id']}: protein(s) {miss[:2]} not in context_genes.tsv")
                    st = [status_context(cgenes[rec].get(p)) for p in s["proteins"]]
                    n_in, n_cr, n_out, pl = classify(st)
                    if pl:
                        found.append((s, n_in, n_cr, n_out, pl))
                side_res[rec] = found
        for s, n_in, n_cr, n_out, pl in found:
            side_rows.append([rec, uid, gid, sd["type"], sd["side"], sd["filter"], sd["length"], source, s["sys_id"],
                              s["type"], s["subtype"], s["activity"], s["genes_count"], n_in, n_cr, n_out, pl,
                              ",".join(s["proteins"])])

    # ---- write
    od = f"{a.out}/collect"
    os.makedirs(od, exist_ok=True)

    write_tsv(f"{od}/record_side_systems.tsv",
              ["rec", "record_uid", "genome_id", "type", "side", "filter", "length", "source", "sys_id", "sys_type",
               "subtype", "activity", "genes_count", "n_in", "n_cross", "n_out", "placement", "proteins"], side_rows)

    rs_rows = []
    for sd in sides:
        res = side_res[sd["rec"]]
        base = [sd["rec"], sd["record_uid"], sd["dataset"], sd["habitat"], sd["host_group"], sd["tax_phylum"],
                sd["tax_class"], sd["genome_id"], sd["type"], sd["side"], sd["filter"], sd["length"],
                sd["findel_sv_class"], sd["cluster"], sd["is_representative"]]
        if res is None:
            rs_rows.append(base + [NA] * 4 + [NA] * 2)
            continue
        ins = [f for f in res if f[4] == "inside"]
        sp = [f for f in res if f[4] == "spans_boundary"]
        rs_rows.append(base + [len(ins), len(sp),
                               sum(f[0]["activity"] == "Defense" for f in res),
                               sum(f[0]["activity"] == "Antidefense" for f in res),
                               ",".join(sorted(f[0]["subtype"] for f in ins)),
                               ",".join(sorted(f[0]["subtype"] for f in sp))])
    write_tsv(f"{od}/record_sides.tsv",
              ["rec", "record_uid", "dataset", "habitat", "host_group", "tax_phylum", "tax_class", "genome_id", "type",
               "side", "filter", "length", "findel_sv_class", "cluster", "is_representative", "n_systems_inside",
               "n_systems_spanning", "n_defense", "n_antidefense", "subtypes_inside", "subtypes_spanning"], rs_rows)

    def gcols(gid):
        g = genomes.get(gid, {})
        return [g.get(k, NA) for k in ("dataset", "habitat", "host_group", "tax_phylum", "tax_class")]

    write_tsv(f"{od}/genome_systems.tsv",
              ["sys_id", "genome_id", "type", "subtype", "activity", "start", "end", "genes_count", "proteins",
               "profiles", "n_removed_sides", "dataset", "habitat", "host_group", "tax_phylum", "tax_class"],
              [[s["sys_id"], s["genome_id"], s["type"], s["subtype"], s["activity"], s["start"], s["end"],
                s["genes_count"], ",".join(s["proteins"]), s["name_of_profiles_in_sys"], sys_nsides[s["sys_id"]]]
               + gcols(s["genome_id"]) for s in systems])

    gs_rows = []
    for gid, g in genomes.items():
        if gid not in genome_info:
            continue
        info = genome_info[gid]
        ss = sys_by_genome.get(gid, [])
        gs_rows.append([gid] + [g["dataset"], g["habitat"], g["host_group"], g["tax_phylum"],
                        g["tax_class"], g["genome_length"], info["n_genes"], info["translation_table"],
                        sum(s["activity"] == "Defense" for s in ss), sum(s["activity"] == "Antidefense" for s in ss),
                        sum(len(s["proteins"]) for s in ss), len(genome_removed_sys.get(gid, ()))])
    write_tsv(f"{od}/genome_summary.tsv",
              ["genome_id", "dataset", "habitat", "host_group", "tax_phylum", "tax_class", "length", "n_genes",
               "translation_table", "n_defense_systems", "n_antidefense_systems", "n_defense_genes",
               "n_systems_in_removed_elements"], gs_rows)

    write_tsv(f"{od}/context_vs_genome.tsv", ["rec", "record_uid", "subtypes_genome", "subtypes_context", "agree"],
              cross_rows)

    # ---- summary.txt
    L = []
    L.append(f"out: {a.out}")
    L.append(f"chunks planned {len(chunks)}, finished {len(done_chunks)}; context done: {context_done}")
    L.append(f"genomes with a whole-genome result: {len(genome_info)} of {len(genomes)} in the release")
    nd = sum(s["activity"] == "Defense" for s in systems)
    na_ = sum(s["activity"] == "Antidefense" for s in systems)
    other = len(systems) - nd - na_
    L.append(f"systems genome-wide: {len(systems)} (Defense {nd}, Antidefense {na_}" + (f", other {other}" if other else "") + ")")
    L.append("top 25 subtypes genome-wide:")
    L += top(Counter(s["subtype"] for s in systems))
    L.append("")
    sd_by = {sd["rec"]: sd for sd in sides}
    with_res = [r for r in side_res if side_res[r] is not None]
    L.append(f"record sides {len(sides)}; with a result in their source {len(with_res)}; without {len(sides) - len(with_res)}")
    for label, pick in (("inside", "inside"), ("spanning", "spans_boundary")):
        cnt, tot, byhost, hostn = Counter(), Counter(), Counter(), Counter()
        for r in with_res:
            sd = sd_by[r]
            k = (sd["type"], sd["side"])
            tot[k] += 1
            hostn[sd["host_group"]] += 1
            if any(f[4] == pick for f in side_res[r]):
                cnt[k] += 1
                byhost[sd["host_group"]] += 1
        L.append(f"record sides with >= 1 system {label}, by type x side (sides with a result):")
        for k in sorted(tot):
            L.append(f"  {k[0]} {k[1]}\t{cnt[k]} / {tot[k]}")
        L.append(f"record sides with >= 1 system {label}, by host_group:")
        for h in sorted(hostn):
            L.append(f"  {h}\t{byhost[h]} / {hostn[h]}")
    for label, only_rep in (("all sides", False), ("representative sides (is_representative = 1)", True)):
        c = Counter()
        for r in with_res:
            if only_rep and sd_by[r]["is_representative"] != "1":
                continue
            for f in side_res[r]:
                if f[4] == "inside":
                    c[f[0]["subtype"]] += 1
        L.append(f"top 25 subtypes among systems inside, {label}:")
        L += top(c)
    L.append("")
    if cross_rows:
        ag = sum(r[4] for r in cross_rows)
        L.append(f"context vs genome cross-check on removed sides present in both runs: {len(cross_rows)} sides, "
                 f"agree {ag}, differ {len(cross_rows) - ag}")
    else:
        L.append("context vs genome cross-check: no removed side present in both runs")
    L.append("")
    L.append("missing or odd:")
    L.append(f"  records with start > end (segment through the origin): {n_wrap}")
    L.append(f"  removed sides whose genome has no whole-genome result: {len(no_genome_result)}")
    L.append(f"  record sides without context result (inserted): "
             f"{sum(1 for r in side_res if side_res[r] is None and sd_by[r]['side'] == 'inserted')}")
    for o in sorted(set(odd))[:50]:
        L.append("  " + o)
    if len(set(odd)) > 50:
        L.append(f"  ... {len(set(odd)) - 50} more")
    text = "\n".join(L) + "\n"
    with open(f"{od}/summary.txt", "w") as fh:
        fh.write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
