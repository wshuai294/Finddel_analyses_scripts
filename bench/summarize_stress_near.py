#!/usr/bin/env python3
"""The "near" stress set (bench/run_stress_cpr.sh with NEAR_PAIRS / SINGLETONS / SHARED_FLANK; 2026-09-24) read record
by record for the mechanisms of the 2678_C `inconsistent` PASS records: for every reported Finddel row of every case
(the refined table's rows the VCF writes: refine_status not repeat / mixed / shared_segment / graph_unsupported /
graph_duplicate, support >= min support)
  (i)   refine_status (an `inconsistent` row is printed PASS by vcf_out),
  (ii)  the junction positions of the row's OWN reads (CLIP_R / CLIP_L / CIGAR_INS / CIGAR_DEL signals within 3 kb of
        the row), their spread, and the offset between the row's coordinates and the reads' modal junction
        (`_cluster_1d` chains clips within 500 bp and `_finish` takes the FIRST clip as the position),
  (iii) whether the row sits at a singleton site (a one-read insertion of the simulation: support >= 2 there is
        manufactured from unrelated reads),
  (iv)  how many of its reads are foreign genomes' (`foreign<g>_`) or singleton reads,
  (v)   whether it is an allele row written at another allele's position (allele = k/n and the modal CIGAR_INS
        position of its own reads is elsewhere: `_merge_insertions` chains exact insertions within 200 bp),
joined with the evaluator's status of the matching VCF record. Mechanism labels per row: inconsistent_pass,
position_off (> 50 bp from the reads' modal junction), singleton_in_record (a singleton read counted in a >= 2-read
record), foreign_mixed (foreign and host reads in one row: 602274), foreign_only (every read foreign: the price of a
single-contig reference, M28 beyond the copy), allele_misplaced.
Writes <outroot>/stress_near_records.tsv (every reported row) and prints the counts per case and mechanism.
Usage: summarize_stress_near.py <outroot> [run=stress_cpr] [min_support=2]"""
import collections
import csv
import os
import statistics
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

DROPPED = {"repeat", "mixed", "explained", "shared_segment", "partial_operations", "graph_unsupported", "graph_duplicate"}
WINDOW = 3000
TOL = 50


def _mode(xs):
    return statistics.multimode(xs)[0] if xs else None


def load_signals(path):
    by_read = collections.defaultdict(list)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["kind"] in ("CLIP_R", "CLIP_L", "CIGAR_INS", "CIGAR_DEL", "SPLIT_INS", "SPLIT_DEL", "SPLIT_REP"):
                by_read[r["read_id"]].append((r["kind"], int(r["pos"]), int(float(r["end"])) if r.get("end") else None))
    return by_read


def junctions(row, sig):
    """(R-side junction positions, L-side junction positions, CIGAR_INS positions) of the row's own reads near it."""
    s, e = int(row["start"]), int(row["end"] or row["start"])
    r_j, l_j, ins = [], [], []
    for read in row["reads"].split(","):
        for kind, pos, end in sig.get(read, ()):
            if not (s - WINDOW <= pos <= e + WINDOW or (end is not None and s - WINDOW <= end <= e + WINDOW)):
                continue
            if kind == "CLIP_R":
                r_j.append(pos)
            elif kind == "CLIP_L":
                l_j.append(pos)
            elif kind in ("CIGAR_INS", "SPLIT_INS"):
                r_j.append(pos); l_j.append(pos + 1); ins.append(pos)
            elif kind in ("CIGAR_DEL", "SPLIT_DEL", "SPLIT_REP"):
                r_j.append(pos - 1); l_j.append(end + 1)
    return r_j, l_j, ins


def offset(row, r_j, l_j):
    """How far the row's junction(s) lie from the NEAREST junction its reads carry on that side. A row is placed
    right when reads that share its junction carry it; the reads of a row derived from a decomposed replacement
    (M32) also carry the sibling event's junction a few hundred bp away, which is not a misplacement."""
    t, s, e = row["type"], int(row["start"]), int(row["end"] or row["start"])
    near = lambda p, js: min((abs(p - j) for j in js), default=0)
    if t in ("CLIP_R_ONLY",):
        return near(s, r_j)
    if t in ("CLIP_L_ONLY",):
        return near(s, l_j)
    if t in ("INS", "INS_PAIR"):
        return max(near(s, r_j), near(s + 1, l_j))
    if t in ("REP", "REP_PAIR") or t.endswith("DEL"):
        return max(near(s - 1, r_j), near(e + 1, l_j))
    return 0


def main():
    root = sys.argv[1]; run = sys.argv[2] if len(sys.argv) > 2 else "stress_cpr"; min_support = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    calls = collections.defaultdict(list)
    cp = os.path.join(root, f"{run}_calls.tsv")
    if os.path.exists(cp):
        for c in naming.normalize_rows(list(csv.DictReader(open(cp), delimiter="\t"))):
            if c["caller"] == "Finddel":
                calls[c["case"]].append(c)
    out = []
    for case in sorted(os.listdir(root)):
        d = os.path.join(root, case)
        if not os.path.exists(os.path.join(d, "sim.refined.tsv")):
            continue
        truth = list(csv.DictReader(open(os.path.join(d, "truth.tsv")), delimiter="\t"))
        sing = [int(t["start"]) for t in truth if t.get("singleton", "0") == "1"]
        sig = load_signals(os.path.join(d, "sim.signals.tsv"))
        for row in csv.DictReader(open(os.path.join(d, "sim.refined.tsv")), delimiter="\t"):
            if row["refine_status"] in DROPPED or int(row["support"]) < min_support or row["type"] in ("XCTG_LINK",):
                continue
            s, e = int(row["start"]), int(row["end"] or row["start"])
            r_j, l_j, ins = junctions(row, sig)
            reads = row["reads"].split(",")
            foreign = sum(r.startswith(("foreign", "cargoforeign")) for r in reads); single = sum(r.startswith("singleton") for r in reads)
            off = offset(row, r_j, l_j)
            spread = max([max(x) - min(x) for x in (r_j, l_j) if x], default=0)
            at_single = any(abs(s - q) <= TOL or abs(e - q) <= TOL for q in sing)
            allele_off = bool(row["allele"]) and row["type"] == "INS" and bool(ins) and abs(_mode(ins) - s) > TOL
            mech = []
            if row["refine_status"] == "inconsistent":
                mech.append("inconsistent_pass")
            if off > TOL:
                mech.append("position_off")
            if single and int(row["support"]) >= 2:
                mech.append("singleton_in_record")          # a one-read insertion's read counted in a >= 2-read record
            if foreign and foreign == len(reads):
                mech.append("foreign_only")                 # every read of another genome: the single-contig reference's price (M28 beyond the copy)
            elif foreign:
                mech.append("foreign_mixed")                # foreign reads paired or clustered with host reads (2678_C 602274)
            if allele_off:
                mech.append("allele_misplaced")
            pos = s if row["type"] in ("INS", "INS_PAIR", "CLIP_R_ONLY", "CLIP_L_ONLY") else s - 1
            ev = [c for c in calls.get(case, []) if abs(int(c["pos"]) - pos) <= 1 and (c["type"] == "BND") == row["type"].startswith("CLIP")]
            out.append(dict(case=case, type=row["type"], start=s, end=e, size=row["size"], ins_size=row["ins_size"], support=row["support"],
                            allele=row["allele"], refine_status=row["refine_status"], reads_r_junctions=",".join(map(str, sorted(set(r_j)))),
                            reads_l_junctions=",".join(map(str, sorted(set(l_j)))), spread=spread, offset=off, singleton_site=int(at_single),
                            foreign_reads=foreign, singleton_reads=single, eval_status=ev[0]["status"] if ev else "", eval_id=ev[0]["id"] if ev else "",
                            mechanisms=";".join(mech), status=row["status"][:80]))
    with open(os.path.join(root, "stress_near_records.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(out)
    print(f"{len(out)} reported Finddel rows over {len({r['case'] for r in out})} cases -> {os.path.join(root, 'stress_near_records.tsv')}")
    print("\nrows per mechanism (a row may carry several):")
    for m in ("inconsistent_pass", "position_off", "singleton_in_record", "foreign_mixed", "foreign_only", "allele_misplaced"):
        rows = [r for r in out if m in r["mechanisms"].split(";")]
        print(f"  {m:18s} {len(rows):3d}  " + ", ".join(f"{r['case'].split('_')[-1]}:{r['type']}@{r['start']} sup{r['support']} off{r['offset']} [{r['eval_status'] or '-'}]" for r in rows[:12]))
    print("\nrows with any mechanism, by evaluator status:", dict(collections.Counter(r["eval_status"] or "not in VCF" for r in out if r["mechanisms"])))


if __name__ == "__main__":
    main()
