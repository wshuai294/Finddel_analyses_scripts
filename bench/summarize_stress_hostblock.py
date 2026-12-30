#!/usr/bin/env python3
"""The host-block set (bench/run_stress_cpr.sh HOSTBLOCK=1; simulate_is_family.py --host-block, 2026-10-05): insertions
whose insert CARRIES A COPY OF HOST SEQUENCE (a block), eight architectures (hostblock.tsv column `arch`):
  copy_paste (H1)             [block] pasted far away                       novel_element_block (H2)  [novel][IS copy][block] (M72S, 108_C)
  block_novel (H3)            [block][novel]                                element_adjacent_block (H4) [IS copy][host right after it]
  tandem_dup_extra (H5)       [block][novel] right after the block (3751_L) two_copy_excision (H6)    copy A of a two-copy element excised (M76)
  deletion_plus_variant (H7)  a deletion + a host-copy insertion past its far breakpoint in the same cells (2526_L, must STAY)
  inverted (H8)               H2 pasted inverted
What the aligner does with every one: the block is placed on its source copy and the junction block end -> target is a
host-host adjacency (FP_CATALOG M72 / M74-M77, DESIGN.md "Bounded blocks"). Scored per architecture:
  (1) per caller, the evaluator's status of every host-block truth event (TP / partial / imprecise / mistyped / FN);
  (2) Finddel only, per event: the FALSE records the geometry can make - a DEL / INV / DUP / REP between a block edge and
      the target (`src_tgt`, the M72 record), any other non-TP record at the block's source edges (`stray_src`, the
      M77 shape), a DISPERSED_DUP / TRANSLOCATION link at a two-copy element (H6, M76), the deletion of an H7 pair
      removed or rewritten as an insertion at its near breakpoint (`del_removed`, option 1b's price), an H5 event
      written as a DUP or BND only; and for TP insertions FILTER, CLOSURE, SVCLASS and the ALT identity to the truth.
Writes <outroot>/<run>_hostblock_events.tsv (one row per host-block event x caller: the source data) and prints the
tables. Usage: summarize_stress_hostblock.py <outroot> [run=stress_cpr]"""
import collections
import csv
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

csv.field_size_limit(sys.maxsize)
TOL = 1000          # a breakpoint "at" a block edge / target: junction noise plus the aligner's placement inside a copy
ARCHES = ["copy_paste", "novel_element_block", "block_novel", "element_adjacent_block", "tandem_dup_extra",
          "two_copy_excision", "deletion_plus_variant", "deletion_plus_variant_copy", "inverted"]
STATUSES = ["TP", "partial", "imprecise", "mistyped", "FN"]


def hb_events(case_dir):
    rows = list(csv.DictReader(open(os.path.join(case_dir, "hostblock.tsv")), delimiter="\t"))
    for r in rows:
        for k in ("pos", "end", "size", "block_start", "block_end", "block_len"):
            r[k] = int(r[k])
    return rows


def truth_seqs(case_dir):
    out = {}
    for r in csv.DictReader(open(os.path.join(case_dir, "truth.tsv")), delimiter="\t"):
        out[(r["type"], int(r["start"]), int(r["end"]))] = r["seq"].upper()
    return out


def finddel_records(vcf):
    recs = {}
    if not os.path.exists(vcf):
        return recs
    for line in open(vcf):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = {}
        for kv in f[7].split(";"):
            k, _, v = kv.partition("=")
            info[k] = v if _ else "1"
        recs[f[2]] = dict(pos=int(f[1]), filter=f[6], info=info, ref=f[3], alt=f[4])
    return recs


def alt_identity(rec, truth):
    """1 - edits / max length between the record's inserted bases and the truth's (forward; the simulator's inverted
    pastes are written as the pasted strand already)."""
    if rec is None or not truth or rec["alt"].startswith("<") or len(rec["ref"]) != 1:
        return ""
    import edlib
    ins = rec["alt"][1:].upper()
    if not ins:
        return ""
    d = edlib.align(ins, truth, mode="NW", task="distance")["editDistance"]
    return round(1 - d / max(len(ins), len(truth)), 4)


def near(x, y, tol=TOL):
    return abs(x - y) <= tol


def main():
    root = sys.argv[1]
    run = sys.argv[2] if len(sys.argv) > 2 else "stress_cpr"
    matches = naming.normalize_rows(list(csv.DictReader(open(os.path.join(root, f"{run}_matches.tsv")), delimiter="\t")))
    calls = naming.normalize_rows(list(csv.DictReader(open(os.path.join(root, f"{run}_calls.tsv")), delimiter="\t")))
    man = list(csv.DictReader(open(os.path.join(root, "manifest.tsv")), delimiter="\t"))
    case_dir = {os.path.basename(m["case_dir"].rstrip("/")): m["case_dir"] for m in man}
    callers = sorted({m["caller"] for m in matches})
    by_case = collections.defaultdict(list)
    for m in matches:
        by_case[m["case"]].append(m)
    calls_by_case = collections.defaultdict(list)
    for c in calls:
        calls_by_case[c["case"]].append(c)
    out_rows = []
    for case, d in sorted(case_dir.items()):
        if not os.path.exists(os.path.join(d, "hostblock.tsv")):
            continue
        evs = hb_events(d)
        seqs = truth_seqs(d)
        recs = finddel_records(naming.find_vcf(os.path.join(d, "sim")))
        fcalls = [c for c in calls_by_case[case] if c["caller"] == "Finddel"]
        pairs = {}            # H7: deletion pos -> its copy event
        for e in evs:
            if e["arch"] == "deletion_plus_variant_copy":
                pairs[e["extra"].split("_")[-1]] = e
        for e in evs:
            key = (e["type"], e["pos"], e["end"])
            bs, be, tgt = e["block_start"], e["block_end"], e["pos"]
            for caller in callers:
                m = next((m for m in by_case[case] if m["caller"] == caller and m["type"] == e["type"]
                          and int(m["start"]) == e["pos"] and int(m["end"]) == e["end"]), None)
                row = dict(case=case, caller=caller, arch=e["arch"], type=e["type"], pos=e["pos"], end=e["end"], size=e["size"],
                           block_start=bs, block_end=be, block_len=e["block_len"], strand=e["strand"], extra=e["extra"],
                           cells=e["cells"], af=e["af"], status=m["status"] if m else "FN", call_id=m["call_id"] if m else "",
                           call_type=m["call_type"] if m else "", call_size=m["call_size"] if m else "",
                           filter="", closure="", svclass="", event="", alt_identity="", src_tgt="", src_tgt_ids="",
                           stray_src="", stray_ids="", del_removed="", ins_at_near_bp="", as_dup="", as_bnd="")
                if caller == "Finddel":
                    rec = recs.get(row["call_id"]) if row["call_id"] else None
                    if rec is not None:
                        row["filter"] = rec["filter"]; row["closure"] = rec["info"].get("CLOSURE", "")
                        row["svclass"] = rec["info"].get("SVCLASS", ""); row["event"] = rec["info"].get("EVENT", "")
                        if e["type"] == "INS":
                            row["alt_identity"] = alt_identity(rec, seqs.get(key, ""))
                    others = [c for c in fcalls if c["status"] != "TP" and c["id"] != row["call_id"]]
                    # (a) the M72 record: a two-sided DEL / INV / DUP / REP between a block edge and the target
                    st = []
                    for c in others:
                        if c["type"] not in ("DEL", "INV", "DUP", "REP") or c["has_size"] != "True":
                            continue
                        p, q = int(c["pos"]), int(c["end"])
                        at_block = lambda x: near(x, bs - 1) or near(x, bs) or near(x, be) or near(x, be + 1)
                        at_tgt = lambda x: near(x, tgt) or near(x, tgt + 1)
                        if e["arch"] == "two_copy_excision":
                            # the M76 shape: a link / insertion at copy A naming the host as its source
                            continue
                        if (at_block(p) and at_tgt(q)) or (at_block(q) and at_tgt(p)):
                            st.append(c)
                    if e["arch"] == "two_copy_excision":
                        for c in others:
                            rec_c = recs.get(c["id"])
                            if rec_c is None:
                                continue
                            if rec_c["info"].get("SVCLASS") in ("DISPERSED_DUP", "TRANSLOCATION") and (near(int(c["pos"]), bs - 1) or near(int(c["pos"]), be) or near(int(c["end"]), bs - 1) or near(int(c["end"]), be)):
                                st.append(c)
                    row["src_tgt"] = len(st); row["src_tgt_ids"] = ",".join(f"{c['type']}:{c['pos']}-{c['end']}:{c['size']}" for c in st)
                    # (b) stray records at the block's source edges (M77): anything non-TP there that is not (a)
                    stray = [c for c in others if c not in st and e["arch"] not in ("tandem_dup_extra", "two_copy_excision", "deletion_plus_variant")
                             and (near(int(c["pos"]), bs - 1) or near(int(c["pos"]), be) or near(int(c["end"]), bs - 1) or near(int(c["end"]), be))]
                    row["stray_src"] = len(stray); row["stray_ids"] = ",".join(f"{c['type']}:{c['pos']}:{c['id']}" for c in stray)
                    if e["arch"] == "deletion_plus_variant":
                        row["del_removed"] = int(row["status"] != "TP")
                        d1 = e["pos"]
                        row["ins_at_near_bp"] = ",".join(f"{c['type']}:{c['pos']}:{c['id']}" for c in fcalls
                                                         if c["type"] in ("INS", "BND") and near(int(c["pos"]), d1 - 1, 50) and c["id"] != row["call_id"])
                    if e["arch"] == "tandem_dup_extra" and row["status"] != "TP":
                        row["as_dup"] = int(any(c["type"] == "DUP" and near(int(c["pos"]), bs, 60) and near(int(c["end"]), be, 60) for c in fcalls))
                        row["as_bnd"] = int(any(c["type"] == "BND" and (near(int(c["pos"]), be, 60) or near(int(c["pos"]), bs - 1, 60)) for c in fcalls))
                out_rows.append(row)
    cols = list(out_rows[0].keys()) if out_rows else []
    with open(os.path.join(root, f"{run}_hostblock_events.tsv"), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(out_rows)

    # ---- table 1: status per caller x architecture
    print("Host-block set: truth events by architecture and caller (TP = right type and size within 50 bp; partial = BND / LOWER_BOUND there)")
    for caller in callers:
        print(f"\n{caller}")
        print(f"  {'arch':28s} {'n':>3s} " + " ".join(f"{s:>9s}" for s in STATUSES) + "   recall")
        for arch in ARCHES:
            rs = [r for r in out_rows if r["caller"] == caller and r["arch"] == arch]
            if not rs:
                continue
            cnt = collections.Counter(r["status"] for r in rs)
            print(f"  {arch:28s} {len(rs):3d} " + " ".join(f"{cnt.get(s, 0):9d}" for s in STATUSES) + f"   {cnt.get('TP', 0) / len(rs):.3f}")
        rs = [r for r in out_rows if r["caller"] == caller]
        cnt = collections.Counter(r["status"] for r in rs)
        print(f"  {'all':28s} {len(rs):3d} " + " ".join(f"{cnt.get(s, 0):9d}" for s in STATUSES) + f"   {cnt.get('TP', 0) / max(len(rs), 1):.3f}")

    # ---- table 2: Finddel's false records of the geometry
    fr = [r for r in out_rows if r["caller"] == "Finddel"]
    print("\nFinddel, the false records the geometry makes (events with >= 1 such record / n):")
    print(f"  {'arch':28s} {'n':>3s} {'src_tgt':>8s} {'stray_src':>10s} {'del_removed':>12s} {'as_dup':>7s} {'as_bnd':>7s}   median ALT id   closures of the TP records")
    for arch in ARCHES:
        rs = [r for r in fr if r["arch"] == arch]
        if not rs:
            continue
        ids = sorted(float(r["alt_identity"]) for r in rs if r["alt_identity"] != "")
        med = f"{ids[len(ids) // 2]:.4f}" if ids else "-"
        clo = collections.Counter(r["closure"] or (r["filter"] if r["status"] in ("TP", "partial") else "") for r in rs if r["status"] in ("TP", "partial"))
        print(f"  {arch:28s} {len(rs):3d} {sum(1 for r in rs if r['src_tgt'] not in ('', 0)):8d} {sum(1 for r in rs if r['stray_src'] not in ('', 0)):10d} "
              f"{sum(1 for r in rs if r['del_removed'] == 1):12d} {sum(1 for r in rs if r['as_dup'] == 1):7d} {sum(1 for r in rs if r['as_bnd'] == 1):7d}   {med:>13s}   "
              + ", ".join(f"{k}:{v}" for k, v in sorted(clo.items())))
    print("\nFinddel, every src_tgt record (the M72 / M76 record beside the truth event):")
    for r in fr:
        if r["src_tgt"] not in ("", 0):
            print(f"  {r['case']} {r['arch']:24s} {r['type']} {r['pos']} block {r['block_start']}-{r['block_end']} ({r['block_len']} bp, af {r['af']}): status {r['status']}; records {r['src_tgt_ids']}")
    print("\nFinddel, every stray record at a block's source edges:")
    for r in fr:
        if r["stray_src"] not in ("", 0):
            print(f"  {r['case']} {r['arch']:24s} {r['type']} {r['pos']} block {r['block_start']}-{r['block_end']}: {r['stray_ids']}")
    print("\nFinddel, the H7 pairs (the deletion must stay):")
    for r in fr:
        if r["arch"] == "deletion_plus_variant":
            print(f"  {r['case']} DEL {r['pos']}-{r['end']} ({r['size']} bp, af {r['af']}, variant {r['block_len']} bp past END): status {r['status']}"
                  + (f", records at the near breakpoint: {r['ins_at_near_bp']}" if r["ins_at_near_bp"] else ""))
    # context: all false Finddel records of the cases
    print("\nFinddel, all non-TP records per case (context; the set's base events make some of them):")
    for case in sorted(case_dir):
        fc = [c for c in calls_by_case[case] if c["caller"] == "Finddel"]
        cnt = collections.Counter(c["status"] for c in fc)
        big = [c for c in fc if c["status"] in ("FP", "mistyped", "duplicate") and c["has_size"] == "True" and int(c["size"]) >= 50000]
        print(f"  {case}: {len(fc)} records, " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items()))
              + (f"; false records >= 50 kb: " + ", ".join(f"{c['type']}:{c['pos']}-{c['end']}:{c['size']}" for c in big) if big else "; no false record >= 50 kb"))
    print(f"\nwrote {root}/{run}_hostblock_events.tsv ({len(out_rows)} rows)")


if __name__ == "__main__":
    main()
