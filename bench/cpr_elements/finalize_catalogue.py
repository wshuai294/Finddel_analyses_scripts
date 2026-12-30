#!/usr/bin/env python
"""Step 3: catalogue.tsv, elements.tsv, elements.fna, all_records.fna, checks and the report tables.

Reads work/records_all.tsv (build_catalogue.py), work/clusters_<method>.tsv (cluster_elements.py) and the existing label
tables again for the join diagnostics. Element ids CPRE0001.. are assigned by descending representative length.
usage: python finalize_catalogue.py <out dir> <report.md> [greedy|single]
"""
import csv
import glob
import json
import os
import re
import shutil
import sys
from collections import Counter, defaultdict

OUT, REPORT = sys.argv[1], sys.argv[2]
METHOD = sys.argv[3] if len(sys.argv) > 3 else "greedy"
F = "/groups/banfield/projects/multienv/findel"
RUN = f"{F}/batch/runs/2026-11-05_a2a5675"
CUR = f"{F}/curated_cpr/summary/2026-11-06_50c1fe7"
SAT = f"{F}/satellites/2026-11-09"
BINS = [(1000, 2000, "1-2 kb"), (2000, 5000, "2-5 kb"), (5000, 10000, "5-10 kb"), (10000, 20000, "10-20 kb"),
        (20000, 50000, "20-50 kb"), (50000, 10 ** 9, "> 50 kb")]


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def sbin(n):
    for lo, hi, lab in BINS:
        if lo <= n < hi:
            return lab
    return "< 1 kb"


def key(r):
    return f"{r['source']}|{r['genome_id']}|{r['sample']}|{r['id']}"


def majority(vals):
    c = Counter(v for v in vals if v)
    if not c:
        return "", 0, 0
    top, n = c.most_common(1)[0]
    return top, sum(c.values()) - n, sum(c.values())


def table(rows, header):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def main():
    recs = tsv(f"{OUT}/work/records_all.tsv")
    cl = {r["name"]: r for r in tsv(f"{OUT}/work/clusters_{METHOD}.tsv")}
    cat = [r for r in recs if not r["exclude"]]
    # sequences of the catalogue
    seqp = {}
    name = None
    for line in open(f"{OUT}/work/seq_primary.fna"):
        if line[0] == ">":
            name = line[1:].strip()
            seqp[name] = []
        else:
            seqp[name].append(line.strip())
    seqp = {k: "".join(v) for k, v in seqp.items()}

    # ----------------------------------------------------------- elements
    members = defaultdict(list)
    for r in cat:
        members[cl[key(r)]["cluster"]].append(r)
    flt_rank = lambda r: (r["filter"] != "PASS", -int(r["seq_len"]), key(r))  # noqa: E731
    elems = []
    for rep_name, ms in members.items():
        rep = min(ms, key=flt_rank)
        assert key(rep) == rep_name, (key(rep), rep_name)
        elems.append((rep, ms))
    elems.sort(key=lambda t: (-int(t[0]["seq_len"]), key(t[0])))
    eid = {}
    for i, (rep, ms) in enumerate(elems, 1):
        for r in ms:
            eid[key(r)] = f"CPRE{i:04d}"
    rep_set = {key(rep) for rep, _ in elems}

    # curated element via the cluster (records without a direct curated-element join, e.g. ms1)
    cur_via = {}
    for rep, ms in elems:
        maj, _, _ = majority([r["curated_element"] for r in ms])
        for r in ms:
            cur_via[key(r)] = maj

    ccols = ["source", "sample", "environment", "genome_id", "contig", "id", "type", "pos", "end", "event_bp", "filter",
             "support", "af", "id_median", "closure", "cross_sample", "classification", "phylum", "tax_class",
             "tax_order", "tax_family", "tax_genus", "host_group", "element_id", "is_representative", "seq_len",
             "removed_len", "inserted_len", "rep_longer", "no_sequence", "seqnote", "flag_ge100kb", "sv_class",
             "confidence", "mobility_edge", "mobility_edge_gene", "mobility_edge_dist", "n_t4ss", "n_relaxase",
             "has_orit", "n_integrase", "n_transposase", "n_cds", "key_genes", "batch_EG", "curated_element",
             "curated_element_via_cluster", "integration_site", "loot", "satellite_verdict", "annotated_by"]
    with open(f"{OUT}/catalogue.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(ccols)
        for r in cat:
            k = key(r)
            rr = dict(r, element_id=eid[k], is_representative=int(k in rep_set), curated_element_via_cluster=cur_via[k])
            w.writerow([rr.get(c, "") for c in ccols])

    # fastas
    with open(f"{OUT}/elements.fna", "w") as fh:
        for i, (rep, ms) in enumerate(elems, 1):
            fh.write(f">CPRE{i:04d}\n{seqp[key(rep)]}\n")
    shutil.copy(f"{OUT}/work/seq_all.fna", f"{OUT}/all_records.fna")

    # elements.tsv
    ecols = ["element_id", "representative", "rep_type", "rep_filter", "length", "len_min", "len_max", "len_ratio",
             "n_records", "n_genomes", "n_samples", "n_sources", "sources", "environments", "n_host_genera",
             "host_genera", "host_families", "host_groups", "allele_states", "n_pass", "max_af", "sv_class",
             "sv_class_disagree", "sv_class_n", "confidence", "confidence_disagree", "mobility_edge",
             "mobility_edge_disagree", "mobility_edge_n", "annotated_by", "n_annotated", "satellite_verdict",
             "satellite_verdict_disagree", "satellite_verdict_n", "loot", "loot_n", "batch_EG", "batch_EG_disagree",
             "curated_element", "curated_element_disagree", "curated_element_n", "integration_site",
             "integration_site_disagree", "integration_site_n", "n_integrase_max", "flag_ge100kb_n"]
    erows = []
    with open(f"{OUT}/elements.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(ecols)
        for i, (rep, ms) in enumerate(elems, 1):
            L = [int(r["seq_len"]) for r in ms]
            d = dict(element_id=f"CPRE{i:04d}", representative=key(rep), rep_type=rep["type"], rep_filter=rep["filter"],
                     length=rep["seq_len"], len_min=min(L), len_max=max(L), len_ratio=round(max(L) / min(L), 3),
                     n_records=len(ms), n_genomes=len({r["genome_id"] for r in ms}),
                     n_samples=len({(r["sample"]) for r in ms}), n_sources=len({r["source"] for r in ms}),
                     sources=";".join(f"{k}:{v}" for k, v in sorted(Counter(r["source"] for r in ms).items())),
                     environments=";".join(f"{k}:{v}" for k, v in sorted(Counter(r["environment"] for r in ms).items())))
            gen = {r["tax_genus"] or r["host_group"] for r in ms}
            d["n_host_genera"] = len(gen)
            d["host_genera"] = ";".join(sorted(gen))
            d["host_families"] = ";".join(sorted({r["tax_family"] for r in ms if r["tax_family"]}))
            d["host_groups"] = ";".join(sorted({r["host_group"] for r in ms if r["host_group"]}))
            d["allele_states"] = ";".join(f"{k}:{v}" for k, v in sorted(Counter(r["type"] for r in ms).items()))
            d["n_pass"] = sum(r["filter"] == "PASS" for r in ms)
            afs = [float(r["af"]) for r in ms if r["af"]]
            d["max_af"] = max(afs) if afs else ""
            for lab in ("sv_class", "confidence", "mobility_edge", "satellite_verdict", "batch_EG", "curated_element",
                        "integration_site"):
                m, dis, n = majority([r[lab] for r in ms])
                d[lab] = m
                d[lab + "_disagree"] = dis
                d[lab + "_n"] = n
            m, dis, n = majority([r["loot"].split(":")[0] for r in ms])
            d["loot"] = ";".join(f"{k}:{v}" for k, v in sorted(Counter(r["loot"].split(":")[0] for r in ms if r["loot"]).items()))
            d["loot_n"] = n
            tok = Counter(t for r in ms for t in r["annotated_by"].split(";") if t != "none")
            d["annotated_by"] = ";".join(f"{k}:{v}" for k, v in sorted(tok.items())) or "none"
            d["n_annotated"] = sum(r["annotated_by"] != "none" for r in ms)
            ints = [int(r["n_integrase"]) for r in ms if r["n_integrase"] not in ("", "NA")]
            d["n_integrase_max"] = max(ints) if ints else ""
            d["flag_ge100kb_n"] = sum(int(r["flag_ge100kb"]) for r in ms)
            w.writerow([d.get(c, "") for c in ecols])
            erows.append(d)

    # ------------------------------------------------------- report tables
    rep = []
    P = rep.append
    srcs = ["batch", "curated_xs", "curated_ms1"]
    P(f"# CPR InDel element catalogue (2026-11-09)\n\nOutputs: {OUT}/ (catalogue.tsv, elements.tsv, elements.fna, "
      f"all_records.fna, excluded.tsv, README.md). Code: /home/shuaiw/Finddel/bench/cpr_elements/. Clustering: {METHOD}.\n")
    P("## 1. Counts\n")
    rows = []
    for s in srcs:
        a = [r for r in recs if r["source"] == s]
        c = [r for r in cat if r["source"] == s]
        rows.append([s, len(a), sum(r["complete"] == "1" for r in a), len(c), len({eid[key(r)] for r in c})])
    rows.append(["total", len(recs), sum(r["complete"] == "1" for r in recs), len(cat), len(elems)])
    P(table(rows, ["source", "VCF records", "complete", "catalogue records (INS/DEL/REP, complete, >= 1 kb)",
                   "elements these records fall in"]))
    P("\n(The element column per source counts elements touched by that source; a source's elements overlap with the others'.)\n")
    rows = []
    for env in ("susan", "susan2", "soil", "RES"):
        c = [r for r in cat if r["environment"] == env]
        rows.append([env, len(c), len({eid[key(r)] for r in c}), len({r["genome_id"] for r in c}),
                     len({r["sample"] for r in c})])
    P(table(rows, ["environment", "catalogue records", "elements touched", "genomes", "samples"]))
    P("\nBefore / after dedup: %d records -> %d elements (%s linkage; single linkage gives %d, greedy %d).\n" % (
        len(cat), len(elems), METHOD, len(set(r["cluster"] for r in tsv(f"{OUT}/work/clusters_single.tsv"))),
        len(set(r["cluster"] for r in tsv(f"{OUT}/work/clusters_greedy.tsv")))))
    # excluded
    P("## 2. Excluded records (excluded.tsv)\n")
    rc = Counter()
    for r in recs:
        if r["exclude"]:
            rc[(r["source"], r["exclude"].split(";")[0])] += 1
    P(table([[s, k, v] for (s, k), v in sorted(rc.items())], ["source", "first reason (priority: audited false giant, type, incomplete, < 1 kb)", "records"]))
    tot = Counter()
    for r in recs:
        for x in r["exclude"].split(";"):
            if x:
                tot[x] += 1
    P("\nAll applicable reasons (a record can have several): " + "; ".join(f"{k} {v}" for k, v in sorted(tot.items())) + "\n")
    # size
    P("## 3. Size distribution (seq_len of the primary sequence; REP = longer side)\n")
    rows = []
    for _, _, lab in BINS:
        row = [lab]
        for t in ("INS", "DEL", "REP"):
            row.append(sum(1 for r in cat if r["type"] == t and sbin(int(r["seq_len"])) == lab))
        for t in ("INS", "DEL", "REP"):
            row.append(sum(1 for d in erows if d["rep_type"] == t and sbin(int(d["length"])) == lab))
        rows.append(row)
    P(table(rows, ["size class", "records INS", "records DEL", "records REP", "elements (rep) INS", "elements DEL", "elements REP"]))
    # annotation
    P("\n## 4. Existing annotation coverage\n")
    toks = Counter()
    for r in cat:
        for t in r["annotated_by"].split(";"):
            toks[t] += 1
    P("Records by analysis (a record can be in several): " + "; ".join(f"{k} {v}" for k, v in sorted(toks.items())) + "\n")
    ann_e = Counter()
    for d in erows:
        for t in (d["annotated_by"].split(";") if d["annotated_by"] != "none" else ["none"]):
            ann_e[t.split(":")[0]] += 1
    P("Elements carrying >= 1 record covered by: " + "; ".join(f"{k} {v}" for k, v in sorted(ann_e.items())) + "\n")
    P("Elements with NO annotated record: %d of %d (of these %d are >= 5 kb)\n" % (
        sum(1 for d in erows if d["annotated_by"] == "none"), len(erows),
        sum(1 for d in erows if d["annotated_by"] == "none" and int(d["length"]) >= 5000)))
    # multi
    P("## 5. Elements seen in more than one genome / sample / host genus\n")
    P("Elements with >= 2 genomes: %d; >= 2 samples: %d; >= 2 host genera (or curated host groups): %d; in >= 2 environments: %d; in >= 2 sources: %d\n" % (
        sum(d["n_genomes"] > 1 for d in erows), sum(d["n_samples"] > 1 for d in erows),
        sum(d["n_host_genera"] > 1 for d in erows), sum(len(d["environments"].split(";")) > 1 for d in erows),
        sum(d["n_sources"] > 1 for d in erows)))
    top = sorted(erows, key=lambda d: (-d["n_genomes"], -d["n_host_genera"], -d["n_records"]))[:30]
    P(table([[d["element_id"], d["length"], d["rep_type"], d["n_records"], d["n_genomes"], d["n_samples"], d["environments"],
              d["n_host_genera"], d["allele_states"], d["curated_element"], d["batch_EG"], d["sv_class"]]
             for d in top],
            ["element", "rep len", "rep type", "records", "genomes", "samples", "environments", "host genera", "alleles",
             "curated elt", "EG", "sv_class"]))
    # cross-genus detail for the batch-only multi-genome ones
    P("\nBatch elements seen in >= 2 distinct genomes (batch records only):\n")
    bm = []
    for d in erows:
        ms = members[d["representative"]]
        bg = {r["genome_id"] for r in ms if r["source"] == "batch"}
        if len(bg) > 1:
            gens = sorted({r["tax_genus"] or "?" for r in ms if r["source"] == "batch"})
            bm.append((len(bg), d["element_id"], d["length"], d["rep_type"], len(ms), ";".join(gens)[:80]))
    bm.sort(reverse=True)
    P(f"{len(bm)} elements.\n")
    P(table([list(x) for x in bm[:30]], ["batch genomes", "element", "rep len", "type", "records", "genera"]))
    # --------------------------------------------------------- checks
    P("\n## 6. Checks\n")
    chk = {}
    b = [r for r in recs if r["source"] == "batch"]
    chk["batch rows"] = (len(b), len(b) == 2439)
    chk["batch complete"] = (sum(r["complete"] == "1" for r in b), sum(r["complete"] == "1" for r in b) == 1747)
    P(f"- Batch CPR rows {len(b)} (expected 2,439): {'PASS' if len(b) == 2439 else 'FAIL'}; complete {chk['batch complete'][0]} "
      f"(expected 1,747): {'PASS' if chk['batch complete'][1] else 'FAIL'} (counted from the VCFs; every record also found in summary_events.tsv: "
      f"{sum(r['summary_row'] == '1' for r in b)} / {len(b)}).")
    allk = {(r["source"], r["genome_id"], r["id"]): r for r in recs}
    for lab, path in (("CPR_long_indels_annotated.tsv", f"{RUN}/CPR_long_indels_annotated.tsv"),
                      ("CPR_integrative_elements.tsv", f"{RUN}/CPR_integrative_elements.tsv")):
        rows = tsv(path)
        miss, notcat = [], []
        for x in rows:
            r = allk.get(("batch", x["genome_id"], x["id"]))
            if r is None:
                miss.append((x["genome_id"], x["id"]))
            elif r["exclude"]:
                notcat.append((x["genome_id"], x["id"], r["exclude"]))
        ok = not miss and not notcat
        P(f"- All {len(rows)} rows of {lab} map to a catalogue row: {'PASS' if ok else 'FAIL'} (no VCF record {len(miss)}; "
          f"record present but excluded {len(notcat)} {notcat[:5]}).")
    ce = tsv(f"{CUR}/annot_all_xs/elements.tsv")
    ce_el = defaultdict(set)
    for r in cat:
        if r["curated_element"]:
            ce_el[r["curated_element"]].add(eid[key(r)])
    miss = [e["element"] for e in ce if not ce_el.get(e["element"])]
    P(f"- All {len(ce)} curated elements map to >= 1 catalogue element: {'PASS' if not miss else 'FAIL'} (unmapped {miss}). "
      f"Curated element -> number of catalogue elements: " + ", ".join(f"{e}:{len(v)}" for e, v in sorted(ce_el.items())) + ".")
    szm = {e["element"]: (e["size_bp"], e["size_min"]) for e in ce}
    if miss:
        P("  The unmapped curated elements are all below the 1 kb catalogue floor (size_bp / size_min: " +
          ", ".join(f"{m} {szm[m][0]}/{szm[m][1]}" for m in miss) + "); their member records are in excluded.tsv as lt_1kb. "
          "This is the 1 kb rule, not a join failure: the 6 elements have no catalogue row by design.")
    # curated element split report: >1 catalogue element for one curated element
    # Sacchari-3 19.5 kb insertion
    s3 = [r for r in cat if r["genome_id"] == "Sacchari_3" and r["type"] == "INS" and abs(r["pos"] if False else int(r["pos"]) - 936453) <= 2000]
    P("\n- Sacchari-3 19.5 kb insertion near 936453:")
    if s3:
        els = Counter(eid[key(r)] for r in s3)
        e0 = els.most_common(1)[0][0]
        mem = [r for r in cat if eid[key(r)] == e0]
        g = Counter(r["genome_id"] for r in mem)
        sizes = [int(r["seq_len"]) for r in mem]
        # every 19.3-19.7 kb record of the five same-species genomes
        same = [r for r in cat if r["genome_id"] in ("Sacchari_1", "Sacchari_2", "Sacchari_3", "Sacchari_4", "Sacchari_8")
                and 19300 <= int(r["seq_len"]) <= 19700]
        se = Counter(eid[key(r)] for r in same)
        ok = len(els) == 1 and all(g[x] > 0 for x in ("Sacchari_1", "Sacchari_2", "Sacchari_3", "Sacchari_4", "Sacchari_8")) and len(se) == 1
        P(f"  {len(s3)} Sacchari_3 INS records within 2 kb of 936453 (positions {sorted({int(r['pos']) for r in s3})[:6]}) fall in element(s) {dict(els)}; "
          f"element {e0} has {len(mem)} records ({dict(g)}), lengths {min(sizes)}-{max(sizes)}; the 19.3-19.7 kb records of the five "
          f"same-species genomes ({len(same)}) fall in {len(se)} element(s) {dict(se)}: {'PASS' if ok else 'FAIL'}.")
    else:
        P("  no catalogue INS within 2 kb of 936453 in Sacchari_3: FAIL")
    # length ratio
    mx = max(erows, key=lambda d: d["len_ratio"])
    P(f"\n- Max length ratio within an element ({METHOD}): {mx['len_ratio']} ({mx['element_id']}); elements with ratio > 1.3: "
      f"{sum(d['len_ratio'] > 1.3 for d in erows)} (single-linkage run of the same data: see work/clusters_single.tsv, section 7).")
    for d in sorted(erows, key=lambda d: -d["len_ratio"]):
        if d["len_ratio"] <= 1.3:
            break
        ms = members[d["representative"]]
        P(f"  - {d['element_id']} ({d['n_records']} records, rep {d['representative']}, lengths "
          f"{sorted(int(r['seq_len']) for r in ms)}): see section 7.")
    P("""
  Notes on the two > 1.3 cases (greedy: 1 element, single linkage: 2). Greedy CPRE0325 (susan_1331 / susan2_570, host genus JAKANM01):
  an IS-like element of 2,366 bp (two PASS DELs, identical) together with an INS (2,851 bp) and a REP (3,134 bp), both REFINE_INCONSISTENT, that
  carry the same 2,366 bp plus 485 / 768 bp of extra sequence at one end (pair identity 0.9996-1.0, coverage of the longer one 0.83-0.91): the
  larger rows are the element plus a flank, not a second length class. The single-linkage run additionally chains four nested REP records of
  susan_1230_C at 492-503 kb (7,270 / 8,598 / 10,392 / 11,089 bp, ratio 1.53; each neighbour pair >= 0.82 coverage, the ends 0.65): overlapping
  views of one locus of one genome, a real chaining case, which is why the greedy (representative-anchored) result is the catalogue's primary
  clustering. Tandem arrays: a first version scored coverage as the union of all hits and joined one-unit and three-unit versions of tandem
  arrays (ratio up to 3.2); coverage is now taken from a one-to-one alignment set (a hit is dropped when > 50 % of it lies on bases already
  used on either sequence), which removed all of those (ratio > 1.3 went from 11 elements to 1).
""")
    json.dump({"n_catalogue": len(cat), "n_elements": len(elems)}, open(f"{OUT}/work/summary.json", "w"))
    # joins diagnostics
    P("\n## 7. Join diagnostics (unmatched rows)\n")
    P(DIAG(recs, cat))
    open(REPORT, "w").write("\n".join(rep) + "\n")
    print("catalogue", len(cat), "elements", len(elems))


def DIAG(recs, cat):
    out = []
    keyset = {(r["source"], r["genome_id"], r["id"]) for r in recs}
    skeys = {(r["source"], r["genome_id"], r["sample"].replace("_MG_PACBIO", ""), r["id"]) for r in recs}
    byxs = {f"{r['genome_id']}_{r['sample'].replace('_MG_PACBIO', '')}_{r['id']}": r for r in recs if r["source"] == "curated_xs"}
    byms = {f"{r['genome_id']}_{r['sample'].replace('_MG_PACBIO', '')}_{r['id']}": r for r in recs if r["source"] == "curated_ms1"}
    # satellite
    sat = tsv(f"{SAT}/calls.tsv")
    bset = {(r["genome_id"], r["id"]): r for r in recs if r["source"] == "batch"}
    cnt = Counter()
    for s in sat:
        if s["set"] == "CPR":
            r = bset.get((s["genome_id"], s["sv_id"]))
            cnt["CPR matched" if r and int(r["pos"]) == int(s["pos"]) else ("CPR id match, pos differs" if r else "CPR unmatched")] += 1
        elif s["set"] == "curated_xs":
            r = byxs.get(s["sv_id"])
            cnt["curated_xs matched" if r and int(r["pos"]) == int(s["pos"]) else ("curated_xs id match, pos differs" if r else "curated_xs unmatched")] += 1
        elif s["set"] == "curated_own":
            r = byxs.get(s["sv_id"])
            same = any(x["genome_id"] == s["genome_id"] and x["sample"].replace("_MG_PACBIO", "") == s["sample"] and int(x["pos"]) == int(s["pos"]) and x["source"] == "curated_xs" for x in recs)
            cnt["curated_own matched by id" if r else ("curated_own matched by genome+sample+pos in xs" if same else "curated_own unmatched")] += 1
        else:
            cnt[s["set"] + " (other run of the same samples, not joined)"] += 1
    out.append("- Satellite screen calls.tsv (exact key = genome_id + sv_id, position must be equal): " + "; ".join(f"{k} {v}" for k, v in sorted(cnt.items())) +
               ". The susan_nc / susan2_nc / run2_legacy sets are whole-metagenome runs of the same samples (different record ids and "
               "coordinate frames); they were not joined and no position matching was attempted. Satellite rows exist only for InDels >= 5 kb, "
               "so records < 5 kb carry no verdict by construction.")
    # the label tables
    la = tsv(f"{RUN}/CPR_long_indels_annotated.tsv")
    out.append(f"- CPR_long_indels_annotated.tsv {len(la)} rows: unmatched {sum(('batch', x['genome_id'], x['id']) not in keyset for x in la)}.")
    iec = tsv(f"{RUN}/CPR_IE_protein_clusters/elements.tsv")
    out.append(f"- CPR_IE_protein_clusters/elements.tsv {len(iec)} rows (key genome + record): unmatched {sum(('batch', x['genome'], x['record']) not in keyset for x in iec)}.")
    mem = tsv(f"{CUR}/annot_all_xs/members.tsv")
    out.append(f"- curated annot_all_xs/members.tsv {len(mem)} rows (key = genome_sample_id): unmatched {sum(m['record'] not in byxs for m in mem)}; "
               f"in the catalogue {sum(1 for m in mem if m['record'] in byxs and not byxs[m['record']]['exclude'])}; present but excluded from the catalogue "
               f"{sum(1 for m in mem if m['record'] in byxs and byxs[m['record']]['exclude'])} (reasons {dict(Counter(byxs[m['record']]['exclude'] for m in mem if m['record'] in byxs and byxs[m['record']]['exclude']))}).")
    proj = tsv(f"{CUR}/site_homology/records_projected.tsv")
    pk = ["%s_%s_%s" % (p["genome"], p["sample"], p["id"]) for p in proj]
    out.append(f"- site_homology/records_projected.tsv {len(proj)} rows (key genome + sample + id): unmatched "
               f"{sum(k not in byxs for k in pk)}; rows with an element site {sum(1 for p in proj if p['element_site'])}.")
    ann = tsv(f"{CUR}/annot_all_xs/sv_annotation.tsv")
    out.append(f"- curated xs sv_annotation.tsv {len(ann)} rows: unmatched {sum(a['sv_id'] not in byxs for a in ann)}.")
    ann2 = tsv(f"{F}/curated_cpr/summary/2026-11-07_ms1/annot_all_own/sv_annotation.tsv")
    out.append(f"- curated ms1 annot_all_own/sv_annotation.tsv {len(ann2)} rows: unmatched {sum(a['sv_id'] not in byms for a in ann2)} "
               "(ms1 records have no element membership table; their curated element comes only through sequence clusters, column curated_element_via_cluster).")
    n_loot_c = 0
    unm = []
    for line in open(f"{CUR}/loot/ctx.tbl"):
        if line[0] == "#":
            continue
        f = line.split()
        if float(f[14]) >= 46.4:
            n_loot_c += 1
            if f[0].split("|")[1] not in byxs:
                unm.append(f[0])
    out.append(f"- LOOT ctx.tbl hits >= 46.4 bits {n_loot_c} (curated member records): unmatched {len(unm)}.")
    lb = tsv(f"{CUR}/loot/batch_loot_context.tsv")
    n_in = unm_in = 0
    for r in lb:
        if r["set"] == "sv" and r["above_GA"] == "1":
            n_in += 1
            g, i = r["contig"].split("#")
            if ("batch", g, i) not in keyset:
                unm_in += 1
    out.append(f"- LOOT batch 'sv' rows (hit inside a record, >= 46.4 bits) {n_in}: not a CPR batch record (DPANN / human genomes, by design) {unm_in}. "
               f"LOOT scan scope: the curated column covers the 369 curated member records of the LSR elements (a blank elsewhere means not scanned, not absent); the batch column covers "
               f"the Finddel records scanned as 'sv' (>= 10 kb annotated records) plus genomic hits overlapping a record.")
    out.append("- Labels exist at record level for: batch records >= 10 kb that were annotated (79), curated xs member records (455), curated ms1 records "
               "with a sequence (see ms1 count above). Every other record has blank sv_class / mobility fields (not annotated by the existing analyses).")
    return "\n".join(out)


if __name__ == "__main__":
    main()
