"""Phage-satellite screen, step 7: the tables of the report (plan 2026-11-09). Reads calls.tsv, evidence.tsv,
elements/clusters.tsv and the SatelliteFinder outputs; writes <root>/report_tables.md (pasted into
ladder/reports/satellite_screen_2026-11-09.md) and <root>/satellite_candidates.tsv (one row per CLUSTER of satellite
calls: the element seen from several genomes / samples is one candidate with its carriers).
usage: python bench/satellite_screen/report.py [--root DIR]
"""
import argparse, collections, csv, os

ap = argparse.ArgumentParser()
ap.add_argument("--root", default="/groups/banfield/projects/multienv/findel/satellites/2026-11-09")
a = ap.parse_args()
S = a.root
SAT = ("satellite", "satellite_helper_composite", "satellite_with_cargo")
ORDER = ["CPR", "DPANN", "human", "phage", "susan_nc", "susan2_nc", "curated_xs", "curated_own", "run2_legacy"]


def species(lineage):
    if not lineage:
        return ""
    parts = [p for p in lineage.split(";") if len(p) > 3]
    for pref in ("s__", "g__", "f__", "o__", "c__", "p__"):
        for p in parts:
            if p.startswith(pref) and len(p) > 3:
                return p[3:]
    return lineage[:40]


def main():
    calls = list(csv.DictReader(open(f"{S}/calls.tsv"), delimiter="\t"))
    ev = {r["element"]: r for r in csv.DictReader(open(f"{S}/evidence.tsv"), delimiter="\t")} if os.path.exists(f"{S}/evidence.tsv") else {}
    out = []
    # table 1: elements and calls per set
    cols = ["satellite", "satellite_helper_composite", "satellite_with_cargo", "satellite_like_unproven", "none"]
    tab = collections.Counter((r["set"], r["call"]) for r in calls)
    n_el = collections.Counter(r["set"] for r in calls)
    n_int = collections.Counter(r["set"] for r in calls if int(r["n_integrase"]) > 0)
    sf = collections.Counter(r["set"] for r in calls if r["satellitefinder"])
    out.append("| set | elements >= 5 kb | with integrase | satellite | composite | with cargo | unproven (1 marker) | SatelliteFinder system |")
    out.append("|---|---|---|---|---|---|---|---|")
    for s in ORDER:
        if n_el[s]:
            out.append(f"| {s} | {n_el[s]} | {n_int[s]} | {tab[(s, 'satellite')]} | {tab[(s, 'satellite_helper_composite')]} | "
                       f"{tab[(s, 'satellite_with_cargo')]} | {tab[(s, 'satellite_like_unproven')]} | {sf[s]} |")
    out.append(f"| all | {len(calls)} | {sum(n_int.values())} | {sum(tab[(s, 'satellite')] for s in ORDER)} | "
               f"{sum(tab[(s, 'satellite_helper_composite')] for s in ORDER)} | {sum(tab[(s, 'satellite_with_cargo')] for s in ORDER)} | "
               f"{sum(tab[(s, 'satellite_like_unproven')] for s in ORDER)} | {sum(sf.values())} |")
    # table 2: candidates by cluster
    sats = [r for r in calls if r["call"] in SAT]
    by_cl = collections.defaultdict(list)
    for r in sats:
        by_cl[r["cluster"]].append(r)
    cand_rows = []
    for cl, mem in sorted(by_cl.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        mem.sort(key=lambda r: -int(r["size"]))
        rep = mem[0]
        allmem = [r for r in calls if r["cluster"] == cl]
        carriers = sorted({f"{r['genome_id'] or r['sample']}" for r in allmem})
        sets = sorted({r["set"] for r in allmem})
        e = ev.get(rep["element"], {})
        circ = max((int(ev[r["element"]]["circle_reads"]) for r in mem if r["element"] in ev), default="")
        tested = sum(int(ev[r["element"]]["reads_tested"]) for r in mem if r["element"] in ev) if ev else ""
        att = max(((int(ev[r["element"]]["att_repeat_start_vs_right"] or 0), int(ev[r["element"]]["att_repeat_left_vs_end"] or 0))
                   for r in mem if r["element"] in ev), default=("", ""))
        cand_rows.append(dict(cluster=cl, representative=rep["element"], sets=";".join(sets), n_records=len(allmem),
                              n_satellite_calls=len(mem), carriers=";".join(carriers), lineage=species(rep["lineage"]),
                              sv_id=rep["sv_id"], svtype=rep["svtype"], size=rep["size"], af=rep["af"], support=rep["support"],
                              call=rep["call"], family=rep["family"], confidence=rep["confidence"],
                              module_core=rep["module_core"], module_span=rep["module_span"],
                              satellitefinder=rep["satellitefinder"], sv_class_before=rep["sv_class"],
                              att_repeat=f"{att[0]}/{att[1]}", trna_at_edge=e.get("trna_at_edge", ""),
                              circle_reads=f"{circ}/{tested}" if ev else "", nearest_provirus=e.get("nearest_provirus", ""),
                              sample_jumbo_phages=e.get("sample_jumbo_phages", ""), notes=rep["notes"]))
    with open(f"{S}/satellite_candidates.tsv", "w") as fh:
        cols2 = list(cand_rows[0].keys()) if cand_rows else []
        fh.write("\t".join(cols2) + "\n")
        for r in cand_rows:
            fh.write("\t".join(str(r[c]) for c in cols2) + "\n")
    out.append("")
    out.append("| cluster | sets | records / carriers | host | representative | size | AF | call | family | core markers | SatelliteFinder | att / tRNA | circle reads | nearest provirus | class before |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in cand_rows:
        host = f"*{r['lineage']}*" if r["lineage"] and r["lineage"][0].isupper() and " " in r["lineage"] else r["lineage"]
        out.append(f"| {r['cluster']} | {r['sets']} | {r['n_records']} / {len(r['carriers'].split(';'))} | {host} | "
                   f"{r['carriers'].split(';')[0]} {r['sv_id']} | {int(r['size']) / 1000:.1f} kb | {r['af']} | {r['call']} | {r['family']} | "
                   f"{r['module_core']} | {r['satellitefinder']} | {r['att_repeat']} / {r['trna_at_edge'] or '-'} | {r['circle_reads']} | "
                   f"{r['nearest_provirus'] or '-'} | {r['sv_class_before']} |")
    # table 3: families
    fam = collections.Counter((r["family"]) for r in sats)
    out.append("")
    out.append("| family | satellite calls (records) | clusters |")
    out.append("|---|---|---|")
    for f, n in fam.most_common():
        out.append(f"| {f} | {n} | {len({r['cluster'] for r in sats if r['family'] == f})} |")
    # the unproven tier, by marker
    unp = [r for r in calls if r["call"] == "satellite_like_unproven"]
    um = collections.Counter(r["module_core"] for r in unp)
    out.append("")
    out.append("| unproven tier: the one core marker | records | clusters |")
    out.append("|---|---|---|")
    for m, n in um.most_common():
        out.append(f"| {m} | {n} | {len({r['cluster'] for r in unp if r['module_core'] == m})} |")
    # SatelliteFinder vs the module rule
    out.append("")
    sf_only = [r for r in calls if r["satellitefinder"] and r["call"] not in SAT]
    both = [r for r in calls if r["satellitefinder"] and r["call"] in SAT]
    rule_only = [r for r in calls if not r["satellitefinder"] and r["call"] in SAT]
    out.append(f"SatelliteFinder vs the module rule: both {len(both)} records, rule only {len(rule_only)}, "
               f"SatelliteFinder only {len(sf_only)} (of which {sum(1 for r in sf_only if r['call'] == 'satellite_like_unproven')} unproven, "
               f"{sum(1 for r in sf_only if r['call'] == 'none')} none).")
    big = [r for r in calls if int(r["size"]) > 20000 and int(r["n_integrase"]) > 0 and r["module_core"]]
    out.append(f"Elements > 20 kb with an integrase and >= 1 marker: {len(big)}; satellite calls among them "
               f"{sum(1 for r in big if r['call'] in SAT)}, SatelliteFinder systems among them {sum(1 for r in big if r['satellitefinder'])}.")
    open(f"{S}/report_tables.md", "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
