#!/usr/bin/env python
"""How many of the elements carry a biosynthetic gene cluster (shuai 2026-11-18: "我们找到的元件里面，多少带有BGC？").

Elements = the non-redundant elements of Figure 2 (panel_b_events.csv: set == survey, element_rep == 1; an element = a complete
InDel >= 500 bp with a mobility gene inside, one per sequence cluster), the set of bench/element_amg_stats.py. antiSMASH 7.1.0 ran
on release/indel_mobility_gene_2026-11-16_sides/context.fna (every record = 5 kb left host flank + element + 5 kb right host
flank, scripts/run_element_bgc_slurm.sh) in three detection passes: loose (--cb-knownclusters, the full run), relaxed and strict
(--minimal, detection only). The flanks are there so that a cluster next to an element is not taken for cargo.

Definitions. All coordinates written are 1-based closed on the ELEMENT axis (1 = first base of the element, flank positions are
<= 0 or > element_len, the convention of context_genes.tsv); antiSMASH locations are 0-based half-open on the context axis, the
element being [left_flank, left_flank + element_len) there.
  tier      of a loose protocluster: strict if the strict run has a protocluster of the same product on the same record whose core
            overlaps this core; else relaxed (same test on the relaxed run); else loose
  core CDS  CDS features with gene_kind containing "biosynthetic" (not "biosynthetic-additional") that overlap the protocluster's
            core_location; counted as n_core_in_element (wholly inside the element), n_core_in_flank (wholly outside),
            n_core_crossing (spans an element boundary). A protocluster without any such CDS is classed by its core_location
            span instead (inside = carried, disjoint = flank_only, else split) and has n_core = 0
  class     carried   = all core CDS inside the element
            flank_only = no core CDS inside or crossing the element (flag element_inside_core_span = 1 when the element interval
                         lies within the core_location span: the InDel sits between core genes of a host cluster)
            split     = everything else (the element holds or cuts part of the core, the rest is in a flank)
  carries a BGC: an element with >= 1 `carried` protocluster. Three nested answers, since the loose rules (saccharide,
            fatty_acid, ...) are not secondary-metabolite BGCs in the strict sense: carried at any tier (loose), carried at
            relaxed-or-strict, carried at strict. `split` and `flank_only` are host clusters hit or bordered by the InDel, not
            cargo, and are reported separately.
  KnownClusterBlast hit: of the region holding the protocluster, the top-ranked MIBiG cluster; similarity % = genes hit /
            number of genes of that MIBiG cluster (the antiSMASH definition), blank when the JSON does not give the gene count.

Output in <out dir>: element_bgc_protoclusters.tsv (one row per loose protocluster of any record), element_bgc_elements.tsv (one
row per non-redundant element), element_bgc_summary.tsv (counts overall and by sv_class, mobility gene, host group, habitat,
element length, product), element_bgc_all_records.tsv (the three answers on every record of the release, not deduplicated),
run.log (the printed summary). Fails loudly (missing chunk list, exit 1) unless --partial.
usage: python bench/element_bgc_stats.py <out dir> [--antismash <dir>] [--partial]     (env finddel)
"""
import argparse
import collections
import csv
import json
import os
import re
import sys

ROOT = "/groups/banfield/projects/multienv/findel"
EV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures/paper_final/fig2_indel_landscape/source_data/panel_b_events.csv")
IE = f"{ROOT}/release/indel_mobility_gene_2026-11-16_sides"
NCHUNK = 48
TIERS = ("loose", "relaxed", "strict")
TIER_RANK = {"loose": 0, "relaxed": 1, "strict": 2}
KC = "antismash.modules.clusterblast"
csv.field_size_limit(10 ** 9)


def tsv(fn, delim="\t"):
    return list(csv.DictReader(open(fn), delimiter=delim))


def span(loc):
    """(start, end) 0-based half-open of an antiSMASH location string: '[a:b]', '[a:b](+)', 'join{[a:b](+), [c:d](+)}', '[<a:>b]'."""
    pairs = [(int(a), int(b)) for a, b in re.findall(r"(\d+):[<>]?(\d+)", loc.replace("<", "").replace(">", ""))]
    if not pairs:
        raise ValueError(f"unparsable location {loc!r}")
    return min(a for a, _ in pairs), max(b for _, b in pairs)


def overlap(a, b):
    return a[0] < b[1] and b[0] < a[1]


def q1(qual, key, default=""):
    v = qual.get(key, [default])
    return v[0] if isinstance(v, list) and v else (default if isinstance(v, list) else v)


def best_hit(rec, region_number):
    """Top-ranked KnownClusterBlast hit of a region: dict(accession, description, type, hits, similarity) or {}."""
    try:
        res = rec["modules"][KC]["knowncluster"]["results"]
    except KeyError:
        return {}
    for r in res:
        if r.get("region_number") == region_number and r.get("ranking"):
            cl, sc = r["ranking"][0][0], r["ranking"][0][1]
            hits = sc.get("hits") if isinstance(sc, dict) else None
            ng = None
            for k in ("proteins", "genes"):
                if isinstance(cl.get(k), (list, dict)):
                    ng = len(cl[k])
            for k in ("protein_count", "gene_count", "n_proteins"):
                if isinstance(cl.get(k), int):
                    ng = cl[k]
            sim = f"{100 * hits / ng:.0f}" if hits is not None and ng else ""
            return dict(accession=cl.get("accession", ""), description=cl.get("description", ""), type=cl.get("cluster_type", ""),
                        hits=hits if hits is not None else "", similarity=sim)
    return {}


def parse_json(fn, full):
    """rec id -> list of protoclusters (dict: n, product, category, core, loc, contig_edge, region_number, region_products, cds_core,
    hit). full=False (relaxed / strict): only product and core."""
    out = {}
    for rec in json.load(open(fn))["records"]:
        feats = rec["features"]
        regions = [(span(f["location"]), q1(f["qualifiers"], "region_number"), f["qualifiers"].get("product", [])) for f in feats if f["type"] == "region"]
        cds = [(span(f["location"]), f["qualifiers"].get("locus_tag", [""])[0]) for f in feats
               if full and f["type"] == "CDS" and "biosynthetic" in f["qualifiers"].get("gene_kind", [])]
        pcs = []
        for f in feats:
            if f["type"] != "protocluster":
                continue
            q = f["qualifiers"]
            core = span(q1(q, "core_location") or f["location"])
            d = dict(n=q1(q, "protocluster_number"), product=q1(q, "product"), category=q1(q, "category"), core=core, loc=span(f["location"]),
                     contig_edge=q1(q, "contig_edge"))
            if full:
                d["cds_core"] = [c for c, _ in cds if overlap(c, core)]
                reg = [r for r in regions if r[0][0] <= d["loc"][0] and d["loc"][1] <= r[0][1]]
                d["region_number"] = int(reg[0][1]) if reg else None
                d["region_products"] = "; ".join(reg[0][2]) if reg else ""
                d["hit"] = best_hit(rec, d["region_number"]) if reg else {}
            pcs.append(d)
        out[rec["id"]] = pcs
    return out


def fasta_ids(fn):
    return {l[1:].split()[0] for l in open(fn) if l.startswith(">")}


def classify(pc, L, E):
    """(n_in, n_flank, n_cross, class, element_inside_core_span) for a loose protocluster; element = [L, L + E)."""
    el = (L, L + E)
    n_in = n_fl = n_x = 0
    for c in pc["cds_core"]:
        if el[0] <= c[0] and c[1] <= el[1]:
            n_in += 1
        elif overlap(c, el):
            n_x += 1
        else:
            n_fl += 1
    if pc["cds_core"]:
        cls = "carried" if n_fl == 0 and n_x == 0 else ("flank_only" if n_in == 0 and n_x == 0 else "split")
    else:
        core = pc["core"]
        cls = "carried" if el[0] <= core[0] and core[1] <= el[1] else ("flank_only" if not overlap(core, el) else "split")
    inside = int(core_contains(pc["core"], el)) if cls == "flank_only" else ""
    return n_in, n_fl, n_x, cls, inside


def core_contains(core, el):
    return core[0] <= el[0] and el[1] <= core[1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--antismash", default=f"{ROOT}/release/element_bgc_2026-11-18/work/antismash")
    ap.add_argument("--partial", action="store_true", help="parse the chunks that exist, warn instead of failing")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    meta = {r["rec"]: r for r in tsv(f"{IE}/context_meta.tsv")}
    recs = {r["rec"]: r for r in tsv(f"{IE}/records.tsv")}
    uid2rec = {(r["record_uid"], r["side"]): k for k, r in recs.items()}

    # 1. completeness: every chunk x tier JSON must exist and hold exactly the records of its chunk FASTA
    missing, bad, present = [], [], {t: [] for t in TIERS}
    seen = {t: set() for t in TIERS}
    for i in range(NCHUNK):
        b = f"chunk_{i:03d}"
        ids = fasta_ids(f"{a.antismash}/chunks/{b}.fna") if os.path.exists(f"{a.antismash}/chunks/{b}.fna") else None
        for t in TIERS:
            fn = f"{a.antismash}/{t}/{b}/{b}.json"
            if not os.path.exists(fn):
                missing.append(f"{t}/{b}")
            else:
                present[t].append((b, fn, ids))
    if missing:
        print(f"MISSING {len(missing)} of {NCHUNK * len(TIERS)} antiSMASH JSON files: {' '.join(missing)}", file=sys.stderr)
        if not a.partial:
            sys.exit(1)
    # 2. parse
    loose, other = {}, {"relaxed": {}, "strict": {}}
    for t in TIERS:
        for b, fn, ids in present[t]:
            got = parse_json(fn, t == "loose")
            if ids is not None and set(got) != ids:
                bad.append(f"{t}/{b}: {len(ids - set(got))} FASTA records absent from the JSON, {len(set(got) - ids)} extra")
            (loose if t == "loose" else other[t]).update(got)
            seen[t] |= set(got)
    absent = {t: len(set(meta) - seen[t]) for t in TIERS}
    if bad or any(absent.values()):
        print("RECORD CHECK:", bad[:10], absent, file=sys.stderr)
        if not a.partial:
            sys.exit(1)

    # 3. protoclusters
    prows = []
    bykey = collections.defaultdict(list)  # rec -> rows
    for rec, pcs in loose.items():
        m = meta.get(rec)
        if m is None:
            continue
        L, E = int(m["left_flank"]), int(m["element_len"])
        for pc in pcs:
            tier = "loose"
            for t in ("strict", "relaxed"):
                if any(o["product"] == pc["product"] and overlap(o["core"], pc["core"]) for o in other[t].get(rec, [])):
                    tier = t
                    break
            n_in, n_fl, n_x, cls, inside = classify(pc, L, E)
            h = pc["hit"]
            row = dict(rec=rec, record_uid=recs[rec]["record_uid"], side=recs[rec]["side"], protocluster=pc["n"], product=pc["product"], category=pc["category"],
                       tier=tier, protocluster_start=pc["loc"][0] - L + 1, protocluster_end=pc["loc"][1] - L, core_start=pc["core"][0] - L + 1,
                       core_end=pc["core"][1] - L, element_len=E, n_core_cds=len(pc["cds_core"]), n_core_in_element=n_in, n_core_in_flank=n_fl,
                       n_core_crossing=n_x, location_class=cls, element_inside_core_span=inside, contig_edge=pc["contig_edge"],
                       region_products=pc["region_products"], mibig_accession=h.get("accession", ""), mibig_description=h.get("description", ""),
                       mibig_type=h.get("type", ""), mibig_genes_hit=h.get("hits", ""), mibig_similarity_pct=h.get("similarity", ""))
            prows.append(row)
            bykey[rec].append(row)

    def write(fn, rows):
        with open(f"{a.out}/{fn}", "w") as fo:
            w = csv.DictWriter(fo, list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write("element_bgc_protoclusters.tsv", prows or [dict(rec="")])

    def answers(rows):
        """carried at loose / relaxed-or-strict / strict, split, flank_only for the protocluster rows of one record."""
        car = [r for r in rows if r["location_class"] == "carried"]
        return dict(n_carried=len(car), n_carried_relaxed=sum(r["tier"] != "loose" for r in car), n_carried_strict=sum(r["tier"] == "strict" for r in car),
                    n_split=sum(r["location_class"] == "split" for r in rows), n_flank_only=sum(r["location_class"] == "flank_only" for r in rows))

    # 4. elements
    events = tsv(EV, ",")
    reps = [e for e in events if e["set"] == "survey" and e["element_rep"] == "1"]
    erows = []
    for e in reps:
        rec = uid2rec[(e["record_uid"], e["side"])]
        rows = bykey.get(rec, [])
        ans = answers(rows)
        car = [r for r in rows if r["location_class"] == "carried"]
        best = max(car, key=lambda r: TIER_RANK[r["tier"]])["tier"] if car else ""
        hits = [r for r in car if r["mibig_accession"]]
        top = max(hits, key=lambda r: float(r["mibig_similarity_pct"] or 0)) if hits else {}
        erows.append(dict(element=e["element"], rec=rec, record_uid=e["record_uid"], side=e["side"], dataset=e["dataset"], habitat=e["habitat"],
                          host_group=e["host_group"], tax_phylum=recs[rec]["tax_phylum"], type=e["type"], sv_class=recs[rec]["findel_sv_class"] or "not annotated",
                          carrier=recs[rec]["carrier"], element_bp=e["element_bp"], mobility_gene=e["mobility_gene"], **ans, best_tier_carried=best,
                          products_carried="; ".join(sorted({r["product"] for r in car})),
                          mibig_accession=top.get("mibig_accession", ""), mibig_description=top.get("mibig_description", ""),
                          mibig_similarity_pct=top.get("mibig_similarity_pct", "")))
    write("element_bgc_elements.tsv", erows)

    def line(by, level, rs):
        n = len(rs)
        c = [sum(int(r[k]) > 0 for r in rs) for k in ("n_carried", "n_carried_relaxed", "n_carried_strict", "n_split", "n_flank_only")]
        return dict(by=by, level=level, elements=n, carried_any_tier=c[0], pct_any=f"{100 * c[0] / n:.1f}", carried_relaxed_or_strict=c[1],
                    pct_relaxed=f"{100 * c[1] / n:.1f}", carried_strict=c[2], pct_strict=f"{100 * c[2] / n:.1f}", with_split=c[3],
                    with_flank_only=c[4], median_bp=sorted(int(r["element_bp"]) for r in rs)[n // 2])

    summ = [line("all", "all non-redundant elements", erows)]
    for by in ("sv_class", "mobility_gene", "host_group", "habitat"):
        g = collections.defaultdict(list)
        for r in erows:
            g[r[by]].append(r)
        summ += [line(by, k, v) for k, v in sorted(g.items(), key=lambda kv: -len(kv[1]))]
    for lo, hi in ((0, 2000), (2000, 5000), (5000, 10000), (10000, 20000), (20000, 50000), (50000, 10 ** 9)):
        rs = [r for r in erows if lo <= int(r["element_bp"]) < hi]
        if rs:
            summ.append(line("element_bp", f"<2 kb" if lo == 0 else (f">={lo // 1000} kb" if hi == 10 ** 9 else f"{lo // 1000}-{hi // 1000} kb"), rs))
    el_rec = {r["rec"]: r for r in erows}
    prod = collections.defaultdict(lambda: collections.defaultdict(set))  # product -> kind -> elements
    for rec, rows in bykey.items():
        if rec not in el_rec:
            continue
        for r in rows:
            p = prod[r["product"]]
            if r["location_class"] == "carried":
                p["carried"].add(rec)
                if r["tier"] != "loose":
                    p["relaxed"].add(rec)
                if r["tier"] == "strict":
                    p["strict"].add(rec)
            else:
                p[r["location_class"]].add(rec)
    n = len(erows)
    for p, d in sorted(prod.items(), key=lambda kv: -len(kv[1]["carried"])):
        summ.append(dict(by="product", level=p, elements=n, carried_any_tier=len(d["carried"]), pct_any=f"{100 * len(d['carried']) / n:.1f}",
                         carried_relaxed_or_strict=len(d["relaxed"]), pct_relaxed=f"{100 * len(d['relaxed']) / n:.1f}", carried_strict=len(d["strict"]),
                         pct_strict=f"{100 * len(d['strict']) / n:.1f}", with_split=len(d["split"]), with_flank_only=len(d["flank_only"]), median_bp=""))
    write("element_bgc_summary.tsv", summ)

    # 5. every record of the release
    allr = []
    for name, sel in (("all records of the release", lambda r: True), ("survey genomes (dataset not phage / mock / isolate)", lambda r: r["dataset"] not in ("phage", "mock", "isolate")),
                      ("phage genomes (dataset phage)", lambda r: r["dataset"] == "phage")):
        rs = [k for k in meta if k in recs and sel(recs[k])]
        an = [answers(bykey.get(k, [])) for k in rs]
        allr.append(dict(set=name, records=len(rs), records_in_json=sum(k in loose for k in rs), carried_any_tier=sum(x["n_carried"] > 0 for x in an),
                         pct_any=f"{100 * sum(x['n_carried'] > 0 for x in an) / max(1, len(rs)):.1f}",
                         carried_relaxed_or_strict=sum(x["n_carried_relaxed"] > 0 for x in an), carried_strict=sum(x["n_carried_strict"] > 0 for x in an),
                         with_split=sum(x["n_split"] > 0 for x in an), with_flank_only=sum(x["n_flank_only"] > 0 for x in an)))
    write("element_bgc_all_records.tsv", allr)

    buf = []
    for fn in ("element_bgc_summary.tsv", "element_bgc_all_records.tsv"):
        buf += [f"== {a.out}/{fn}", open(f"{a.out}/{fn}").read()]
    cls = collections.Counter((r["tier"], r["location_class"]) for r in prows)
    buf.append(f"protoclusters: {len(prows)} in {len(loose)} parsed records | by (tier, class): {dict(sorted(cls.items()))}")
    if missing:
        buf.append(f"PARTIAL: {len(missing)} of {NCHUNK * len(TIERS)} JSON files missing, numbers cover {len(loose)} loose records only")
    text = "\n".join(buf)
    print(text)
    open(f"{a.out}/run.log", "w").write(text + "\n")


main()
