#!/usr/bin/env python
"""Source data of Figure A, "a polymorphic prophage and spacer acquisition against it in one population".

Reads the screen (bench/crispr_prophage_screen.py), the read-level tables (bench/crispr_prophage_reads.py), the audit
tables (bench/audit_records.py, optional) and the Methanoperedens tables of 2026-10-11
(results/borg_mp/shared/exclusion/); writes the CSV files that bench/plot_fig_crispr.py draws.

  fig_crispr_funnel.csv            panel a: the screen as nested counts of genomes
  fig_crispr_enrichment.csv        panel a: polymorphic against fixed spacers matching a polymorphic prophage of their genome
  fig_crispr_enrichment_spacers.csv  one row per spacer behind it
  fig_crispr_cases.csv             one row per featured genome x array: Cas type, leader side and its basis, leader reads,
                             reads with new leader spacers, distinct leader states, distinct new spacers and their
                             targets, identity of the reads over 2 kb of flank outside the array (new against reference
                             state: the same clone or a relative)
  fig_crispr_states.csv            leader-end states, one row per state x spacer position (panels b, c, e)
  fig_crispr_track.csv             panel b: array, cas genes and prophage records of the L. mucosae chromosome
  fig_crispr_pam.csv               panel d: base counts at the 10 positions on each side of the protospacers, per Cas type
  fig_crispr_pam_protospacers.csv  one row per protospacer behind it
  fig_crispr_exclusion.csv         panel f: per array x prophage, reads with a new leader spacer against the prophage, reads
                             with any spacer against it, and the prophage's occupied fraction, with Wilson 95 % intervals
  fig_crispr_prophages.csv         attL / attR / attB / attP reads of every viral record of the featured genomes
  fig_crispr_array_reads.csv       one row per read holding a leader flank (the raw points of b, c, e, f)
  fig_crispr_audit.csv             audit verdict of every record of the featured genomes that was audited
  fig_crispr_array_spacers.csv     panel b: every spacer of the L. mucosae array seen from the leader (the 19 of the assembly
                             in their order, then the new ones): reads carrying it, what it matches
  fig_crispr_scan.csv              the read-level scan of every screened genome with a clean array and a polymorphic prophage
                             (bench/crispr_prophage_scan_summary.py; not drawn): one row per genome x array
  fig_crispr_profile_*.csv         the gain / loss profile of every genome with a clean array (bench/crispr_spacer_profile.py):
                             _arrays one row per array, _events one row per internal event, _environment, _cas_type
  fig_crispr_protospacer_map.csv, fig_crispr_pam_sites.csv, fig_crispr_protospacer_stats.csv, fig_crispr_prophage_genes.csv,
  fig_crispr_spacer_sharing.csv, fig_crispr_spacer_sharing_k.csv, fig_crispr_multi_background.csv, fig_crispr_match_quality.csv,
  fig_crispr_escape_sites.csv, fig_crispr_escape_variants.csv
                             the tables of bench/crispr_protospacer_analysis.py (where on the prophage the spacers come
                             from, sharing between samples, match quality, variable positions of the prophage)
  fig_crispr_phage_fragments.csv   the phage fragments laid out from the protospacer reads of such spacers
                             (bench/crispr_unassembled_phage.py; unassembled_phage/fragments.tsv of the screen)
  fig_crispr_raw_sources.csv       the new spacers without a target in assembled sequence, searched in the raw reads of the
                             sample (bench/crispr_prophage_raw_sources.py): protospacer reads and the element they are
                             a relative of

Usage: python bench/fig_crispr_data.py [--screen DIR] [--out DIR]
"""
import argparse
import collections
import csv
import math
import os
import re

F = "/groups/banfield/projects/multienv/findel"
SCREEN = f"{F}/bench/crispr_prophage_2026-11-16"          # 1,503 genomes; links the 2026-11-15 per-genome results
OUT = f"{F}/bench/figures/fig_crispr_2026-11-16/source_data"
MP = f"{F}/results/borg_mp/shared/exclusion"

ORGANISM = {
    "cow_bioreactor_2_297_C": "Limosilactobacillus mucosae",
    "cow_bioreactor_1_636_C": "Megasphaera elsdenii", "cow_bioreactor_2_601_C": "Megasphaera elsdenii",
    "cow_bioreactor_4_1750_C": "Megasphaera elsdenii", "cow_bioreactor_5_1162_C": "Megasphaera elsdenii",
    "madison_200702a_39_C": "Thiobacillaceae JADJCP01", "madison_200702b_595_C": "Thiobacillaceae JADJCP01",
}
SAMPLE = {"cow_bioreactor_2_297_C": "rumen reactor 2", "cow_bioreactor_1_636_C": "rumen reactor 1",
          "cow_bioreactor_2_601_C": "rumen reactor 2", "cow_bioreactor_4_1750_C": "rumen reactor 4",
          "cow_bioreactor_5_1162_C": "rumen reactor 5", "madison_200702a_39_C": "activated sludge, replicate A",
          "madison_200702b_595_C": "activated sludge, replicate B"}


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, data, fields=None):
    fields = fields or (list(data[0].keys()) if data else ["empty"])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(data)
    print(f"  {os.path.basename(path)}: {len(data)} rows")


def wilson(k, n, z=1.96):
    if n <= 0:
        return float("nan"), float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), min(1.0, c + h)


def fisher(a, b, c, d):
    """Two-sided Fisher exact P and the odds ratio of [[a, b], [c, d]] (log-space hypergeometric, no scipy)."""
    lf = lambda n: math.lgamma(n + 1)
    lp = lambda x: lf(a + b) + lf(c + d) + lf(a + c) + lf(b + d) - lf(a + b + c + d) - lf(x) - lf(a + b - x) \
        - lf(a + c - x) - lf(d - a + x)
    lo, hi = max(0, a - d), min(a + b, a + c)
    p0 = lp(a)
    p = sum(math.exp(lp(x)) for x in range(lo, hi + 1) if lp(x) <= p0 + 1e-9)
    odds = (a * d) / (b * c) if b * c else float("inf")
    return min(1.0, p), odds


def cas_type(pfams):
    p = pfams.lower()
    if "csy" in p:
        return "I-F"
    if "csn2" in p:
        return "II-A"
    if "cas9" in p:
        return "II-C"
    if "csd1" in p or "cas5d" in p:
        return "I-C"
    if "cas6b" in p or "tm1802" in p:
        return "I-B"
    if "csm" in p or "cmr" in p:
        return "III"
    return "no cas gene within 20 kb" if not p.strip() else "untyped"


def parse_order(order):
    """[(label, [targets])] of an `order` / `state` string."""
    out = []
    for tok in order.split():
        m = re.match(r"([an]\d+)(?:\[(.*)\])?$", tok)
        if m:
            out.append((m.group(1), [t for t in (m.group(2) or "").split(";") if t]))
    return out


def main_target(targets):
    """The class a spacer box is coloured by."""
    p = [t[2:] for t in targets if t.startswith("P:")]
    if p:
        return "prophage", p
    if any(t.startswith("F:") for t in targets):
        return "free phage genome of the sample", []
    if any(t.startswith("E:") for t in targets):
        return "other polymorphic record", []
    if "G" in targets:
        return "genome elsewhere", []
    return "no match", []


RAW_P, RAW_C, RAW_O = "relative of a prophage, raw reads only", "other contig of the sample assembly", "raw reads only"


def box_class(targets, label, raw):
    """main_target, and for a new spacer without a target the result of the raw-read search (raw = its row of
    raw_sources.tsv): protospacer reads placed on a polymorphic viral record = a rare relative of that prophage; placed
    on another contig of the sample assembly = an element the first search did not hold (it held the genome, its
    records and the sample's circular phage genomes); placed nowhere = sequence that is in the reads only."""
    cls, recs = main_target(targets)
    if cls == "no match" and raw and int(raw["protospacer_reads"]) > 0:
        if raw["placed_on"].startswith("P:"):
            return RAW_P, [raw["placed_on"][2:]]
        if raw["placed_on"].startswith("E:"):
            return "other polymorphic record", []
        if raw["placed_on"] == "G":
            return "genome elsewhere", []
        if raw["placed_on"].startswith("F:"):
            return "free phage genome of the sample", []
        return (RAW_C if raw.get("assembly_contig") else RAW_O), []
    return cls, recs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--screen", default=SCREEN)
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--n-states", type=int, default=12)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    S, R = a.screen, f"{a.screen}/reads"

    # ---- panel a: the screen
    genomes = rows(f"{S}/genomes.tsv")
    arrays = rows(f"{S}/arrays.tsv")
    clean = {x["array"] for x in arrays if float(x["redundant_fraction"]) <= 0.3}
    g_clean = {x["genome"] for x in arrays if x["array"] in clean}
    arec = [r for r in rows(f"{S}/array_records.tsv") if r["array"] in clean]
    unit = [r for r in arec if r["kind"] in ("spacer_units", "insert_with_spacers")]
    g_unit = {r["genome"] for r in unit}
    targets = {t["target"]: t for t in rows(f"{S}/targets.tsv")}
    viral = {t for t, r in targets.items() if r["viral"] and int(r["seq_len"]) >= 5000}
    g_viral = {targets[t]["genome"] for t in viral}
    hits = [h for h in rows(f"{S}/hits.tsv") if h["target_in_array"] == "0" and h["array"] in clean and h["target"] in viral]
    own = collections.defaultdict(set)
    other = collections.defaultdict(set)
    for h in hits:
        (own if targets[h["target"]]["genome"] == h["spacer_genome"] else other)[h["spacer"]].add(h["target"])
    poly = set()
    for r in unit:
        poly.update(x for x in r["spacers"].split(",") if x)
    g_both = g_unit & g_viral
    g_match = {g for g in g_both if any(s.split("|")[0] == g for s in own)}
    g_poly_match = {s.split("|")[0] for s in own if s in poly} & g_both
    funnel = [dict(step="complete genomes screened", genomes=len(genomes)),
              dict(step="with a CRISPR array", genomes=len(g_clean)),
              dict(step="array with a spacer polymorphism", genomes=len(g_unit)),
              dict(step="and a polymorphic prophage", genomes=len(g_both)),
              dict(step="a spacer matches that prophage", genomes=len(g_match)),
              dict(step="a polymorphic spacer matches it", genomes=len(g_poly_match))]
    write(f"{a.out}/fig_crispr_funnel.csv", funnel)
    sp = rows(f"{S}/spacers.tsv") + rows(f"{S}/spacers_inserted.tsv")
    srows, seen = [], set()
    for s in sp:
        if s["array"] not in clean or s["genome"] not in g_both or s["spacer"] in seen:
            continue
        seen.add(s["spacer"])
        srows.append(dict(spacer=s["spacer"], genome=s["genome"], source=s["source"],
                          polymorphic=int(s["spacer"] in poly), matches_own_prophage=int(s["spacer"] in own),
                          matches_other_genome_prophage=int(s["spacer"] in other)))
    write(f"{a.out}/fig_crispr_enrichment_spacers.csv", srows)
    enr = []
    for col, name in (("matches_own_prophage", "a polymorphic prophage of the same genome"),
                      ("matches_other_genome_prophage", "a polymorphic prophage of another genome")):
        tab = {}
        for cls, lab in ((1, "polymorphic spacers"), (0, "fixed spacers")):
            sub = [r for r in srows if r["polymorphic"] == cls]
            k = sum(r[col] for r in sub)
            p, lo, hi = wilson(k, len(sub))
            tab[cls] = (k, len(sub) - k)
            enr.append(dict(target=name, spacer_class=lab, spacers=len(sub), matching=k, share=round(p, 5),
                            lo=round(lo, 5), hi=round(hi, 5)))
        pval, odds = fisher(tab[1][0], tab[1][1], tab[0][0], tab[0][1])
        for r in enr[-2:]:
            r.update(fisher_p=f"{pval:.3g}", odds_ratio=round(odds, 2))
    write(f"{a.out}/fig_crispr_enrichment.csv", enr)

    # ---- read-level tables of the featured genomes
    cases, states, reads_out, excl, pros, pam_rows, audit, raw_out, arr_sp = [], [], [], [], [], [], [], [], []
    for g, org in ORGANISM.items():
        ori = {o["array"]: o for o in rows(f"{R}/{g}/arrays_oriented.tsv")}
        ar = rows(f"{R}/{g}/array_reads.tsv")
        pr = {p["record"]: p for p in rows(f"{R}/{g}/prophage_states.tsv") if p.get("note", "") == ""}
        raw = {}
        if os.path.exists(f"{R}/{g}/raw_sources.tsv"):
            raw = {(r["array"], r["label"]): r for r in rows(f"{R}/{g}/raw_sources.tsv")}
        for p in pr.values():
            pros.append(dict(genome=g, organism=org, sample=SAMPLE[g], **{k: p[k] for k in (
                "record", "svtype", "pos", "end", "seq_len", "vcf_af", "vcf_support", "graph_af", "homlen", "attL",
                "attR", "attB", "attP_bam", "attP_recruited", "f_occupied", "lo", "hi")}))
        for arr, o in ori.items():
            if not o["leader"]:
                continue
            ctype = cas_type(o["cas_pfam"])
            rs = [r for r in ar if r["array"] == arr and r["side"] == o["leader"]]
            st = collections.Counter()
            new_sp, per_rec_new, per_rec_any = {}, collections.Counter(), collections.Counter()
            n_new = 0
            for r in rs:
                toks = parse_order(r["order"])
                k = int(r["n_new_leader"])
                n_new += k > 0
                st[" ".join(f"{lab}[{';'.join(t)}]" if t else lab for lab, t in toks[:8])] += 1
                for lab, t in toks[:k]:
                    new_sp[lab] = box_class(t, lab, raw.get((arr, lab)))[0]
                lead_recs = {x for lab, t in toks[:k] for x in main_target(t)[1]}
                any_recs = {x for lab, t in toks for x in main_target(t)[1]}
                for x in lead_recs:
                    per_rec_new[x] += 1
                for x in any_recs:
                    per_rec_any[x] += 1
                reads_out.append(dict(genome=g, organism=org, sample=SAMPLE[g], array=arr.split("|")[1], cas_type=ctype,
                                      read=r["read"], flank_identity=r["flank_identity"],
                                      flank2k_identity=r.get("flank2k_identity", ""), spans_array=r["complete"],
                                      n_spacers=r["n_spacers"], n_new_leader=k,
                                      new_leader_against=",".join(sorted(lead_recs)),
                                      any_spacer_against=",".join(sorted(any_recs)), order=r["order"]))
            tcount = collections.Counter(new_sp.values())
            med = lambda v: round(sorted(v)[len(v) // 2], 5) if v else ""
            idn = [float(r["flank2k_identity"]) for r in rs if r.get("flank2k_identity") and int(r["n_new_leader"]) > 0]
            idr = [float(r["flank2k_identity"]) for r in rs if r.get("flank2k_identity") and int(r["n_new_leader"]) == 0]
            cases.append(dict(genome=g, organism=org, sample=SAMPLE[g], array=arr.split("|")[1], cas_type=ctype,
                              n_repeats=o["n_repeats"], repeat=o["repeat"], leader=o["leader"], leader_basis=o["basis"],
                              cas_pfam=o["cas_pfam"], leader_reads=len(rs), reads_with_new_leader_spacers=n_new,
                              distinct_leader_states=len({k for k in st}), distinct_new_spacers=len(new_sp),
                              new_vs_own_prophage=tcount["prophage"],
                              new_vs_free_phage=tcount["free phage genome of the sample"],
                              new_vs_other_record=tcount["other polymorphic record"],
                              new_vs_genome=tcount["genome elsewhere"],
                              new_vs_prophage_relative_raw_reads=tcount[RAW_P],
                              new_vs_other_contig_of_sample=tcount[RAW_C], new_raw_reads_only=tcount[RAW_O],
                              new_no_match=tcount["no match"],
                              flank2k_identity_median_new=med(idn), flank2k_identity_median_reference=med(idr),
                              new_reads_flank_below_0995=sum(x < 0.995 for x in idn), new_reads_with_flank=len(idn)))
            for rank, (state, n) in enumerate(st.most_common(a.n_states), 1):
                for i, (lab, t) in enumerate(parse_order(state), 1):
                    cls, recs = box_class(t, lab, raw.get((arr, lab)))
                    states.append(dict(genome=g, organism=org, sample=SAMPLE[g], array=arr.split("|")[1], cas_type=ctype,
                                       state_rank=rank, reads=n, leader_reads=len(rs), position=i, label=lab,
                                       kind="reference" if lab.startswith("a") else "new", target_class=cls,
                                       prophage=",".join(recs)))
            for (arr2, lab), r in sorted(raw.items()):
                if arr2 == arr:
                    raw_out.append(dict(organism=org, sample=SAMPLE[g], array=arr.split("|")[1], cas_type=ctype,
                                        leading_new_spacer=int(lab in new_sp), **{k: v for k, v in r.items() if k != "array"}))
            if g == "cow_bioreactor_2_297_C":
                # panel b: the whole array from the leader, every spacer with the reads that carry it
                carried, tags = collections.Counter(), collections.defaultdict(set)
                for r in rs:
                    for lab, t in parse_order(r["order"]):
                        carried[lab] += 1
                        tags[lab].update(t)
                seq_of = {}
                for x in rows(f"{R}/{g}/spacer_labels.tsv"):
                    if x["array"] == arr and x["side"] == o["leader"]:
                        seq_of.setdefault(x["label"], x["seq"])
                        tags[x["label"]].update(t for t in x["targets"].split(";") if t)
                n_ref = int(o["n_repeats"]) - 1
                for lab in [f"a{k}" for k in range(1, n_ref + 1)] + sorted((x for x in carried if x.startswith("n")),
                                                                         key=lambda x: -carried[x]):
                    cls, recs = box_class(sorted(tags[lab]), lab, raw.get((arr, lab)))
                    arr_sp.append(dict(genome=g, organism=org, array=arr.split("|")[1], label=lab,
                                       kind="reference" if lab.startswith("a") else "new",
                                       position_from_leader=lab[1:] if lab.startswith("a") else "",
                                       spacer=seq_of.get(lab, ""), leader_reads=len(rs), reads_carrying=carried[lab],
                                       leading_new_spacer=int(lab in new_sp), target_class=cls, prophage=",".join(recs)))
            for rec in sorted(set(per_rec_new) | set(per_rec_any)):
                if rec not in pr:
                    continue
                fn, fnl, fnh = wilson(per_rec_new[rec], len(rs))
                fa, fal, fah = wilson(per_rec_any[rec], len(rs))
                p = pr[rec]
                excl.append(dict(organism=org, sample=SAMPLE[g], genome=g, array=arr.split("|")[1], cas_type=ctype,
                                 prophage=rec, prophage_kb=round(int(p["seq_len"]) / 1000, 1), leader_reads=len(rs),
                                 reads_new_leader_spacer=per_rec_new[rec], f_new=round(fn, 4), f_new_lo=round(fnl, 4),
                                 f_new_hi=round(fnh, 4), reads_any_spacer=per_rec_any[rec], f_any=round(fa, 4),
                                 f_any_lo=round(fal, 4), f_any_hi=round(fah, 4), attL=p["attL"], attR=p["attR"],
                                 attB=p["attB"], f_occupied=p["f_occupied"], f_occupied_lo=p["lo"],
                                 f_occupied_hi=p["hi"], sum_new=round(fn + float(p["f_occupied"]), 4),
                                 sum_any=round(fa + float(p["f_occupied"]), 4),
                                 sum_any_lo=round(fal + float(p["lo"]), 4)))
            seenp = set()
            for p in rows(f"{R}/{g}/protospacers.tsv"):
                key = (p["spacer"], p["start"], p["record"])
                if p["array"] != arr or p["side"] != o["leader"] or (p["spacer"], p["start"]) in seenp:
                    continue
                seenp.add((p["spacer"], p["start"]))
                pam_rows.append(dict(genome=g, organism=org, array=arr.split("|")[1], cas_type=ctype, label=p["label"],
                                     kind="reference" if p["label"].startswith("a") else "new", spacer=p["spacer"],
                                     record=p["record"], start=p["start"], strand=p["strand"], edit=p["edit"],
                                     flank5=p["flank5"], flank3=p["flank3"], gene=p["gene"]))
        ap_ = f"{S}/audit/{g}/audit.tsv"
        if os.path.exists(ap_):
            for r in rows(ap_):
                audit.append(dict(genome=g, organism=org, record=r["id"], svtype=r["svtype"], size=r["size"],
                                  support=r["support"], vcf_af=r["af"], verdict=r["verdict"]))

    # Methanoperedens (2026-10-11 tables, not rerun): one point per sample
    if os.path.exists(f"{MP}/summary.tsv"):
        mp = rows(f"{MP}/summary.tsv")
        print("  Methanoperedens summary columns:", list(mp[0].keys()))
        mreads = rows(f"{MP}/array_reads.tsv")
        for s in mp:
            sample = s.get("sample")
            rs = [r for r in mreads if r["sample"] == sample and r["lineage"] == "a5"]
            if not rs:
                continue
            k_new = sum(1 for r in rs if int(r["new_leader_virus"] or 0) > 0)
            k_any = sum(1 for r in rs if r["virus_any"] == "True")
            fn, fnl, fnh = wilson(k_new, len(rs))
            fa, fal, fah = wilson(k_any, len(rs))
            att = [int(x) for x in re.findall(r"\d+", s.get("attL/attR/attB", s.get("attL_attR_attB", "")))[:3]] \
                if any(k.startswith("attL") for k in s) else []
            if len(att) != 3:
                att = [int(s[k]) for k in ("attL", "attR", "attB") if k in s]
            if len(att) != 3:
                continue
            occ = (att[0] + att[1]) / 2
            fo, fol, foh = wilson(occ, occ + att[2])
            excl.append(dict(organism="Methanoperedens", sample=f"soil, {sample.replace('soil_', '')} cm", genome="44_16",
                             array="a1", cas_type="I-B", prophage="Mp virus provirus", prophage_kb=54.4,
                             leader_reads=len(rs), reads_new_leader_spacer=k_new, f_new=round(fn, 4),
                             f_new_lo=round(fnl, 4), f_new_hi=round(fnh, 4), reads_any_spacer=k_any, f_any=round(fa, 4),
                             f_any_lo=round(fal, 4), f_any_hi=round(fah, 4), attL=att[0], attR=att[1], attB=att[2],
                             f_occupied=round(fo, 4), f_occupied_lo=round(fol, 4), f_occupied_hi=round(foh, 4),
                             sum_new=round(fn + fo, 4), sum_any=round(fa + fo, 4), sum_any_lo=round(fal + fol, 4)))

    write(f"{a.out}/fig_crispr_cases.csv", cases)
    write(f"{a.out}/fig_crispr_states.csv", states)
    write(f"{a.out}/fig_crispr_array_reads.csv", reads_out)
    write(f"{a.out}/fig_crispr_exclusion.csv", excl)
    write(f"{a.out}/fig_crispr_prophages.csv", pros)
    write(f"{a.out}/fig_crispr_pam_protospacers.csv", pam_rows)
    write(f"{a.out}/fig_crispr_audit.csv", audit)
    write(f"{a.out}/fig_crispr_array_spacers.csv", arr_sp)
    write(f"{a.out}/fig_crispr_raw_sources.csv", raw_out)
    if os.path.exists(f"{S}/unassembled_phage/fragments.tsv"):       # bench/crispr_unassembled_phage.py, by hand per case
        write(f"{a.out}/fig_crispr_phage_fragments.csv", rows(f"{S}/unassembled_phage/fragments.tsv"))
    if os.path.exists(f"{S}/reads_all/scan_summary.tsv"):
        write(f"{a.out}/fig_crispr_scan.csv", rows(f"{S}/reads_all/scan_summary.tsv"))
    for sub, names in (("profile", ("profile_arrays", "profile_events", "profile_by_environment", "profile_by_cas_type",
                                    "profile_by_phylum", "profile_by_phylum_environment")),
                       ("protospacers", ("protospacer_map", "pam_sites", "protospacer_stats", "prophage_genes",
                                         "spacer_sharing", "spacer_sharing_k", "multi_background", "match_quality",
                                         "escape_sites", "escape_variants"))):
        for name in names:
            if os.path.exists(f"{S}/{sub}/{name}.tsv"):
                write(f"{a.out}/fig_crispr_{name.replace('_by_', '_')}.csv", rows(f"{S}/{sub}/{name}.tsv"))
    pam = []
    groups = collections.defaultdict(list)
    for p in pam_rows:
        groups[p["cas_type"]].append(p)
    for ctype, ps in sorted(groups.items()):
        uniq = {(p["spacer"], p["flank5"], p["flank3"]): p for p in ps if len(p["flank5"]) == 10 and len(p["flank3"]) == 10}
        for side, key in (("5", "flank5"), ("3", "flank3")):
            for i in range(10):
                c = collections.Counter(p[key][i] for p in uniq.values())
                pam.append(dict(cas_type=ctype, protospacers=len(uniq), side=side,
                                position=(i - 10) if side == "5" else (i + 1), A=c["A"], C=c["C"], G=c["G"], T=c["T"]))
    write(f"{a.out}/fig_crispr_pam.csv", pam)

    # panel b track
    g = "cow_bioreactor_2_297_C"
    track = []
    for o in rows(f"{R}/{g}/arrays_oriented.tsv"):
        track.append(dict(feature="CRISPR array", name=o["array"].split("|")[1], start=o["start"], end=o["end"], value=""))
    for c in rows(f"{R}/{g}/cas_genes.tsv"):
        if re.search(r"cas|csn", c["pfam"], re.I):
            track.append(dict(feature="cas gene", name=c["pfam"], start=c["gene_start"], end=c["gene_end"], value=""))
    for p in rows(f"{R}/{g}/prophage_states.tsv"):
        if p.get("note", "") == "":
            track.append(dict(feature="prophage", name=p["record"], start=p["pos"],
                              end=p["end"] if p["svtype"] == "DEL" else int(p["pos"]) + int(p["seq_len"]),
                              value=p["f_occupied"], svtype=p["svtype"], length=p["seq_len"], lo=p["lo"], hi=p["hi"]))
    glen = sum(int(line.split("\t")[1]) for line in open(next(x["fa"] for x in genomes if x["genome"] == g) + ".fai"))
    track.append(dict(feature="chromosome", name=g, start=1, end=glen, value=""))
    write(f"{a.out}/fig_crispr_track.csv", track, ["feature", "name", "start", "end", "value", "svtype", "length", "lo", "hi"])

    print("\nkey numbers")
    for r in funnel:
        print(f"  {r['genomes']:5d}  {r['step']}")
    for r in enr:
        print(f"  {r['spacer_class']:20s} -> {r['target']}: {r['matching']} / {r['spacers']} = {r['share']:.4f} "
              f"(P {r['fisher_p']}, OR {r['odds_ratio']})")
    for c in cases:
        print(f"  {c['genome']:26s} {c['array']:3s} {c['cas_type']:5s} leader {c['leader']:5s} reads {c['leader_reads']:4d} "
              f"new {c['reads_with_new_leader_spacers']:4d} states {c['distinct_leader_states']:3d} new spacers "
              f"{c['distinct_new_spacers']:3d} (own prophage {c['new_vs_own_prophage']}, free phage {c['new_vs_free_phage']}, "
              f"genome {c['new_vs_genome']}, relative of a prophage in raw reads {c['new_vs_prophage_relative_raw_reads']}, "
              f"other contig of the sample {c['new_vs_other_contig_of_sample']}, other raw reads "
              f"{c['new_raw_reads_only']}, none {c['new_no_match']})")
    for e in excl:
        print(f"  excl {e['organism'][:14]:14s} {e['sample'][:22]:22s} {e['array']:3s} {e['cas_type']:5s} {e['prophage']:18s} "
              f"new {e['reads_new_leader_spacer']:3d}/{e['leader_reads']:3d}={e['f_new']:.3f} any {e['f_any']:.3f} "
              f"occ {float(e['f_occupied']):.3f} sum_new {e['sum_new']:.2f} sum_any {e['sum_any']:.2f}")


if __name__ == "__main__":
    csv.field_size_limit(1 << 30)
    main()
