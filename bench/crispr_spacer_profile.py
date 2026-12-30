#!/usr/bin/env python
"""Spacer gain and loss inside populations, over every genome that went through bench/crispr_prophage_reads.py.

One read holding the leader flank of an array = the array of one cell, read from the leader (labels a1, a2, ... = the
spacers of the assembly from the leader, n<k> = a spacer the assembly lacks).

LEADER END (gain). New spacers enter at the leader, so cells that gained different spacers differ in their leader-most
spacer. Measured without the assembly: the leader-most spacer of every read.
  modal share            share of the reads with the commonest leader-most spacer
  first_spacer_diversity 1 - sum p_i^2 (the chance that two cells differ in their leader-most spacer)
  first_spacers_per_30   distinct leader-most spacers expected in 30 reads (rarefaction)
  has_gain               the minor states together hold >= --min-class-reads reads and >= --min-fraction of the reads
(a deletion of exactly the leader-most spacers would look the same in one sample).

INSIDE THE ARRAY (loss). Differences that leader-end addition cannot make, read against the assembly:
  gap           two spacers of the assembly side by side in a read that are not neighbours in the assembly (a_x a_y)
  extra         new spacers between two neighbours of the assembly (a_x n.. a_x+1): spacers the assembled lineage lacks
  replacement   new spacers between two non-neighbours (a_x n.. a_y); one for one is NOT counted (a variant or an error)
Each event is judged among the reads that cover it (they show a spacer of the assembly at or before a_x and one at or
after a_y): carriers against non-carriers.
  polymorphic   both states hold >= --min-class-reads reads and >= --min-fraction of the covering reads
  fixed         carriers >= --min-class-reads and the assembled state is not polymorphic by that rule: the reads agree
                with each other against the assembly (a consensus error, an array the reads walk differently, or an
                assembled state too rare to count). Reported, never counted as dynamics.
  has_internal  the array has >= 1 polymorphic internal event

An array is evaluable with >= --min-reads leader reads. The minor-state rule (3 reads and 10 %) is one frequency floor
for every array whatever its depth, and it is symmetric: an assembly that holds a rare state does not hide the
polymorphism (the first version asked for 10 to 90 % of the reads to differ from the assembly and so discarded the
arrays whose every cell carries another leader spacer: hot springs, sludge).

TRAILER END. crispr_prophage_reads.py reads every array from both flanks. The reads of the other flank give the same
measures for the trailer-most spacer (trailer_* columns: the oldest spacer, expected to be one and the same in every
cell) and the internal events of the trailer half (profile_events.tsv, side = trailer, positions turned into the
leader's numbering). has_internal stays the call of the leader-side reads; has_internal_trailer_side is given beside it.

Same clone or a relative: the identity of each read over up to 2 kb of flank outside the array. A class is "in the
clone" when the median of the minor-state reads is >= 0.998 or within 0.001 of the median of the others; otherwise
the differing reads are a related strain mapped onto the genome (strain diversity, older divergence).
Controls: the categories isolate (pure cultures) and mock (a mock community of isolates).

Writes into --out: profile_arrays.tsv (one row per genome x array with a leader side), profile_events.tsv (one row per
internal event with >= 2 carriers), profile_by_environment.tsv, profile_by_cas_type.tsv,
profile_by_phylum.tsv and profile_by_phylum_environment.tsv (natural samples: without the isolates and the mock
community).

Usage: python bench/crispr_spacer_profile.py --screen DIR --dirs DIR/reads_all DIR/reads --out DIR/profile
"""
import argparse
import collections
import csv
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_prophage_screen import tsv_rows, write_tsv  # noqa: E402
from fig_crispr_data import cas_type  # noqa: E402

TOK = re.compile(r"([an])(\d+)(?:\[(.*)\])?$")


def parse(order):
    """[(kind, number, [targets])] of an order string."""
    out = []
    for tok in order.split():
        m = TOK.match(tok)
        if m:
            out.append((m.group(1), int(m.group(2)), [t for t in (m.group(3) or "").split(";") if t]))
    return out


def internal_events(toks):
    """[(class, x, y, n_new_between)] between spacers of the assembly in one read."""
    events = []
    prev, between = None, 0
    for kind, num, _ in toks:
        if kind == "n":
            between += 1
            continue
        if prev is not None:
            if num == prev + 1 and between:
                events.append(("extra", prev, num, between))
            elif num > prev + 1 and not between:
                events.append(("gap", prev, num, 0))
            elif num > prev + 1 and between and not (num - prev - 1 == 1 and between == 1):
                events.append(("replacement", prev, num, between))
        prev, between = num, 0
    return events


def target_class(tags):
    for prefix, name in (("P:", "own polymorphic prophage"), ("F:", "phage genome of the sample"),
                         ("E:", "other polymorphic record")):
        if any(t.startswith(prefix) for t in tags):
            return name
    return "genome elsewhere" if "G" in tags else "no match in assembled sequence"


def rarefy(counts, k):
    """Expected number of distinct classes in k draws without replacement."""
    n = sum(counts)
    if n < k:
        return ""
    return round(sum(1 - math.comb(n - c, k) / math.comb(n, k) for c in counts), 2)


CONTROLS = ("isolate", "mock")          # categories that are no natural community
# Libraries made with a PCR step (the SMART primer is left on >= 10 % of the reads; counted 2026-11-15 over 20,000
# reads per sample, table amplified_libraries.tsv beside the screen). Amplification can make chimeric reads, so an
# array rearrangement seen only in such a sample is less certain; the column says so, nothing is excluded.
AMPLIFIED = ("hotspring_1", "sludge_1", "mealworm_1", "mealworm_2", "madison_191009a", "madison_210624b",
             "madison_210826a", "madison_211005b")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--screen", required=True)
    ap.add_argument("--dirs", nargs="+", required=True, help="later folders win when a genome is in several")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-reads", type=int, default=30)
    ap.add_argument("--min-class-reads", type=int, default=3)
    ap.add_argument("--min-fraction", type=float, default=0.10)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ginfo = {g["genome"]: g for g in tsv_rows(f"{a.screen}/genomes.tsv")}
    where = {}
    for d in a.dirs:
        for g in sorted(os.listdir(d)):
            if g in ginfo and os.path.exists(f"{d}/{g}/protospacers.tsv"):      # the last table a genome writes
                where[g] = f"{d}/{g}"

    def minor(c, m):
        """Both states of c carriers among m reads hold enough reads."""
        lo = min(c, m - c)
        return lo >= a.min_class_reads and lo >= a.min_fraction * m

    def differ(modal_n, m):
        """The reads that do not carry the commonest end spacer hold enough reads. Not minor(): an end where every
        cell carries another spacer has a commonest state below --min-fraction (4 of 99 reads in hotspring_1_61_C a2),
        and minor() then called the most diverse arrays unchanged (7 of 484 evaluable arrays until 2026-11-16)."""
        return m - modal_n >= a.min_class_reads and m - modal_n >= a.min_fraction * m

    rows, ev_rows, no_leader = [], [], 0
    for g, gdir in sorted(where.items()):
        ori = {o["array"]: o for o in tsv_rows(f"{gdir}/arrays_oriented.tsv")}
        by, by_tr = collections.defaultdict(list), collections.defaultdict(list)
        for r in tsv_rows(f"{gdir}/array_reads.tsv"):
            o = ori.get(r["array"])
            if o and o["leader"]:
                (by if r["side"] == o["leader"] else by_tr)[r["array"]].append(r)
        tax = dict(t.split("__", 1) for t in ginfo[g]["taxonomy"].split(";") if "__" in t)
        n_viral = sum(1 for _ in tsv_rows(f"{gdir}/prophage_states.tsv"))
        for arr, o in ori.items():
            if not o["leader"]:
                no_leader += 1
                continue
            parsed = [(r, parse(r["order"])) for r in by.get(arr, [])]
            parsed = [(r, t) for r, t in parsed if t]
            n = len(parsed)
            # ---- leader end
            first = collections.Counter(f"{t[0][0]}{t[0][1]}" for _, t in parsed)
            modal, modal_n = first.most_common(1)[0] if first else ("", 0)
            new_reads, new_tags, n_new = collections.Counter(), collections.defaultdict(set), 0
            fl_first, fl = collections.defaultdict(list), {}
            carriers, a_span = collections.defaultdict(set), []
            for i, (r, toks) in enumerate(parsed):
                lead = []
                for kind, num, tags in toks:
                    if kind != "n":
                        break
                    lead.append((num, tags))
                n_new += bool(lead)
                for num, tags in lead:
                    new_reads[num] += 1
                    new_tags[num].update(tags)
                refs = [num for kind, num, _ in toks if kind == "a"]
                a_span.append((min(refs), max(refs)) if refs else None)
                for e in set(internal_events(toks)):
                    carriers[e].add(i)
                if r.get("flank2k_identity"):
                    fl[i] = float(r["flank2k_identity"])
                    fl_first["minor" if f"{toks[0][0]}{toks[0][1]}" != modal else "modal"].append(fl[i])
            div = round(1 - sum((c / n) ** 2 for c in first.values()), 4) if n else 0.0
            has_gain = int(n >= a.min_reads and differ(modal_n, n))
            # ---- inside the array
            poly, fixed, kept = [], [], {}
            for e, who in carriers.items():
                kind, x, y, m_new = e
                m = sum(1 for s in a_span if s and s[0] <= x and s[1] >= y)
                c = len(who)
                state = "polymorphic" if minor(c, m) else ("fixed" if c >= a.min_class_reads and m - c < c else "rare")
                kept[e] = (c, m, state)
                if state == "polymorphic":
                    poly.append(e)
                elif state == "fixed":
                    fixed.append(e)
            med = lambda v: round(sorted(v)[len(v) // 2], 5) if v else ""
            in_poly = {i for e in poly for i in carriers[e]}
            fl_int = [fl[i] for i in in_poly if i in fl]
            fl_rest = [fl[i] for i in range(n) if i not in in_poly and i in fl]

            def clone(x, y):
                return int(x == "" or x >= 0.998 or (y != "" and x >= y - 0.001))

            has_int = int(n >= a.min_reads and bool(poly))
            # ---- the trailer end, from the reads of the other flank (their labels count from the trailer)
            n_ref = int(o["n_repeats"]) - 1
            tr = [parse(r["order"]) for r in by_tr.get(arr, [])]
            tr = [t for t in tr if t]
            nt = len(tr)
            tfirst = collections.Counter(f"{t[0][0]}{t[0][1]}" for t in tr)
            tmodal_n = tfirst.most_common(1)[0][1] if tfirst else 0
            tcar, tspan = collections.defaultdict(set), []
            for i, toks in enumerate(tr):
                refs = [num for kind, num, _ in toks if kind == "a"]
                tspan.append((min(refs), max(refs)) if refs else None)
                for e in set(internal_events(toks)):
                    tcar[e].add(i)
            tkept = {}
            for e, who in tcar.items():
                kind, x, y, m_new = e
                m = sum(1 for sp in tspan if sp and sp[0] <= x and sp[1] >= y)
                c = len(who)
                tkept[e] = (c, m, "polymorphic" if minor(c, m) else
                            ("fixed" if c >= a.min_class_reads and m - c < c else "rare"))
            tpoly = [e for e, v in tkept.items() if v[2] == "polymorphic"]
            solid_new = [k for k, v in new_reads.items() if v >= 2]
            tclass = collections.Counter(target_class(new_tags[k]) for k in solid_new)
            lost = sorted(e[2] - e[1] - 1 for e in poly if e[0] == "gap")
            row = dict(genome=g, category=ginfo[g]["category"], sample=ginfo[g]["sample"],
                       amplified_library=int(ginfo[g]["sample"] in AMPLIFIED), phylum=tax.get("p", ""),
                       taxon=next((v for k in "sgfoc" for v in [tax.get(k, "")] if v), ""), array=arr.split("|")[1],
                       cas_type=cas_type(o["cas_pfam"]), leader=o["leader"], leader_basis=o["basis"],
                       assembly_spacers=int(o["n_repeats"]) - 1, leader_reads=n, evaluable=int(n >= a.min_reads),
                       distinct_first_spacers=len(first), modal_first_spacer=modal,
                       modal_share=round(modal_n / n, 4) if n else "", first_spacer_diversity=div,
                       first_spacers_per_30=rarefy(list(first.values()), 30), reads_new_leader_spacers=n_new,
                       has_gain=has_gain,
                       gain_in_clone=has_gain & clone(med(fl_first["minor"]), med(fl_first["modal"])),
                       flank_identity_minor_first_spacer=med(fl_first["minor"]),
                       flank_identity_modal_first_spacer=med(fl_first["modal"]),
                       assembly_leader_state_reads=first.get("a1", 0),
                       trailer_reads=nt, trailer_evaluable=int(nt >= a.min_reads),
                       trailer_distinct_last_spacers=len(tfirst),
                       trailer_modal_share=round(tmodal_n / nt, 4) if nt else "",
                       trailer_spacer_diversity=round(1 - sum((c / nt) ** 2 for c in tfirst.values()), 4) if nt else "",
                       trailer_spacers_per_30=rarefy(list(tfirst.values()), 30),
                       trailer_has_change=int(nt >= a.min_reads and differ(tmodal_n, nt)),
                       has_internal_trailer_side=int(nt >= a.min_reads and bool(tpoly)),
                       polymorphic_internal_events=len(poly), fixed_internal_events=len(fixed),
                       reads_with_polymorphic_internal_event=len(in_poly), has_internal=has_int,
                       internal_in_clone=has_int & clone(med(fl_int), med(fl_rest)),
                       flank_identity_internal=med(fl_int), flank_identity_no_internal=med(fl_rest),
                       polymorphic_gaps=len(lost), spacers_lost_per_gap=",".join(map(str, lost)),
                       distinct_new_leader_spacers=len(solid_new),
                       new_vs_own_prophage=tclass["own polymorphic prophage"],
                       new_vs_sample_phage=tclass["phage genome of the sample"],
                       new_vs_other_record=tclass["other polymorphic record"], new_vs_genome=tclass["genome elsewhere"],
                       new_no_match=tclass["no match in assembled sequence"], polymorphic_viral_records=n_viral)
            rows.append(row)
            for (kind, x, y, m_new), (c, m, state) in sorted(kept.items(), key=lambda kv: -kv[1][0]):
                if c >= 2:
                    ev_rows.append(dict(genome=g, array=row["array"], category=row["category"], cas_type=row["cas_type"],
                                        side="leader", kind=kind, after_spacer=x, before_spacer=y,
                                        assembly_spacers_missing=y - x - 1, new_spacers_between=m_new, carrier_reads=c,
                                        covering_reads=m, state=state, leader_reads=n, side_reads=n,
                                        assembly_spacers=n_ref, position=round((x + y) / 2 / (n_ref + 1), 3)))
            for (kind, x, y, m_new), (c, m, state) in sorted(tkept.items(), key=lambda kv: -kv[1][0]):
                if c >= 2:                       # trailer numbering -> leader numbering
                    x2, y2 = n_ref + 1 - y, n_ref + 1 - x
                    ev_rows.append(dict(genome=g, array=row["array"], category=row["category"], cas_type=row["cas_type"],
                                        side="trailer", kind=kind, after_spacer=x2, before_spacer=y2,
                                        assembly_spacers_missing=y - x - 1, new_spacers_between=m_new, carrier_reads=c,
                                        covering_reads=m, state=state, leader_reads=n, side_reads=nt,
                                        assembly_spacers=n_ref, position=round((x2 + y2) / 2 / (n_ref + 1), 3)))
    write_tsv(f"{a.out}/profile_arrays.tsv", rows, list(rows[0].keys()))
    ev_rows.sort(key=lambda r: tuple(str(v) for v in r.values()))       # the order no longer follows a set's iteration
    write_tsv(f"{a.out}/profile_events.tsv", ev_rows, list(ev_rows[0].keys()) if ev_rows else ["genome"])

    def table(key, path, rows=rows):
        out = []
        groups = collections.defaultdict(list)
        for r in rows:
            groups[r[key]].append(r)
        for name, rs in sorted(groups.items(), key=lambda kv: -sum(r["evaluable"] for r in kv[1])) + [("all", rows)]:
            ev = [r for r in rs if r["evaluable"]]
            pct = lambda k: round(100 * sum(r[k] for r in ev) / len(ev), 1) if ev else ""
            per30 = sorted(r["first_spacers_per_30"] for r in ev)
            out.append({key: name, "genomes": len({r["genome"] for r in rs}), "arrays_with_leader": len(rs),
                        "arrays_evaluable": len(ev), "genomes_evaluable": len({r["genome"] for r in ev}),
                        "arrays_with_gain": sum(r["has_gain"] for r in ev), "pct_gain": pct("has_gain"),
                        "arrays_with_gain_in_clone": sum(r["gain_in_clone"] for r in ev),
                        "pct_gain_in_clone": pct("gain_in_clone"),
                        "arrays_with_internal_change": sum(r["has_internal"] for r in ev),
                        "pct_internal_change": pct("has_internal"),
                        "arrays_with_internal_change_in_clone": sum(r["internal_in_clone"] for r in ev),
                        "pct_internal_change_in_clone": pct("internal_in_clone"),
                        "arrays_with_either_in_clone": sum(1 for r in ev if r["gain_in_clone"] or r["internal_in_clone"]),
                        "arrays_with_both_in_clone": sum(1 for r in ev if r["gain_in_clone"] and r["internal_in_clone"]),
                        "arrays_with_fixed_internal_event": sum(1 for r in ev if r["fixed_internal_events"]),
                        "arrays_hyperdiverse_leader": sum(1 for r in ev if r["first_spacer_diversity"] >= 0.9),
                        "median_first_spacers_per_30": per30[len(per30) // 2] if per30 else "",
                        "max_first_spacers_per_30": per30[-1] if per30 else "",
                        "distinct_new_leader_spacers": sum(r["distinct_new_leader_spacers"] for r in ev),
                        "polymorphic_gaps": sum(r["polymorphic_gaps"] for r in ev)})
        write_tsv(path, out, list(out[0].keys()))
        return out

    env = table("category", f"{a.out}/profile_by_environment.tsv")
    cas = table("cas_type", f"{a.out}/profile_by_cas_type.tsv")
    # by phylum, the samples of natural communities only (the isolates and the mock community are the controls of the
    # environment table); a phylum sits mostly in one or two environments, so the cross table is written beside it
    natural = [r for r in rows if r["category"] not in CONTROLS]
    phy = table("phylum", f"{a.out}/profile_by_phylum.tsv", natural)
    cross = collections.defaultdict(list)
    for r in natural:
        if r["evaluable"]:
            cross[(r["phylum"], r["category"])].append(r)
    write_tsv(f"{a.out}/profile_by_phylum_environment.tsv",
              [dict(phylum=p_, category=c_, arrays_evaluable=len(rs), genomes_evaluable=len({r["genome"] for r in rs}),
                    arrays_with_gain_in_clone=sum(r["gain_in_clone"] for r in rs),
                    arrays_with_internal_change_in_clone=sum(r["internal_in_clone"] for r in rs))
               for (p_, c_), rs in sorted(cross.items(), key=lambda kv: (kv[0][0], -len(kv[1])))],
              ["phylum", "category", "arrays_evaluable", "genomes_evaluable", "arrays_with_gain_in_clone",
               "arrays_with_internal_change_in_clone"])
    ev = [r for r in rows if r["evaluable"]]
    print(f"{len(where)} genomes, {len(rows)} arrays with a leader side ({no_leader} without), {len(ev)} evaluable "
          f"(>= {a.min_reads} leader reads) in {len({r['genome'] for r in ev})} genomes")
    for name, tab in (("environment", env), ("Cas type", cas), ("phylum (natural samples)", phy)):
        print(f"\nby {name}: arrays evaluable | gain: all, in the clone | internal change: all, in the clone | either, "
              f"both in the clone | fixed internal | leader diversity >= 0.9 | distinct first spacers per 30 reads: "
              f"median, max")
        for r in tab:
            k = next(iter(r))
            print(f"  {r[k][:26]:26s} {r['arrays_evaluable']:4d} | {r['arrays_with_gain']:3d} {r['arrays_with_gain_in_clone']:3d} "
                  f"({r['pct_gain_in_clone']:>5}%) | {r['arrays_with_internal_change']:3d} "
                  f"{r['arrays_with_internal_change_in_clone']:3d} ({r['pct_internal_change_in_clone']:>5}%) | "
                  f"{r['arrays_with_either_in_clone']:3d} {r['arrays_with_both_in_clone']:3d} | "
                  f"{r['arrays_with_fixed_internal_event']:3d} | {r['arrays_hyperdiverse_leader']:3d} | "
                  f"{r['median_first_spacers_per_30']} {r['max_first_spacers_per_30']}")
    tc = collections.Counter()
    for r in ev:
        for k in ("new_vs_own_prophage", "new_vs_sample_phage", "new_vs_other_record", "new_vs_genome", "new_no_match"):
            tc[k] += r[k]
    print("\ndistinct new leader spacers (>= 2 reads) of the evaluable arrays by target:", dict(tc))
    pe = [e for e in ev_rows if e["state"] == "polymorphic" and e["side"] == "leader" and e["leader_reads"] >= a.min_reads]
    sizes = collections.Counter(min(e["assembly_spacers_missing"], 6) for e in pe if e["kind"] == "gap")
    print("polymorphic gaps by spacers missing (6 = 6 or more):", sorted(sizes.items()))
    print("polymorphic internal events by kind:", dict(collections.Counter(e["kind"] for e in pe)))
    print("fixed internal events by kind:", dict(collections.Counter(
        e["kind"] for e in ev_rows if e["state"] == "fixed" and e["side"] == "leader" and e["leader_reads"] >= a.min_reads)))
    both = [r for r in rows if r["evaluable"] and r["trailer_evaluable"]]
    print(f"\narrays evaluable at both ends: {len(both)}; a change at the leader end {sum(r['has_gain'] for r in both)}, at the "
          f"trailer end {sum(r['trailer_has_change'] for r in both)}; leader diversity >= 0.9 "
          f"{sum(1 for r in both if r['first_spacer_diversity'] >= 0.9)}, trailer diversity >= 0.9 "
          f"{sum(1 for r in both if r['trailer_spacer_diversity'] >= 0.9)}")
    allp = [e for e in ev_rows if e["state"] == "polymorphic" and e["side_reads"] >= a.min_reads and e["kind"] == "gap"]
    seen, hist = set(), collections.Counter()
    for e in allp:
        key = (e["genome"], e["array"], e["after_spacer"], e["before_spacer"])
        if key not in seen:
            seen.add(key)
            hist[min(int(e["position"] * 5), 4)] += 1
    print("polymorphic gaps of both sides along the array, fifths from the leader:", [hist[i] for i in range(5)])


if __name__ == "__main__":
    csv.field_size_limit(1 << 30)
    main()
