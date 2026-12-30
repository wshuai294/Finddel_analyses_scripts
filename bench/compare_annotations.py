"""Compare the classes of finished `finddel annotate` folders with a re-annotation of the same tool output
(scripts/run_reannotate_slurm.sh): the verification of a rule change (2026-11-09, the phage_satellite class and the
small-terminase fix, docs/DESIGN.md "Phage satellites among the detected InDels").

Reads <list.tsv> (label, annot dir, vcf, ref) and <out>/<label>/sv_annotation.tsv; joins on sv_id; writes
<out>/changes.tsv (every record whose class or confidence moved: label, sv_id, size, old class / confidence, new class /
confidence / rule, sat_family, sat_core, notes) and prints the class transition table per set plus the records the
satellite screen called (bench/satellite_screen calls.tsv) that did or did not become phage_satellite.
usage: python bench/compare_annotations.py <list.tsv> <out dir> [--screen calls.tsv] [--old-root <baseline re-annotation dir>]
(--old-root: the susan_nc / susan2_nc folders were annotated by an older rule table (R5 rows), so their baseline is a
re-annotation on main's code, scripts/run_reannotate_slurm.sh with FINDDEL_REPO=/home/shuaiw/Finddel)
"""
import argparse, collections, csv, os

ap = argparse.ArgumentParser()
ap.add_argument("list_tsv"); ap.add_argument("out")
ap.add_argument("--screen", default="/groups/banfield/projects/multienv/findel/satellites/2026-11-09/calls.tsv")
ap.add_argument("--old-root", default=None, help="compare against <old-root>/<label>/sv_annotation.tsv (a re-annotation on the "
                "baseline code) instead of the folder's own table: for folders annotated with an older rule table")
a = ap.parse_args()

rows = [l.rstrip("\n").split("\t") for l in open(a.list_tsv) if l.strip()]
trans = collections.Counter()
changes, missing, n_rec = [], [], collections.Counter()
new_by = {}
for r in rows:
    label, annot = r[0], r[1]
    old_p = f"{a.old_root}/{label}/sv_annotation.tsv" if a.old_root else f"{annot}/sv_annotation.tsv"
    new_p = f"{a.out}/{label}/sv_annotation.tsv"
    if not os.path.exists(new_p) or not os.path.exists(old_p):
        missing.append(label); continue
    old = {x["sv_id"]: x for x in csv.DictReader(open(old_p), delimiter="\t")}
    new = {x["sv_id"]: x for x in csv.DictReader(open(new_p), delimiter="\t")}
    st = label.split("/")[0]
    for sv, o in old.items():
        n = new.get(sv)
        if n is None:
            continue
        n_rec[st] += 1
        new_by[(label.split("/")[-1], sv)] = n
        if (o["sv_class"], o["confidence"]) != (n["sv_class"], n["confidence"]):
            trans[(st, o["sv_class"], n["sv_class"])] += 1
            changes.append(dict(set=st, label=label, sv_id=sv, size=n["seq_len"], old_class=o["sv_class"], old_conf=o["confidence"],
                                new_class=n["sv_class"], new_conf=n["confidence"], rule=n["rule"], sat_family=n["sat_family"],
                                sat_core=n["sat_core"], sat_module=n["sat_module"], notes=n["notes"]))
with open(f"{a.out}/changes.tsv", "w") as fh:
    cols = list(changes[0].keys()) if changes else ["set"]
    fh.write("\t".join(cols) + "\n")
    for c in changes:
        fh.write("\t".join(str(c[k]) for k in cols) + "\n")
print(f"{len(rows)} folders, {len(missing)} without a re-annotation, {sum(n_rec.values())} records compared, {len(changes)} moved")
print("\nclass transitions (set, old -> new, n):")
for (st, o, n), k in sorted(trans.items(), key=lambda kv: (kv[0][0], -kv[1])):
    print(f"  {st:10s} {o:20s} -> {n:20s} {k}")
cls_only = collections.Counter((c["old_class"], c["new_class"]) for c in changes if c["old_class"] != c["new_class"])
print("\nclass moves over all sets:", dict(cls_only))
print("confidence-only moves:", sum(1 for c in changes if c["old_class"] == c["new_class"]))
if os.path.exists(a.screen):
    sat = [x for x in csv.DictReader(open(a.screen), delimiter="\t")
           if x["call"] in ("satellite", "satellite_helper_composite", "satellite_with_cargo") and x["set"] != "run2_legacy"]
    got = collections.Counter()
    print("\nthe screen's satellite calls (non-legacy) after re-annotation:")
    for x in sat:
        n = new_by.get((x["genome_id"], x["sv_id"]))
        cls = n["sv_class"] if n else "NOT RE-ANNOTATED"
        got[cls] += 1
        if cls != "phage_satellite":
            print(f"  {x['set']} {x['genome_id']} {x['sv_id']} {x['size']} bp screen={x['call']}/{x['family']} -> {cls}"
                  + (f" | {n['notes'][:160]}" if n else ""))
    print("  ", dict(got))
    new_sat = [c for c in changes if c["new_class"] == "phage_satellite"]
    screen_ids = {(x["genome_id"], x["sv_id"]) for x in sat}
    extra = [c for c in new_sat if (c["label"].split("/")[-1], c["sv_id"]) not in screen_ids]
    print(f"\nphage_satellite calls the screen did not have: {len(extra)}")
    for c in extra:
        print(f"  {c['label']} {c['sv_id']} {c['size']} bp {c['old_class']} -> {c['new_class']} {c['sat_family']} [{c['sat_core']}] {c['notes'][:140]}")
if missing:
    print("\nmissing:", len(missing), missing[:10])
