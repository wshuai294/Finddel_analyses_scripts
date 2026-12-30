"""Fill the empty `lineage` of elements.tsv (phage-satellite screen) from the per-contig GTDB-Tk summaries that
collect_elements.py did not know: run2 legacy genomes (/home/shuaiw/borg/paper/run2/<sample>/GTDB/
gtdbtk.all.summary.tsv, user_genome = <sample>_<contig>) and the susan2 assembly (results/susan2/gtdb_out/
gtdbtk.all.summary.tsv, user_genome = the full contig name, matched by its <n>_C / <n>_L suffix). In place; rerun
call_satellites.py afterwards so calls.tsv carries the lineage.
usage: python bench/satellite_screen/lineage_fill.py [--root DIR]"""
import argparse, csv, glob, os, re
ap = argparse.ArgumentParser(); ap.add_argument("--root", default="/groups/banfield/projects/multienv/findel/satellites/2026-11-09")
a = ap.parse_args(); P = f"{a.root}/elements/elements.tsv"
def load(path):
    out = {}
    if os.path.exists(path):
        for r in csv.DictReader(open(path), delimiter="\t"):
            out[r["user_genome"]] = r["classification"]
            m = re.search(r"_(\d+_[CL])$", r["user_genome"])
            if m: out.setdefault("suffix:" + m.group(1), r["classification"])
    return out
susan2 = load("/groups/banfield/projects/multienv/findel/results/susan2/gtdb_out/gtdbtk.all.summary.tsv")
run2 = {}
rows = list(csv.DictReader(open(P), delimiter="\t")); cols = rows[0].keys(); n = 0
for r in rows:
    if r["lineage"]: continue
    if r["set"] == "run2_legacy" and r["sample"]:
        if r["sample"] not in run2:
            run2[r["sample"]] = load(f"/home/shuaiw/borg/paper/run2/{r['sample']}/GTDB/gtdbtk.all.summary.tsv")
        lin = run2[r["sample"]].get(r["genome_id"], "")
    elif r["set"] == "susan2_nc":
        lin = susan2.get("suffix:" + r["genome_id"], "")
    else:
        lin = ""
    if lin and lin != "Unclassified": r["lineage"] = lin; n += 1
with open(P, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows: fh.write("\t".join(r[c] for c in cols) + "\n")
print(f"{n} lineages filled")
