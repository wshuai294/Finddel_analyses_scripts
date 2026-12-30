"""Dereplicate the serine recombinases of the InDels, then build ONE tree on the representatives (shuai 2026-11-10:
"建树，在terminal跑吧。记得先dereplicate，再建树").

Input = a work dir of bench/indel_recombinase_tree.py (run without trees, --only-trees none): element_recombinases.tsv
(one row per element, family / tree / note, `same_gene_as` = the same gene of one genome already a tip) and
serine_recombinase.faa (one protein per tip). Every element whose edge gene is a serine recombinase is a member;
elements that are `same_gene_as` another are members of that tip.

Dereplication: mmseqs easy-cluster of the tip proteins at --min-id (default 0.95 aa identity) and 80 % coverage of both
(--cov-mode 0); one representative per cluster (mmseqs's). Every member keeps its cluster in members.tsv.
Tree: the representatives' catalytic domain (hmmalign --trim against Pfam Resolvase, match columns, a sequence filling
< 50 % of them dropped; the domain_alignment of indel_recombinase_tree.py), FastTreeMP -lg -gamma, no reference
sequences.

Tip of the figure: source = the category of every member when they agree (CPR, DPANN, human gut, or the habitat of the
run2-environment / rice batch: mock, mouse, sugarcane, ocean, cow, rice, soil), else "mixed"; name = the
representative's genome + record, (xN) = N member elements, the categories of a mixed cluster in brackets; element type
= the representative's annotate class.

Writes <out>/: reps.faa, members.tsv, serine_reps.trim.aln, serine_reps.nwk, tips.tsv (bench/plot_indel_recombinase_tree.py
input).
usage: python bench/derep_serine_tree.py <tree work dir> <out dir> [--min-id 0.95] [--threads 8]
"""
import argparse, collections, csv, os, subprocess, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indel_recombinase_tree import domain_alignment, read_fasta, DOMAIN_HMM   # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix


RUN_ENV = "/groups/banfield/projects/multienv/findel/batch/runs/2026-11-09_f87bb97"
_PROF = {}


def annot_class(r):
    """the finddel annotate class of an element of the run2-environment / rice batch run (its extra_elements row carries
    none): <run>/<habitat>/<genome>/annot/sv_annotation.profile.tsv (records 1-100 kb)"""
    if r["sv_class"] not in ("", "unannotated_5_10kb") or r.get("habitat") not in (
            "mock", "mouse", "sugarcane", "ocean", "cow", "rice", "soil"):
        return "" if r["sv_class"] == "unannotated_5_10kb" else r["sv_class"]
    f = f"{RUN_ENV}/{r['habitat']}/{r['genome']}/annot/sv_annotation.profile.tsv"
    if f not in _PROF:
        _PROF[f] = {x["sv_id"]: x["sv_class"] for x in csv.DictReader(open(f), delimiter="\t")} if os.path.exists(f) else {}
    return _PROF[f].get(r["record"], "")


def short(g):
    return g.replace("_MG_PACBIO", "")


def run(cmd):
    subprocess.run(cmd, shell=True, check=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work"); ap.add_argument("out")
    ap.add_argument("--min-id", type=float, default=0.95); ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rows = list(csv.DictReader(open(f"{a.work}/element_recombinases.tsv"), delimiter="\t"))
    prot = read_fasta(f"{a.work}/serine_recombinase.faa")
    by_tag = {r["tag"]: r for r in rows}
    # members of each tip: the tip itself + the elements that are `same_gene_as` it
    tip_members = collections.defaultdict(list)
    for r in rows:
        if r.get("family") != "serine_recombinase":
            continue
        t = r["note"].split(" ", 1)[1] if r.get("note", "").startswith("same_gene_as ") else r["tag"]
        if t in prot:
            tip_members[t].append(r)
    with open(f"{a.out}/tips.faa", "w") as fo:
        for t in tip_members:
            fo.write(f">{t}\n{prot[t]}\n")
    pre = f"{a.out}/derep"
    run(f"mmseqs easy-cluster {a.out}/tips.faa {pre} {a.out}/tmp_mmseqs --min-seq-id {a.min_id} -c 0.8 --cov-mode 0 "
        f"--threads {a.threads} > {a.out}/mmseqs.log 2>&1")
    clu = collections.defaultdict(list)
    for l in open(f"{pre}_cluster.tsv"):
        rep, mem = l.rstrip("\n").split("\t"); clu[rep].append(mem)
    with open(f"{a.out}/reps.faa", "w") as fo:
        for rep in clu:
            fo.write(f">{rep}\n{prot[rep]}\n")
    mem_rows, tips = [], []
    for rep, tips_in in clu.items():
        els = [e for t in tips_in for e in tip_members[t]]
        cats = collections.Counter(e["category"] for e in els)
        for t in tips_in:
            for e in tip_members[t]:
                mem_rows.append(dict(representative=rep, tip=t, element_tag=e["tag"], category=e["category"],
                                     habitat=e.get("habitat", ""), genome=e["genome"], record=e["record"],
                                     type=e["type"], size_bp=e["size_bp"], af=e["af"], sv_class=annot_class(e),
                                     lineage=e["lineage"], gene_aa=e.get("aa_full", ""),
                                     promge_subfamily=e.get("promge_subfamily", "")))
        r = by_tag[rep]
        src = next(iter(cats)) if len(cats) == 1 else "mixed"
        comp = ", ".join(f"{k} {v}" for k, v in cats.most_common())
        n = len(els)
        name = f"{short(r['genome'])} {strip_id_prefix(r['record'])}" + (f" (x{n})" if n > 1 else "") + \
            (f" [{comp}]" if src == "mixed" else "")
        tips.append(dict(tag=rep, is_reference=0, source=src, name=name,
                         element_type=annot_class(r),
                         n_members=n, categories=comp, habitat=r.get("habitat", ""), host_lineage=r["lineage"],
                         promge_subfamily=r.get("promge_subfamily", ""), element_bp=r["size_bp"],
                         record_type=r["type"], af=r["af"], gene_aa=r.get("aa_full", "")))
    with open(f"{a.out}/members.tsv", "w") as fo:
        w = csv.DictWriter(fo, list(mem_rows[0]), delimiter="\t"); w.writeheader(); w.writerows(mem_rows)
    with open(f"{a.out}/tips.tsv", "w") as fo:
        w = csv.DictWriter(fo, list(tips[0]), delimiter="\t"); w.writeheader(); w.writerows(tips)
    n_el = len(mem_rows)
    print(f"{n_el} elements with a serine edge recombinase -> {len(tip_members)} genes (one per genome edge) -> "
          f"{len(clu)} representatives at {a.min_id:.0%} identity / 80 % coverage", flush=True)
    print("representatives by source:", dict(collections.Counter(t["source"] for t in tips)), flush=True)
    n_in, n_out, cols = domain_alignment(f"{a.out}/reps.faa", DOMAIN_HMM["serine_recombinase"], f"{a.out}/serine_reps")
    print(f"catalytic-domain alignment: {cols} columns, {n_out} of {n_in} sequences kept", flush=True)
    run(f"OMP_NUM_THREADS={a.threads} FastTreeMP -lg -gamma {a.out}/serine_reps.trim.aln > {a.out}/serine_reps.nwk "
        f"2> {a.out}/fasttree.log")
    print("tree", f"{a.out}/serine_reps.nwk", flush=True)


if __name__ == "__main__":
    main()
