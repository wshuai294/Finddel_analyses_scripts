#!/usr/bin/env python
"""Mobility gene inside every complete InDel >= 500 bp of a release, for panel b of the InDel landscape figure
(shuai 2026-11-13: the element-length histogram stacked by "mobility gene inside the element", as on the CPR slide of
bench/plot_cpr_indel_stats_slide.py, for all habitats).

The first steps of the recombinase-class analysis (bench/release_ie_context.py, release_ie_classify.py), unchanged,
run from 500 bp instead of 1 kb and without the integration-site part (no tRNA scan, no carrier genes):
  1. bench/release_ie_context.py <release> <out> 500      genes of every element (pyrodigal meta), proteins
  2. hmmsearch --cut_ga <mobility Pfam 36 subset> context_proteins.faa -> mob.domtbl   (the subset of an earlier run)
  3. bench/cpr_elements/cluster_elements.py <out>         non-redundant elements (identity >= 0.95, coverage >= 0.80)
  4. class_in_element = first of LSR > tyrosine recombinase > small serine recombinase > DDE / IS transposase > none
     among the genes >= 50 % inside the element (pattern_common.classify_protein; the rule of release_ie_classify.py).
     Length = the element's primary sequence (INS: inserted, DEL: removed, REP: the longer side).
Writes <out>/mobility_gene.tsv (one row per record: record_uid, length, class_in_element, n_genes_in, cluster,
cluster_records) and, with --check <records.tsv of an earlier >= 1 kb run, or an earlier mobility_gene.tsv>, compares
the classes of the shared (record, side). --rep-sides both: a REP is an insertion + a deletion, one row per side >= 500 bp.
usage (env finddel): python bench/indel_mobility_gene_data.py <release dir> <out dir> [--threads 4]
                           [--mob-hmm <ie dir>/work/mob.hmm] [--check <ie dir>/records.tsv]
"""
import argparse, collections, csv, os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, f"{HERE}/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

IE = "/groups/banfield/projects/multienv/findel/release/ie_sites_2026-11-11"
HMMSEARCH = "/home/shuaiw/miniconda3/envs/bakta_env/bin/hmmsearch"      # the binary of the earlier runs (HMMER 3.4)
ap = argparse.ArgumentParser()
ap.add_argument("release"); ap.add_argument("out")
ap.add_argument("--threads", default="4")
ap.add_argument("--mob-hmm", default=f"{IE}/work/mob.hmm")
ap.add_argument("--check", default=f"{IE}/records.tsv")
ap.add_argument("--rep-sides", default="longer", choices=["longer", "both"],
                help="both (shuai 2026-11-13: a REP is an insertion + a deletion): one row per REP side >= 500 bp, each "
                     "with its own genes, class and sequence cluster; the key of mobility_gene.tsv is (record_uid, side)")
a = ap.parse_args()
OUT = a.out
os.makedirs(f"{OUT}/work", exist_ok=True)


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def run(cmd, done, **kw):
    if os.path.exists(done) and os.path.getsize(done) > 0:
        print("exists:", done)
        return
    print("run:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, **kw)


os.environ["REP_SIDES"] = a.rep_sides
run([sys.executable, f"{HERE}/release_ie_context.py", a.release, OUT, "500", a.threads], f"{OUT}/context_meta.tsv")
if not os.path.exists(f"{OUT}/work/mob.hmm"):
    shutil.copy(a.mob_hmm, f"{OUT}/work/mob.hmm")
run([HMMSEARCH, "-o", "/dev/null", "--domtblout", "mob.domtbl.tmp", "--cut_ga", "--cpu", a.threads, "work/mob.hmm",
     "context_proteins.faa"], f"{OUT}/mob.domtbl", cwd=OUT)
if os.path.exists(f"{OUT}/mob.domtbl.tmp"):
    os.replace(f"{OUT}/mob.domtbl.tmp", f"{OUT}/mob.domtbl")
run([sys.executable, f"{HERE}/cpr_elements/cluster_elements.py", OUT, a.threads], f"{OUT}/work/clusters_greedy.tsv")

pf = collections.defaultdict(set)
for line in open(f"{OUT}/mob.domtbl"):
    if line[0] != "#":
        f = line.split()
        pf[f[0]].add(f[3])
genes = collections.defaultdict(list)
for g in tsv(f"{OUT}/context_genes.tsv"):
    if g["class"] == "in_element":
        genes[g["rec"]].append(g)
clu = {r["name"].split("|")[-1]: r["cluster"].split("|")[-1] for r in tsv(f"{OUT}/work/clusters_greedy.tsv")}
csize = collections.Counter(clu.values())


def primary(gs):                       # release_ie_classify.py machinery() + primary()
    lsr = tyr = ssr = isf = False
    for g in gs:
        s_, t_, i_ = classify_protein(sorted(pf.get(g["protein"], ())), int(g["aa_len"]))
        lsr |= s_ in ("LSR", "LSR_fragment"); ssr |= s_ == "small_SR"; tyr |= t_; isf |= bool(i_)
    return "LSR" if lsr else "tyrosine_recombinase" if tyr else "small_serine_recombinase" if ssr else "DDE_IS_transposase" if isf else "none"


rows = []
for m in tsv(f"{OUT}/context_meta.tsv"):
    rid = m["rec"]
    assert rid in clu, f"{rid} has no sequence cluster"
    rows.append(dict(record_uid=m["record_uid"], rec=rid, type=m["type"], side=m["side"], length=int(m["element_len"]),
                     class_in_element=primary(genes[rid]), n_genes_in=len(genes[rid]), cluster=clu[rid],
                     cluster_records=csize[clu[rid]]))
with open(f"{OUT}/mobility_gene.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader(); w.writerows(rows)
n = collections.Counter(r["class_in_element"] for r in rows)
print(f"{len(rows):,} records >= 500 bp, {len(csize):,} non-redundant elements; classes {dict(n)} -> {OUT}/mobility_gene.tsv")
if a.check and os.path.exists(a.check):
    old = {(r["record_uid"], r["side"]): r for r in tsv(a.check)}      # one side per REP in a "longer" run
    new = {(r["record_uid"], r["side"]): r for r in rows}
    both = [u for u in old if u in new]
    diff = [(u, old[u]["class_in_element"], new[u]["class_in_element"]) for u in both
            if old[u]["class_in_element"] != new[u]["class_in_element"]]
    dl = sum(int(old[u]["length"]) != new[u]["length"] for u in both)
    print(f"check against {a.check}: {len(both):,} shared records, class differs in {len(diff)}, length differs in {dl}; "
          f"missing here {len(old) - len(both)}")
    for d in diff[:10]:
        print("  differs:", *d)
