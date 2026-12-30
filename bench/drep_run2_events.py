"""Dereplicate the sequences of the run2 figure events (bench/annotate_run2_events.py) at 95 % ANI / 85 % AF.

The method of MODIFI (/home/shuaiw/MODIFI/benchmark/network/cluster_MGE.py): blastn all-vs-all (megablast, outfmt
"6 std qlen slen", max_target_seqs 10000), then the CheckV scripts anicalc.py (ANI and coverage per pair from the
HSPs) and aniclust.py (greedy centroid clustering, longest sequence first; a member joins when ANI >= min_ani and
the SHORTER sequence is covered >= min_tcov). Both scripts are called from SAGLink unchanged.

One difference, on purpose: aniclust.py reads --min_tcov as a percentage (0-100, default 70), and cluster_MGE.py
passes 0.85, i.e. 0.85 %. Here it is 85, the 85 % alignment fraction intended.

Input: <annot_dir>/work/findel_sv.fna (one sequence per event: the inserted sequence of an INS, the deleted
reference segment of a DEL), its map sv_seqs.map.tsv and events.tsv (habitat, phylum). Output in <out_dir>:
megablast.tsv, ani.tsv, clusters.tsv (aniclust output), members.tsv (one row per event with its cluster),
clusters_summary.tsv (one row per cluster: size, types, samples, habitats, phyla, class when annotated).

usage: drep_run2_events.py --annot-dir DIR --out-dir DIR [--threads 32] [--min-ani 95] [--min-tcov 85]
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys

import pandas as pd
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix

SAGLINK = "/groups/sachdeva/projects/sag/SAGLink/workflow"


def run(cmd: list[str]):
    print("+ " + " ".join(cmd), file=sys.stderr, flush=True)
    subprocess.run(cmd, check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--min-ani", type=float, default=95)
    ap.add_argument("--min-tcov", type=float, default=85)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    fna = os.path.join(a.annot_dir, "work", annotation_prefix(os.path.join(a.annot_dir, "work")) + ".fna")
    db = os.path.join(a.out_dir, "blastdb")
    blast, ani, clu = (os.path.join(a.out_dir, f) for f in ("megablast.tsv", "ani.tsv", "clusters.tsv"))

    if not (os.path.exists(blast) and os.path.getmtime(blast) > os.path.getmtime(fna)):
        run(["makeblastdb", "-in", fna, "-dbtype", "nucl", "-out", db])
        run(["blastn", "-query", fna, "-db", db, "-outfmt", "6 std qlen slen", "-max_target_seqs", "10000",
             "-out", blast + ".tmp", "-num_threads", str(a.threads)])
        os.replace(blast + ".tmp", blast)
        for f in os.listdir(a.out_dir):
            if f.startswith("blastdb."):
                os.remove(os.path.join(a.out_dir, f))
    run([sys.executable, f"{SAGLINK}/anicalc.py", "-i", blast, "-o", ani])
    run([sys.executable, f"{SAGLINK}/aniclust.py", "--fna", fna, "--ani", ani, "--out", clu,
         "--min_ani", str(a.min_ani), "--min_tcov", str(a.min_tcov)])

    rows = []
    for line in open(clu):
        rep, mem = line.rstrip("\n").split("\t")
        rows += [(rep, m) for m in mem.split(",")]
    cl = pd.DataFrame(rows, columns=["representative", "fasta_id"])
    mp = pd.read_csv(os.path.join(a.annot_dir, "work", "sv_seqs.map.tsv"), sep="\t")
    ev = pd.read_csv(os.path.join(a.annot_dir, "events.tsv"), sep="\t", dtype={"contig": str})
    ev["sv_id"] = ev["sample"] + "|" + ev["contig"] + "|" + ev["id"]
    m = cl.merge(mp[["sv_id", "fasta_id", "svtype", "seq_len"]], on="fasta_id")
    m = m.merge(ev[["sv_id", "sample", "contig", "habitat", "phylum_fig"]].rename(columns={"phylum_fig": "phylum"}),
                on="sv_id")
    prof = os.path.join(a.annot_dir, "sv_annotation.profile.tsv")
    if os.path.exists(prof):
        p = pd.read_csv(prof, sep="\t")
        m = m.merge(p[["sv_id", "sv_class"]], on="sv_id", how="left")
    m.to_csv(os.path.join(a.out_dir, "members.tsv"), sep="\t", index=False)

    j = lambda s: ",".join(sorted(set(map(str, s))))  # noqa: E731
    agg = dict(size=("fasta_id", "size"), rep_len=("seq_len", "max"), types=("svtype", j),
               n_samples=("sample", "nunique"), n_habitats=("habitat", "nunique"), n_phyla=("phylum", "nunique"),
               habitats=("habitat", j), phyla=("phylum", j))
    if "sv_class" in m:
        agg["classes"] = ("sv_class", j)
    s = m.groupby("representative").agg(**agg).reset_index().sort_values(["size", "rep_len"], ascending=False)
    s.to_csv(os.path.join(a.out_dir, "clusters_summary.tsv"), sep="\t", index=False)

    n = len(m)
    print(f"{n} sequences -> {len(s)} clusters at ANI >= {a.min_ani} and AF >= {a.min_tcov} % "
          f"(singletons {int((s['size'] == 1).sum())}, clusters >= 2 members {int((s['size'] >= 2).sum())}, "
          f"multi-sample {int((s.n_samples >= 2).sum())}, multi-habitat {int((s.n_habitats >= 2).sum())}, "
          f"multi-phylum {int((s.n_phyla >= 2).sum())})")
    print(s.head(20).to_string(index=False))


if __name__ == "__main__":
    main()
