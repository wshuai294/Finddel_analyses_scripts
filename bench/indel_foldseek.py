#!/usr/bin/env python
"""Structure-based annotation (foldseek, ProstT5 mode) of the proteins encoded in the complete InDels of one host group
(shuai 2026-11-20: "run foldseek on DPANN indels").

Unlike the CPR enrichment run (release/cpr_enrichment_2026-11-16: family representatives of whole genomes), the queries
here are the InDel proteins themselves, so the query column of the hit tables names the InDel record.

Steps:
  prepare  the sequences of every release record (complete InDels >= 500 bp, any FILTER) of the host group
           (DEL = removed sequence, INS = inserted sequence, REP = both sides), `pyrodigal -p meta` on them (the gene caller
           and mode of the other InDel protein sets, bench/metal_indel_data.py), every ORF kept (a gene cut by the InDel
           edge is flagged by `partial`, not dropped). Writes <out>/work/indels.fna, <out>/work/reps.faa (the name the
           search wrapper reads) and <out>/proteins.tsv. Protein id = <sequence name with "|" written "__">_<gene number>.
  (search  scripts/run_cpr_foldseek_go_slurm.sh split / search / go on <out>: foldseek createdb --prostt5-model, search
           -e 1e-3 against the AlphaFold models of Swiss-Prot, GO terms of the entries hit.)
  table    one row per protein: number of hits, the best hit (highest bit score) and the best ACCEPTED hit (e-value
           <= 1e-5, >= 0.6 of query and of target aligned: the rule of bench/fig3_cpr_data.py) with its GO terms.
           Writes <out>/indel_foldseek_hits.tsv and <out>/summary.tsv.

Coordinates of a gene are 1-based closed positions inside the InDel sequence (pyrodigal's), not genome positions.
usage: python bench/indel_foldseek.py <out dir> prepare [--host-group DPANN[,CPR,...]] [--release <dir>]  (env finddel)
       python bench/indel_foldseek.py <out dir> table
"""
import argparse
import collections
import csv
import glob
import os
import subprocess

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("step", choices=["prepare", "table"])
ap.add_argument("--host-group", default="DPANN",
                help="one host group of the release, or several separated by commas")
ap.add_argument("--release", default="/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-16")
a = ap.parse_args()
OUT, W = a.out, f"{a.out}/work"
HOST_GROUPS = set(a.host_group.split(","))
os.makedirs(W, exist_ok=True)
csv.field_size_limit(10 ** 9)
REC_COLS = ["genome_id", "habitat", "sample", "tax_phylum", "tax_class", "type", "start", "end", "event_bp", "filter",
            "support", "af", "sv_class", "mobility_edge_gene"]
MAX_E, MIN_COV = 1e-5, 0.6


def fasta(fn):
    name, seq = None, []
    for l in open(fn):
        if l[0] == ">":
            if name is not None:
                yield name, "".join(seq)
            name, seq = l[1:].strip(), []
        else:
            seq.append(l.strip())
    if name is not None:
        yield name, "".join(seq)


if a.step == "prepare":
    rec = {}
    with open(f"{a.release}/complete_indels_ge500bp.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["host_group"] in HOST_GROUPS:
                rec[r["record_uid"]] = r
    seqs = {}                                             # sequence name in the release FASTA -> (record_uid, side)
    with open(f"{W}/indels.fna", "w") as out:
        for name, seq in fasta(f"{a.release}/complete_indels_ge500bp.fna"):
            name = name.split()[0]
            f = name.split("|")
            uid = "|".join(f[:2])
            if uid not in rec:
                continue
            side = f[2] if len(f) > 2 else {"DEL": "removed", "INS": "inserted"}[rec[uid]["type"]]
            safe = name.replace("|", "__")
            assert safe not in seqs
            seqs[safe] = (uid, side, len(seq))
            out.write(f">{safe}\n{seq}\n")
    missing = set(rec) - {u for u, _, _ in seqs.values()}
    assert not missing, sorted(missing)[:5]
    subprocess.run(f"pyrodigal -p meta -j 8 -i {W}/indels.fna -a {W}/pyrodigal.faa -o /dev/null", shell=True, check=True)
    # Identical protein sequences (the same element in several genomes, the two sides of an INS / DEL pair) are searched
    # once: column `rep` names the protein whose sequence went into reps.faa, the table step reads the hits of `rep`.
    n, rep_of = 0, {}
    with open(f"{W}/reps.faa", "w") as faa, open(f"{OUT}/proteins.tsv", "w") as tab:
        tab.write("\t".join(["protein", "record_uid", "side", "side_bp", "gene_start", "gene_end", "strand", "partial",
                             "aa"] + REC_COLS + ["rep"]) + "\n")
        for head, seq in fasta(f"{W}/pyrodigal.faa"):
            f = head.split(" # ")
            pid, seq = f[0], seq.rstrip("*")
            uid, side, bp = seqs[pid.rsplit("_", 1)[0]]
            partial = dict(x.split("=") for x in f[4].split(";") if "=" in x)["partial"]
            if seq not in rep_of:
                rep_of[seq] = pid
                faa.write(f">{pid}\n{seq}\n")
            tab.write("\t".join([pid, uid, side, str(bp), f[1], f[2], "+" if f[3] == "1" else "-", partial,
                                 str(len(seq))] + [rec[uid][c] for c in REC_COLS] + [rep_of[seq]]) + "\n")
            n += 1
    print(f"{a.host_group}: {len(rec)} records in {len({r['genome_id'] for r in rec.values()})} genomes, "
          f"{len(seqs)} sequences, {sum(b for _, _, b in seqs.values())} bp, {n} proteins, {len(rep_of)} distinct")
else:
    prot = list(csv.DictReader(open(f"{OUT}/proteins.tsv"), delimiter="\t"))
    go = {}
    for l in open(f"{W}/foldseek/swissprot_go.tsv"):
        f = l.rstrip("\n").split("\t")
        go[f[0]] = (f[1], f[2])
    nhit, best, acc = collections.Counter(), {}, {}
    files = sorted(glob.glob(f"{W}/foldseek/swissprot_*.m8"))
    assert files
    for fn in files:
        for l in open(fn):
            f = l.rstrip("\n").split("\t")
            q, bits = f[0], float(f[11])
            nhit[q] += 1
            if q not in best or bits > float(best[q][11]):
                best[q] = f
            if float(f[10]) <= MAX_E and float(f[12]) >= MIN_COV and float(f[13]) >= MIN_COV and \
                    (q not in acc or bits > float(acc[q][11])):
                acc[q] = f

    def hit(f):
        if f is None:
            return [""] * 9
        ac = f[1].replace("AF-", "").split("-F")[0]
        entry, terms = go.get(ac, ("", ""))
        return [ac, entry, f[14].split(" ", 1)[1] if " " in f[14] else f[14], f[2], f[10], f[11], f[12], f[13], terms]
    hcols = ["accession", "entry", "description", "fident", "evalue", "bits", "qcov", "tcov", "go"]
    with open(f"{OUT}/indel_foldseek_hits.tsv", "w") as out:
        out.write("\t".join(list(prot[0]) + ["n_hits"] + ["best_" + c for c in hcols] + ["accepted"] +
                            ["accepted_" + c for c in hcols]) + "\n")
        for p in prot:
            q = p.get("rep") or p["protein"]          # runs before 2026-11-20 evening have no rep column
            out.write("\t".join(list(p.values()) + [str(nhit[q])] + hit(best.get(q)) + ["1" if q in acc else "0"] +
                                hit(acc.get(q))) + "\n")
    recs = {p["record_uid"] for p in prot}

    def R(p):
        return p.get("rep") or p["protein"]
    rows = [("proteins", len(prot)), ("proteins_complete_gene", sum(p["partial"] == "00" for p in prot)),
            ("proteins_distinct_searched", len({R(p) for p in prot})),
            ("proteins_with_any_hit", sum(R(p) in best for p in prot)),
            ("proteins_with_accepted_hit", sum(R(p) in acc for p in prot)),
            ("proteins_with_accepted_hit_and_go", sum(bool(hit(acc.get(R(p)))[8]) for p in prot)),
            ("records_with_a_protein", len(recs)),
            ("records_with_accepted_hit", len({p["record_uid"] for p in prot if R(p) in acc})),
            ("hit_lines", sum(nhit.values())), ("m8_files", len(files))]
    with open(f"{OUT}/summary.tsv", "w") as out:
        for k, v in rows:
            out.write(f"{k}\t{v}\n")
            print(k, v, sep="\t")
