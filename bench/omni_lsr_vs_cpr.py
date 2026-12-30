#!/usr/bin/env python
"""Are the Omnitrophota LSRs CPR-like? (shuai 2026-11-23: "so Omnitrophota also has many LSR elements, are they similar
to CPR ones?")

Queries: every LSR protein (pattern_common.classify_protein == "LSR") of an Omnitrophota InDel element of the linear round
(bench/linear_element_derep.py ie/ folders) and every LSR gene of a circular Omnitrophota genome in the census
lsr_genome_census/2026-11-21/genes.tsv (kind LSR).
Database: the whole census (2,121 genome LSRs: CPR, other bacteria, archaea, viruses) + the LSR proteins of the linear CPR /
DPANN InDel elements. mmseqs easy-search -s 7.5, e <= 1e-5. Per query: the best hit of each host class other than the
query itself and its own copies (identity 1.0 over >= 95 % of both = same protein): CPR, Omnitrophota, other bacteria;
nearest = the best of these. Writes <out>/hits.tsv (per query) and prints a summary.
usage (env finddel): python bench/omni_lsr_vs_cpr.py <out dir>
"""
import collections
import csv
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
IE = {"CPR_DPANN": f"{F}/bench/linear_element_derep_2026-11-23/ie", "Omnitrophota": f"{F}/bench/linear_element_derep_2026-11-23_omni/ie"}
CENSUS = f"{F}/lsr_genome_census/2026-11-21/genes.tsv"
MMSEQS = "/home/shuaiw/miniconda3/envs/eggnog/bin/mmseqs"
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)


def fasta(p):
    s, n = {}, None
    for line in open(p):
        if line[0] == ">":
            n = line[1:].split()[0]
            s[n] = []
        else:
            s[n].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in s.items()}


seq, info = {}, {}
for key, d in IE.items():
    pf = collections.defaultdict(set)
    for line in open(f"{d}/mob.domtbl"):
        if line[0] != "#":
            f = line.split()
            pf[f[0]].add(f[3])
    rec = {r["rec"]: r for r in csv.DictReader(open(f"{d}/records.tsv"), delimiter="\t")}
    prot = fasta(f"{d}/context_proteins.faa")
    for g in csv.DictReader(open(f"{d}/context_genes.tsv"), delimiter="\t"):
        if g["class"] == "flank" or classify_protein(sorted(pf.get(g["protein"], ())), int(g["aa_len"]))[0] != "LSR":
            continue
        r = rec[g["rec"]]
        grp = "Omnitrophota" if key == "Omnitrophota" else r["host_group"]
        n = f"linear|{grp}|{g['protein']}"
        seq[n] = prot[g["protein"]]
        info[n] = dict(source="linear InDel", group=grp, genome=r["genome_id"], record=r["record_uid"], site=r["tRNA_junction_class"],
                       tRNA=r["tRNA"], aa=len(seq[n]))
for r in csv.DictReader(open(CENSUS), delimiter="\t"):
    if r["kind"] != "LSR":
        continue
    grp = "Omnitrophota" if r["phylum"] == "Omnitrophota" else r["host_group"]
    n = f"genome|{grp}|{r['gene']}".replace(" ", "_")
    seq[n] = r["seq"].rstrip("*")
    info[n] = dict(source="circular genome", group=grp, genome=r["genome"], record="", site="tRNA 3' end" if r["at_tRNA"] == "1" else "",
                   tRNA=r["tRNA"] if r["at_tRNA"] == "1" else "", aa=len(seq[n]))
with open(f"{OUT}/db.faa", "w") as fo:
    for n, s in seq.items():
        fo.write(f">{n}\n{s}\n")
q = [n for n in seq if info[n]["group"] == "Omnitrophota"]
with open(f"{OUT}/query.faa", "w") as fo:
    for n in q:
        fo.write(f">{n}\n{seq[n]}\n")
m8 = f"{OUT}/hits.m8"
if not os.path.exists(m8):
    subprocess.run([MMSEQS, "easy-search", f"{OUT}/query.faa", f"{OUT}/db.faa", m8, f"{OUT}/tmp", "-s", "7.5", "-e", "1e-5",
                    "--max-seqs", "3000", "--format-output", "query,target,fident,alnlen,qcov,tcov,evalue,bits", "--threads", "12",
                    "-v", "1"], check=True)
best = collections.defaultdict(dict)
for line in open(m8):
    a, b, fid, alen, qc, tc, ev, bits = line.split("\t")
    fid, qc, tc = float(fid), float(qc), float(tc)
    if a == b or (fid >= 0.999 and qc >= 0.95 and tc >= 0.95):
        continue                                               # itself or its own copy
    g = info[b]["group"]
    cls = "CPR" if g == "CPR" else "Omnitrophota" if g == "Omnitrophota" else "other"
    if cls not in best[a] or float(bits) > best[a][cls][2]:
        best[a][cls] = (b, fid, float(bits), qc)
cols = ["query", "source", "genome", "record", "site", "tRNA", "aa", "nearest_class", "nearest_identity", "best_CPR", "CPR_identity",
        "CPR_qcov", "best_Omni", "Omni_identity", "best_other", "other_identity", "other_host"]
rows = []
for n in q:
    b = best.get(n, {})
    near = max(b, key=lambda c: b[c][2]) if b else ""
    h = lambda c, i: (b[c][i] if c in b else "")             # noqa: E731
    rows.append(dict(query=n, **{k: info[n][k] for k in ("source", "genome", "record", "site", "tRNA", "aa")}, nearest_class=near,
                     nearest_identity=f"{b[near][1]:.3f}" if near else "", best_CPR=h("CPR", 0),
                     CPR_identity=f"{b['CPR'][1]:.3f}" if "CPR" in b else "", CPR_qcov=h("CPR", 3), best_Omni=h("Omnitrophota", 0),
                     Omni_identity=f"{b['Omnitrophota'][1]:.3f}" if "Omnitrophota" in b else "", best_other=h("other", 0),
                     other_identity=f"{b['other'][1]:.3f}" if "other" in b else "",
                     other_host=info[b["other"][0]]["genome"] if "other" in b else ""))
with open(f"{OUT}/hits.tsv", "w") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t")
    w.writeheader()
    w.writerows(rows)
for src in ("linear InDel", "circular genome"):
    rs = [r for r in rows if r["source"] == src]
    print(src, len(rs), "Omnitrophota LSR proteins; nearest class", dict(collections.Counter(r["nearest_class"] for r in rs)),
          "; at tRNA 3' end", sum(1 for r in rs if "tRNA" in r["site"] or r["site"] == "3prime_end_of_tRNA"))
    for r in sorted(rs, key=lambda r: -float(r["CPR_identity"] or 0)):
        print("  ", r["query"].split("|")[-1], r["genome"], r["aa"], r["site"], r["tRNA"], "| CPR", r["CPR_identity"], "| Omni",
              r["Omni_identity"], "| other", r["other_identity"], r["other_host"])
