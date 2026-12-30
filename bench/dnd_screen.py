#!/usr/bin/env python
"""Which complete InDels of a release carry the DNA phosphorothioation system: the modification module DndABCDE and
the restriction module DndFGH (= DptFGH) (shuai 2026-12-12: "在我们的indel set查找，哪些包含 DndABCDE 和 DndFGH").

Models: DefenseFinder models 2.0.2 (Tesson et al. 2022), the two definitions of DefenseFinder/Dnd
  Dnd_ABCDE     DndB, DndC, DndD, DndE mandatory, DndA accessory (DndA is often replaced by the cell's IscS), >= 4
                genes, at most 5 other genes between two of them
  Dnd_ABCDEFGH  the same + DptF, DptG, DptH mandatory, >= 7 genes
and their eight profiles, each with its own GA cutoff. MacSyFinder is run as DefenseFinder runs it (GA cutoffs,
profile coverage >= 0.4), every record as one linear replicon (gembase).

Genes: no new gene calling. The release's side analysis (release/indel_mobility_gene_<date>_sides) holds the
pyrodigal genes of every record (REP: of each side) and of 5 kb of flank: context_genes.tsv (class in_element = at
least 50 % of the CDS inside the element; flank_edge; flank) and context_proteins.faa (in_element + flank_edge).
  systems   MacSyFinder on the in_element proteins only: a system reported here lies inside the InDel.
  genes     hmmsearch --cut_ga of the eight profiles on all proteins of context_proteins.faa, the best profile of a
            protein: shows the partial cases (a cluster cut by the boundary, DptFGH without DndBCDE, single genes).

Output (<out>/)
  dnd_gene_hits.tsv   one row per protein with a Dnd profile hit >= GA (in_element and flank_edge)
  dnd_systems.tsv     one row per MacSyFinder system (best solution), with its genes
  dnd_records.tsv     one row per record side with >= 1 Dnd gene in the element: the genes, the system, the category
                      (DndABCDE+DndFGH / DndABCDE / DndFGH_only / partial), the record's row of the release table
  summary.txt         the counts
  msf/                the MacSyFinder folder
"""
import argparse
import collections
import csv
import os
import subprocess
import sys

F = "/groups/banfield/projects/multienv/findel"
SIDES_DEFAULT = f"{F}/release/indel_mobility_gene_2026-11-24_sides"
RELEASE_DEFAULT = f"{F}/release/complete_indels_2026-11-24"
MODELS_DEFAULT = f"{F}/db/defense-finder-models_2.0.2"
BIN = "/home/shuaiw/miniconda3/envs/conjscan/bin"
PROFILES = ["Dnd__DndA", "Dnd__DndB", "Dnd__DndC", "Dnd__DndD", "Dnd__DndE",
            "Dnd_ABCDEFGH__DptF", "Dnd_ABCDEFGH__DptG", "Dnd_ABCDEFGH__DptH"]
SHORT = {p: p.split("__")[1] for p in PROFILES}
MOD = ["DndB", "DndC", "DndD", "DndE"]          # the mandatory genes of the modification module
RES = ["DptF", "DptG", "DptH"]                  # the restriction module (DndFGH)
ORDER = ["DndA"] + MOD + RES


def sh(cmd):
    print("+", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


def rows(path):
    with open(path, newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sides", default=SIDES_DEFAULT)
    ap.add_argument("--release", default=RELEASE_DEFAULT)
    ap.add_argument("--models-dir", default=MODELS_DEFAULT)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", default="12")
    a = ap.parse_args()
    W = a.out
    os.makedirs(W, exist_ok=True)
    os.environ["PATH"] = BIN + ":" + os.environ["PATH"]

    # the genes of every record side
    gene = {}
    for r in rows(f"{a.sides}/context_genes.tsv"):
        gene[r["protein"]] = r
    in_element = {p for p, r in gene.items() if r["class"] == "in_element"}
    n_all = n_in = 0
    with open(f"{a.sides}/context_proteins.faa") as fh, open(f"{W}/in_element.faa", "w") as out:
        keep = False
        for line in fh:
            if line[0] == ">":
                n_all += 1
                keep = line[1:].split()[0] in in_element
                n_in += keep
            if keep:
                out.write(line)
    print(f"proteins: {n_all} in context_proteins.faa, {n_in} in_element", flush=True)

    # 1. the systems: MacSyFinder on the in_element proteins
    prof = f"{a.models_dir}/defense-finder-models/profiles"
    if not os.path.exists(f"{W}/msf/best_solution.tsv"):
        sh(f"rm -rf {W}/msf && macsyfinder --db-type gembase --replicon-topology linear "
           f"--sequence-db {W}/in_element.faa --models-dir {a.models_dir} "
           f"--models defense-finder-models DefenseFinder/Dnd/Dnd_ABCDE DefenseFinder/Dnd/Dnd_ABCDEFGH "
           f"--coverage-profile 0.4 -w {a.threads} -o {W}/msf > {W}/msf.log 2>&1")

    # 2. the genes: hmmsearch --cut_ga on in_element + flank_edge
    sh("cat " + " ".join(f"{prof}/{p}.hmm" for p in PROFILES) + f" > {W}/dnd.hmm")
    sh(f"hmmsearch --cut_ga --cpu {a.threads} --domtblout {W}/dnd.domtbl -o /dev/null {W}/dnd.hmm "
       f"{a.sides}/context_proteins.faa")
    best = {}
    for line in open(f"{W}/dnd.domtbl"):
        if line[0] == "#":
            continue
        f = line.split()
        prot, tlen, q, qlen, ev, sc = f[0], int(f[2]), f[3], int(f[5]), float(f[6]), float(f[7])
        h = best.setdefault((prot, q), dict(protein=prot, profile=q, aa_len=tlen, qlen=qlen, evalue=ev, score=sc,
                                            hmm_from=10 ** 9, hmm_to=0))
        h["hmm_from"] = min(h["hmm_from"], int(f[15]))
        h["hmm_to"] = max(h["hmm_to"], int(f[16]))
    hits = {}
    for (prot, q), h in best.items():                       # the best profile of a protein
        if prot not in hits or h["score"] > hits[prot]["score"]:
            hits[prot] = h

    rec_info = {r["rec"]: r for r in rows(f"{a.sides}/records.tsv")}
    release = {r["record_uid"]: r for r in rows(f"{a.release}/complete_indels_ge500bp.tsv")}

    with open(f"{W}/dnd_gene_hits.tsv", "w") as out:
        cols = ["rec", "record_uid", "side", "protein", "gene", "class", "part", "start", "end", "strand", "aa_len",
                "partial", "score", "evalue", "profile_cov"]
        out.write("\t".join(cols) + "\n")
        for prot in sorted(hits):
            h, g = hits[prot], gene[prot]
            ri = rec_info[g["rec"]]
            h["gene"] = SHORT[h["profile"]]
            h["profile_cov"] = (h["hmm_to"] - h["hmm_from"] + 1) / h["qlen"]
            out.write("\t".join(str(x) for x in [
                g["rec"], ri["record_uid"], ri["side"], prot, h["gene"], g["class"], g["part"], g["start"],
                g["end"], g["strand"], g["aa_len"], g["partial"], h["score"], h["evalue"],
                f"{h['profile_cov']:.2f}"]) + "\n")

    # the MacSyFinder systems
    systems = collections.defaultdict(list)                  # rec -> [(model, sys_id, wholeness, [(gene, protein)])]
    by_sys = collections.OrderedDict()
    with open(f"{W}/msf/best_solution.tsv") as fh:
        lines = [l for l in fh if l.strip() and l[0] != "#"]
    for r in csv.DictReader(lines, delimiter="\t"):
        s = by_sys.setdefault(r["sys_id"], dict(rec=r["replicon"], model=r["model_fqn"].split("/")[-1],
                                                wholeness=r["sys_wholeness"], genes=[]))
        s["genes"].append((SHORT[r["gene_name"]], r["hit_id"]))
    with open(f"{W}/dnd_systems.tsv", "w") as out:
        out.write("rec\trecord_uid\tside\tsystem\tsys_id\twholeness\tn_genes\tgenes\n")
        for sid, s in by_sys.items():
            if s["rec"] not in rec_info:
                sys.exit(f"MacSyFinder replicon {s['rec']} is not a record id: the gembase names were not read "
                         f"as <rec>_<gene number>")
            ri = rec_info[s["rec"]]
            systems[s["rec"]].append(s)
            out.write("\t".join([s["rec"], ri["record_uid"], ri["side"], s["model"], sid, s["wholeness"],
                                 str(len(s["genes"])), ",".join(f"{g}:{p}" for g, p in s["genes"])]) + "\n")

    # one row per record side
    per_rec = collections.defaultdict(lambda: collections.defaultdict(list))
    for prot, h in hits.items():
        g = gene[prot]
        per_rec[g["rec"]][g["class"]].append((int(g["start"]), h["gene"], prot))
    rel_cols = ["dataset", "habitat", "sample", "genome_id", "contig", "host_group", "tax_phylum", "tax_class",
                "tax_genus", "type", "start", "end", "event_bp", "filter", "support", "af", "sv_class"]
    counts = collections.Counter()
    out_rows = []
    for rec in sorted(per_rec):
        inside = sorted(per_rec[rec].get("in_element", []))
        if not inside:
            continue
        ri = rec_info[rec]
        have = {g for _, g, _ in inside}
        models = {s["model"] for s in systems.get(rec, [])}
        if "Dnd_ABCDEFGH" in models:
            cat = "DndABCDE+DndFGH"
        elif "Dnd_ABCDE" in models and all(g in have for g in RES):
            cat = "DndABCDE+DndFGH_not_one_locus"       # both modules in the element, more than 5 genes apart
        elif "Dnd_ABCDE" in models:
            cat = "DndABCDE"
        elif all(g in have for g in RES) and not any(g in have for g in MOD):
            cat = "DndFGH_only"
        else:
            cat = "partial"
        counts[cat] += 1
        edge = sorted(per_rec[rec].get("flank_edge", []))
        rr = release[ri["record_uid"]]
        out_rows.append([rec, ri["record_uid"], ri["side"], ri["length"], cat,
                         ",".join(sorted(models)) or "-",
                         "".join(g[-1] if g in have else "-" for g in ORDER),
                         ",".join(g for _, g, _ in inside), ",".join(f"{g}:{p}" for _, g, p in inside),
                         ",".join(g for _, g, _ in edge) or "-", ri["class_in_element"], ri["n_genes_in"]]
                        + [rr[c] for c in rel_cols])
    rank = {"DndABCDE+DndFGH": 0, "DndABCDE+DndFGH_not_one_locus": 1, "DndABCDE": 2, "DndFGH_only": 3, "partial": 4}
    out_rows.sort(key=lambda r: (rank[r[4]], r[1]))
    with open(f"{W}/dnd_records.tsv", "w") as out:
        out.write("\t".join(["rec", "record_uid", "side", "side_bp", "category", "msf_systems", "genes_ABCDEFGH",
                             "genes_in_order", "proteins", "dnd_genes_flank_edge", "mobility_class_in_element",
                             "n_genes_in"] + rel_cols) + "\n")
        for r in out_rows:
            out.write("\t".join(str(x) for x in r) + "\n")

    with open(f"{W}/summary.txt", "w") as out:
        def p(s=""):
            print(s)
            out.write(s + "\n")
        p(f"release {a.release}: {len(release)} records, {len(rec_info)} record sides, {n_in} in_element proteins")
        p(f"proteins with a Dnd profile hit >= GA: {len(hits)} "
          f"(in_element {sum(gene[x]['class'] == 'in_element' for x in hits)})")
        per_gene = collections.Counter(h["gene"] for x, h in hits.items() if gene[x]["class"] == "in_element")
        p("in_element proteins per gene: " + ", ".join(f"{g} {per_gene[g]}" for g in ORDER))
        p("MacSyFinder systems: " + (", ".join(f"{k} {v}" for k, v in sorted(
            collections.Counter(s["model"] for s in by_sys.values()).items())) or "none"))
        p("record sides with >= 1 Dnd gene in the element, by category:")
        for cat in rank:
            p(f"  {cat}\t{counts[cat]}")
        p()
        for r in out_rows:
            if r[4] != "partial":
                p("\t".join(str(x) for x in r[:8] + r[12:]))


if __name__ == "__main__":
    main()
