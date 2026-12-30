#!/usr/bin/env python
"""Structure-based names for the unnamed genes of the 27 kb element shared by Microthrix parvicella (madison_200702a_252_C) and a
Saccharimonadia genome (madison_191009a_106_C) (Figure 4 panel d). Genes of the Microthrix track inside the element whose class in
genes.tsv is "unknown" (no Pfam-based name) are translated by their pyrodigal ORFs (the supplementary's input .faa, matched by the
coordinates of genes.tsv, length checked against the aa column), searched with foldseek in ProstT5 mode (3Di predicted from the
sequence, no 3D model; weights /shared/db/foldseek/latest/weights/05_12_2026, CPU, 12 threads) against AlphaFold/Swiss-Prot and the PDB
(/shared/db/foldseek/latest/db/), as scripts/run_cpr_foldseek_go_slurm.sh does for the CPR protein families.
Table (one row per query): best hit per database (lowest e-value; target, description, e-value, bits, identity, query / target coverage),
`accepted` = e-value <= 1e-5 and query and target coverage >= 0.6 (the rule of bench/fig3_cpr_data.py), `short_name` = SHORT_NAMES below
(written by reading the accepted hit's description; empty when the description says nothing about function).
The Saccharimonadia copy of the element is 99.99 % identical: the two genomes carry the same ORFs (a few differ only in the start
codon), so one run covers both tracks; the table lists the Saccharimonadia gene that pairs with each query (same ORF order, same
length +- 20 aa) for reference only.
usage: python bench/shared_element_foldseek.py [--out DIR] [--reuse]   (env sv_bench, login node, a few minutes)"""
import argparse, os, re, subprocess, sys, csv
import pandas as pd

F = "/groups/banfield/projects/multienv/findel"
SUP = "/home/shuaiw/Finddel/bench/figures/paper_final_v2/fig5_lsr_host/source_data/Fig3_supp2_supp3_shared_lsr_elements"
FS = "/shared/software/bin/foldseek"
IPCNS = "/usr/local/bin/singularity exec --ipc /shared/software/genomad/1.11.0/container/genomad.sif"
WEIGHTS = "/shared/db/foldseek/latest/weights/05_12_2026"
DBS = {"alphafold_swissprot": "/shared/db/foldseek/latest/db/alphafold_swissprot", "pdb": "/shared/db/foldseek/latest/db/pdb"}
GENOME, PAIR = "madison_200702a_252_C", "madison_191009a_106_C"
FMT = "query,target,fident,alnlen,qstart,qend,qlen,tstart,tend,tlen,evalue,bits,qcov,tcov,theader"
# short functional names, written by reading the accepted hit descriptions (see the table); filled after the first run
SHORT_NAMES = {"madison_200702a_252_C_18920_19672": "Zn metalloprotease"}   # hit: Putative peptide zinc metalloprotease protein YydH (AlphaFold/Swiss-Prot), e 1.6e-13, coverage 0.98 / 0.98


def read_faa(fn):
    seqs, k = {}, None
    for l in open(fn):
        if l.startswith(">"):
            f = l[1:].split(" # ")
            k = (int(f[1]), int(f[2])); seqs[k] = ""
        else:
            seqs[k] += l.strip()
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=f"{F}/shared_element_foldseek/2026-11-19")
    ap.add_argument("--reuse", action="store_true", help="reuse the foldseek results already in OUT/work")
    ap.add_argument("--threads", type=int, default=12)
    a = ap.parse_args()
    W = f"{a.out}/work"; os.makedirs(W, exist_ok=True)
    g = pd.read_csv(f"{SUP}/genes.tsv", sep="\t").fillna("")
    g = g[(g.panel == "a") & (g.inside_element == "yes")]
    up = g[(g.genome_id == GENOME) & (g["class"] == "unknown")].reset_index(drop=True)
    prot = read_faa(f"{SUP}/input/a.{GENOME}.faa")
    rows = []
    with open(f"{W}/queries.faa", "w") as fa:
        for r in up.itertuples():
            s = prot[(r.start, r.end)].rstrip("*")
            assert len(s) in (r.aa, r.aa - 1, r.aa + 1), (r.start, r.end, len(s), r.aa)
            q = f"{GENOME}_{r.start}_{r.end}"
            fa.write(f">{q}\n{s}\n"); rows.append(dict(query=q, genome_id=GENOME, start=r.start, end=r.end, strand=r.strand, aa=len(s)))
    pg = g[g.genome_id == PAIR]
    # the same gene in the other track: the element is collinear, so a gene call of the other genome on the same strand at
    # the constant coordinate offset between the two tracks (the most frequent start difference of equally long genes) and
    # of the same length (+- 15 aa: the two genomes differ in a few gene calls). No such call = "no matching gene call".
    import collections
    mg = g[g.genome_id == GENOME]
    off = collections.Counter(int(y.start - x.start) for x in mg.itertuples() for y in pg.itertuples()
                              if x.aa == y.aa and x.strand == y.strand).most_common(1)[0][0]
    for r in rows:
        c = pg[(pg.strand == r["strand"]) & ((pg.start - r["start"] - off).abs() <= 60) & ((pg.end - r["end"] - off).abs() <= 60)
               & ((pg.aa - r["aa"]).abs() <= 15)]
        r["pair_gene_in_other_genome"] = (f"{c.iloc[0].genome_id}:{c.iloc[0].start}-{c.iloc[0].end} ({c.iloc[0].aa} aa)"
                                          if len(c) else "no matching gene call")
    if not (a.reuse and all(os.path.exists(f"{W}/{d}.m8") for d in DBS)):
        tmp = f"{W}/tmp"; os.makedirs(tmp, exist_ok=True)
        subprocess.run(f"{IPCNS} {FS} createdb {W}/queries.faa {W}/q --prostt5-model {WEIGHTS} --threads {a.threads} -v 2", shell=True, check=True)
        for d, db in DBS.items():
            subprocess.run(f"{FS} search {W}/q {db} {W}/res_{d} {tmp} -e 1e-3 --threads {a.threads} -v 2", shell=True, check=True)
            subprocess.run(f"{FS} convertalis {W}/q {db} {W}/res_{d} {W}/{d}.m8 --threads {a.threads} -v 2 --format-output {FMT}", shell=True, check=True)
    cols = FMT.split(",")
    for r in rows:
        r["accepted"] = 0; r["short_name"] = ""; r["best_accepted_db"] = ""
    for d in DBS:
        m = pd.read_csv(f"{W}/{d}.m8", sep="\t", header=None, names=cols) if os.path.getsize(f"{W}/{d}.m8") else pd.DataFrame(columns=cols)
        best = m.sort_values(["evalue", "bits"], ascending=[True, False]).drop_duplicates("query") if len(m) else m
        bq = best.set_index("query") if len(best) else best
        for r in rows:
            h = bq.loc[r["query"]] if len(best) and r["query"] in bq.index else None
            for k in ("target", "description", "evalue", "bits", "identity", "qcov", "tcov"):
                r[f"{d}_{k}"] = ""
            if h is not None:
                r.update({f"{d}_target": re.sub(r"^AF-|-F\d+-model_v\d+$", "", h.target), f"{d}_description": str(h.theader).split(" ", 1)[-1], f"{d}_evalue": h.evalue,
                          f"{d}_bits": h.bits, f"{d}_identity": h.fident, f"{d}_qcov": h.qcov, f"{d}_tcov": h.tcov})
                ok = h.evalue <= 1e-5 and h.qcov >= 0.6 and h.tcov >= 0.6
                r[f"{d}_accepted"] = int(ok)
                if ok and not r["accepted"]:
                    r["accepted"] = 1; r["best_accepted_db"] = d
            else:
                r[f"{d}_accepted"] = 0
    for r in rows:
        r["short_name"] = SHORT_NAMES.get(r["query"], "")
    t = pd.DataFrame(rows)
    t.to_csv(f"{a.out}/shared_element_foldseek.tsv", sep="\t", index=False)
    print(f"{len(t)} unnamed genes of the Microthrix track in the element; accepted {int(t.accepted.sum())}; with short_name {int((t.short_name != '').sum())}")
    pd.set_option("display.width", 250, "display.max_colwidth", 60)
    print(t[["query", "aa", "accepted", "short_name", "alphafold_swissprot_description", "alphafold_swissprot_evalue", "alphafold_swissprot_qcov", "alphafold_swissprot_tcov",
             "pdb_description", "pdb_evalue", "pdb_qcov", "pdb_tcov"]].to_string())


if __name__ == "__main__":
    main()
