"""Known reference elements from proMGE (Khedkar et al. 2022, NAR 50:3155, doi 10.1093/nar/gkac163) for the recombinase
trees of bench/indel_recombinase_tree.py (shuai 2026-11-09: "include these known elements, to better distinguish them").

Inputs (db/promge/, README there): mge_profile.tsv.gz (one row per MGE: recombinase subfamily, mge_category),
mge100_clusters.tsv.gz (non-redundant representatives), genomes_taxonomy.tsv.gz, hmm/ = the six proMGE HMMs (ser_tn =
c1_n1ser, ser_ce = c2_n1ser, ser_lsr = c3_n1ser, huh_y1, huh_y2, cas1 = Casposons) + hmm/tyr_TRdb.hmm (the 20 tyrosine
recombinase subgroups of Smyshlyaev et al. 2021, Mol Syst Biol 17:e9880, Source Data; proMGE's Tyr labels).

Steps:
  select   one row per reference: MGEs that are mge100 representatives, carry exactly ONE recombinase, and whose
           recombinase is a serine / tyrosine / HUH / Cas1 subfamily (the generic Pfam label Phage_integrase included:
           proMGE gives it to tyrosine integrases outside the 20 subgroups, mostly phages). Per (subfamily x category)
           cell: 4 MGEs (8 for the serine subfamilies: only three of them, and 118 of our serine tips are CPR LSRs) when
           the cell holds >= 1000 MGEs, else 2; picked round-robin over GTDB phyla (the phyla of our hosts first:
           Patescibacteria, DPANN, Proteobacteria, Firmicutes, Firmicutes_A, Actinobacteriota, Bacteroidota), seeded.
  extract  stream mge100.fna.gz from proMGE (34 GB, never stored) and keep the selected sequences (SLURM job).
  genes    pyrodigal (meta) on each reference; hmmsearch --cut_ga with the subfamily HMMs and the Pfam 36 recombinase
           set; the reference's gene = the ORF whose best subfamily hit equals the reference's proMGE label (for the
           label Phage_integrase: the best Phage_integrase ORF without any subgroup hit). Unmatched references are
           listed in refs_genes.tsv and dropped; identical proteins of one cell are kept once.
usage: python bench/promge_refs.py select|extract|genes [--out DIR]   (env finddel)
"""
import argparse, collections, csv, gzip, os, random, re, subprocess, sys, urllib.request

DB = "/groups/banfield/projects/multienv/findel/db/promge"
RECOMB = "/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/IE_recombinase_tree/recomb.hmm"
OUT = "/groups/banfield/projects/multienv/findel/batch/runs/2026-11-05_a2a5675/indel5k_recombinase_tree/promge_refs"
URL = "https://promge.embl.de/data/mge100.fna.gz"
SER = {"c1_n1ser": "ser_tn", "c2_n1ser": "ser_ce", "c3_n1ser": "ser_lsr"}
TYR = ["Arch1", "Arch2", "Int_BPP-1", "Int_Brujita", "TnpR", "Int_CTnDOT", "Candidate", "Cyan", "Int_Des", "IntKX",
       "Integron", "Myc", "Int_P2", "RitA", "RitB", "RitC", "Int_SXT", "Int_Tn916", "TnpA", "Xer"]
HUH = {"huh_y1": "huh_y1", "huh_y2": "huh_y2", "Casposons": "cas1"}
FAMILY = {**{k: "serine_recombinase" for k in SER}, **{k: "tyrosine_recombinase" for k in TYR},
          "Phage_integrase": "tyrosine_recombinase", **{k: "HUH_Cas1" for k in HUH}}
# GTDB phylum names (genomes_taxonomy.tsv): the phyla of our tips first, CPR and DPANN before the gut phyla
PRIORITY = ["Patescibacteria", "Nanoarchaeota", "Aenigmatarchaeota", "Micrarchaeota", "Proteobacteria", "Firmicutes",
            "Firmicutes_A", "Actinobacteriota", "Bacteroidota", "Firmicutes_C"]
SEED, RESERVOIR = 20261109, 3000


def opener(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def select(out):
    reps = set()
    with opener(f"{DB}/mge100_clusters.tsv.gz") as f:
        next(f)
        for l in f:
            c = l.rstrip("\n").split("\t")
            if c[1] == c[2]:
                reps.add(c[2])
    print(len(reps), "mge100 representatives", flush=True)
    tax = {}
    with opener(f"{DB}/genomes_taxonomy.tsv.gz") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tax[r["genome"]] = r
    rng = random.Random(SEED)
    pool, seen = collections.defaultdict(list), collections.Counter()
    with opener(f"{DB}/mge_profile.tsv.gz") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            rec = r["recombinase"]
            if rec not in FAMILY or ";" in r["mge_category"]:
                continue
            mid = "MGE_" + r["mge_genome_position"]
            if mid not in reps:
                continue
            cell = (rec, r["mge_category"]); seen[cell] += 1; k = seen[cell]
            if len(pool[cell]) < RESERVOIR:
                pool[cell].append((mid, r))
            else:
                j = rng.randrange(k)
                if j < RESERVOIR:
                    pool[cell][j] = (mid, r)
    rows = []
    for cell in sorted(pool):
        n = (8 if FAMILY[cell[0]] == "serine_recombinase" else 4) if seen[cell] >= 1000 else 2
        byp = collections.defaultdict(list)
        for mid, r in pool[cell]:
            byp[tax.get(r["genome"], {}).get("phylum", "") or "unknown"].append((mid, r))
        for v in byp.values():
            rng.shuffle(v)
        order = [p for p in PRIORITY if p in byp] + sorted((p for p in byp if p not in PRIORITY), key=lambda p: -len(byp[p]))
        picked, i = [], 0
        while len(picked) < n and any(byp[p] for p in order):
            p = order[i % len(order)]; i += 1
            if byp[p]:
                picked.append(byp[p].pop())
        for mid, r in picked:
            t = tax.get(r["genome"], {})
            rows.append(dict(ref_id=mid, subfamily=SER.get(cell[0], HUH.get(cell[0], cell[0])), promge_label=cell[0],
                             family=FAMILY[cell[0]], mge_category=cell[1], cell_size=seen[cell], genome=r["genome"],
                             species=r["species"], phylum=t.get("phylum", ""), klass=t.get("class", ""),
                             mge_length=r["mge_length"], cluster_id=r["cluster_id"]))
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/refs_selected.tsv", "w") as o:
        w = csv.DictWriter(o, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    print(len(rows), "references in", len(pool), "cells;", collections.Counter(r["family"] for r in rows), flush=True)


def extract(out):
    want = {r["ref_id"] for r in csv.DictReader(open(f"{out}/refs_selected.tsv"), delimiter="\t")}
    got, keep = 0, False
    with urllib.request.urlopen(URL) as resp, gzip.open(resp, "rt") as f, open(f"{out}/refs.fna.tmp", "w") as o:
        for l in f:
            if l[0] == ">":
                keep = l[1:].split()[0] in want
                got += keep
                if keep:
                    o.write(l)
                if got == len(want) and not keep:
                    break
            elif keep:
                o.write(l)
    os.replace(f"{out}/refs.fna.tmp", f"{out}/refs.fna")
    print(got, "of", len(want), "references extracted", flush=True)


def read_fasta(fn):
    d, n = {}, None
    for l in open(fn):
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def genes(out):
    import pyrodigal
    sel = {r["ref_id"]: r for r in csv.DictReader(open(f"{out}/refs_selected.tsv"), delimiter="\t")}
    seqs = read_fasta(f"{out}/refs.fna")
    finder = pyrodigal.GeneFinder(meta=True); orfs = {}
    with open(f"{out}/refs_orfs.faa", "w") as o:
        for rid, s in seqs.items():
            for i, g in enumerate(finder.find_genes(s.encode())):
                n = f"{rid}#orf{i}"; orfs[n] = g.translate().rstrip("*"); o.write(f">{n}\n{orfs[n]}\n")
    cpu = os.environ.get("SLURM_CPUS_ON_NODE", "8")
    sub = f"{DB}/hmm/subfamilies_all.hmm"   # the 26 HMMs through hmmconvert (TRdb is HMMER3/b: no mixed file)
    for name, hmm in (("subfamily", sub), ("pfam", RECOMB)):
        subprocess.run(f"hmmsearch --cpu {cpu} --cut_ga --noali --tblout {out}/refs_orfs.{name}.tbl -o /dev/null "
                       f"{hmm} {out}/refs_orfs.faa", shell=True, check=True)
    best = subfamily_hits(f"{out}/refs_orfs.subfamily.tbl")
    pfam = collections.defaultdict(dict)
    for l in open(f"{out}/refs_orfs.pfam.tbl"):
        if not l.startswith("#"):
            f = l.split(); pfam[f[0]][f[2]] = float(f[5])
    rows, kept, prot = [], set(), {}
    for rid, r in sel.items():
        cand = [n for n in orfs if n.startswith(rid + "#")]
        if r["promge_label"] == "Phage_integrase":
            ok = [(pfam[n]["Phage_integrase"], n) for n in cand if "Phage_integrase" in pfam[n] and n not in best]
        else:
            ok = [(best[n][1], n) for n in cand if n in best and best[n][0] == r["subfamily"]]
        if rid not in seqs:
            rows.append(dict(r, gene="", aa=0, note="not in mge100.fna")); continue
        if not ok:
            rows.append(dict(r, gene="", aa=0, note="no ORF with the labelled subfamily as best hit")); continue
        sc, n = max(ok); key = (r["promge_label"], r["mge_category"], orfs[n])
        note = "identical protein already kept for this cell" if key in kept else ""
        kept.add(key)
        rows.append(dict(r, gene=n, aa=len(orfs[n]), score=sc, note=note))
        if not note:
            prot[rid] = orfs[n]
    with open(f"{out}/refs_genes.tsv", "w") as o:
        cols = list(dict.fromkeys(k for r in rows for k in r))
        w = csv.DictWriter(o, cols, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)
    with open(f"{out}/refs_proteins.faa", "w") as o:
        for rid, aa in prot.items():
            o.write(f">{rid}\n{aa}\n")
    print(len(prot), "reference proteins;", collections.Counter(r["note"] or "kept" for r in rows), flush=True)


def subfamily_hits(tbl):
    """ORF -> (subfamily, score) of its best-scoring subfamily HMM (proMGE NAMEs mapped to the file names)."""
    names = {"c1_n1ser": "ser_tn", "c2_n1ser": "ser_ce", "c3_n1ser": "ser_lsr", "Casposons": "cas1"}
    best = {}
    for l in open(tbl):
        if l.startswith("#"):
            continue
        f = l.split(); n, q, sc = f[0], names.get(f[2], f[2]), float(f[5])
        if n not in best or sc > best[n][1]:
            best[n] = (q, sc)
    return best


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["select", "extract", "genes"]); ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    {"select": select, "extract": extract, "genes": genes}[a.step](a.out)
