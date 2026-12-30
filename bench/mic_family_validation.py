#!/usr/bin/env python
"""Validate the Micrarchaeales tyrosine integrase clade: break the seeding circularity, census bacteria, place it.

Why: the clade of bench/plot_micrarchaeales_integrase_tree.py was recruited with an HMM (mic5.hmm) built from the
five integrases THIS STUDY found (4 distinct proteins, 2 organisms). Any statement of the form "137 of 138
Micrarchaeales integrases are in the clade" is then circular: those 137 entered the tree because they hit that HMM.
Three steps remove the circularity, the missing half of the census and the wrong rank word.

  reseed   Leave-our-sequences-out. For each replicate: sample k of the 137 GTDB Micrarchaeales clade members as the
           seed, mafft + hmmbuild, and search (i) all proteins of the 6,968 GTDB R226 archaeal representatives,
           (ii) our own five proteins, (iii) the 3,799 tyrosine recombinases of the release's InDel elements (an
           independent set, never filtered by any family HMM). An HMM that has never seen our integrases either
           recovers them or it does not; the recruited set is Micrarchaeales-specific or it is not. Neither answer
           can come from the seeding.
  denovo   No seed at all. Take every archaeal tyrosine recombinase (Pfam Phage_integrase, --cut_ga) of the same
           6,968 genomes plus our five, cluster all of them (mmseqs, several identity thresholds), and ask whether a
           cluster that holds our proteins emerges by itself and what lineages it holds. This test never uses
           mic5.hmm, so it cannot inherit its bias.
  bac      The census covered archaea only. Search mic5.hmm (and a reseeded HMM) against all proteins of the GTDB
           R226 bacterial representatives (136,646 genomes, 198 GB) and report carriage per genome. "Confined to
           Micrarchaeales" is unproven until this is done.
  place    These proteins all hit PF00589, so the group is a subfamily INSIDE the tyrosine recombinase family, not a
           new family. hmmscan the clade against the proMGE / TRdb recombinase subfamily HMMs and against Pfam 36 to
           say which described subfamily it falls in, or that it falls outside all of them.
  collate  Read the step outputs, write the tables of the report and the threshold sensitivity of the carriage.

Score threshold: the published panel used full-sequence score >= 300 with no justification; collate recomputes
carriage at 150 to 450 so the cliff can be seen to be independent of the cutoff.

Usage (env sv_bench; needs /shared/software/bin/{hmmsearch,hmmbuild,hmmscan,hmmfetch,mafft,mmseqs}):
  python bench/mic_family_validation.py --step reseed [--reps 10 --seed-size 20]
  python bench/mic_family_validation.py --step denovo
  python bench/mic_family_validation.py --step bac
  python bench/mic_family_validation.py --step place
  python bench/mic_family_validation.py --step collate
"""
import argparse
import collections
import csv
import os
import random
import subprocess
import sys

BIN = "/shared/software/bin"
GTDB = "/groups/diamond/databases/gtdb/R226"
AR_PROT = f"{GTDB}/gtdb_proteins_aa_reps_r226/archaea_all_proteins.faa"
BAC_PROT = f"{GTDB}/gtdb_proteins_aa_reps_r226/bacteria_all_proteins.faa"
AR_META = f"{GTDB}/ar53_metadata_r226.tsv"
BAC_META = f"{GTDB}/bac120_metadata_r226.tsv"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
PROMGE = "/groups/banfield/projects/multienv/findel/db/promge/hmm/subfamilies_all.hmm"
REP0 = "/groups/banfield/projects/multienv/findel/ladder/reports/dpann_indels_2026-11-20"
MIC5_HMM = f"{REP0}/mic5.hmm"
MIC5_FAA = f"{REP0}/mic5.faa"
TYR_ALL = f"{REP0}/tyr_all.faa"                      # 3,799 release element tyrosine recombinases (independent)
TYR_TSV = f"{REP0}/tyr_proteins.tsv"
OUT = "/groups/banfield/projects/multienv/findel/ladder/reports/mic_family_validation_2026-11-23"
WORK = f"{OUT}/work"
FAM137 = f"{WORK}/fam_mic137.faa"                    # the 137 GTDB Micrarchaeales members of the clade
SCORE = 300.0                                        # the published family threshold, tested in collate
THRESHOLDS = [150, 200, 250, 300, 350, 400, 450]
CPU = os.environ.get("SLURM_CPUS_ON_NODE", "4")


def sh(cmd, **kw):
    print("+ " + " ".join(cmd), flush=True)
    return subprocess.run(cmd, check=True, **kw)


def fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def write_faa(path, seqs):
    with open(path, "w") as o:
        for n, s in seqs.items():
            o.write(f">{n}\n{s}\n")


def tblout(path):
    """full-sequence rows of a hmmsearch --tblout file: (target, query, score, evalue)."""
    out = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) > 5:
            out.append((f[0], f[2], float(f[5]), float(f[4])))
    return out


def acc_of(protein):
    """GCA_000402775.1_AQSC01000043.1_27 -> GCA_000402775.1"""
    p = protein.split("_")
    return "_".join(p[:2]) if len(p) >= 2 else protein


def gtdb_tax(meta_path):
    """accession (GCA_x.y) -> dict(phylum, class, order, family, genus) for representatives only."""
    tax = {}
    with open(meta_path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            if r.get("gtdb_representative") != "t":
                continue
            acc = r["accession"].split("_", 1)[1] if r["accession"][:3] in ("GB_", "RS_") else r["accession"]
            d = {}
            for part in r["gtdb_taxonomy"].split(";"):
                if "__" in part:
                    k, v = part.split("__", 1)
                    d[k] = v
            tax[acc] = dict(phylum=d.get("p", ""), cls=d.get("c", ""), order=d.get("o", ""),
                            family=d.get("f", ""), genus=d.get("g", ""))
    return tax


def build_hmm(seqs, name, out_hmm):
    """mafft --auto + hmmbuild on a dict of sequences."""
    faa, aln = f"{WORK}/{name}.faa", f"{WORK}/{name}.aln"
    write_faa(faa, seqs)
    with open(aln, "w") as o:
        sh([f"{BIN}/mafft", "--auto", "--quiet", "--thread", CPU, faa], stdout=o)
    sh([f"{BIN}/hmmbuild", "-n", name, "--cpu", CPU, out_hmm, aln], stdout=subprocess.DEVNULL)
    return out_hmm


def search(hmm, db, out_tbl, extra=()):
    sh([f"{BIN}/hmmsearch", "--cpu", CPU, "-o", "/dev/null", "--tblout", out_tbl, *extra, hmm, db])
    return tblout(out_tbl)


# ----------------------------------------------------------------------------- reseed
def step_reseed(reps, k):
    """Leave-our-sequences-out: the seed never contains one of our proteins."""
    fam = fasta(FAM137)
    ours = fasta(MIC5_FAA)
    names = sorted(fam)
    assert len(names) == 137, len(names)
    ar_tax = gtdb_tax(AR_META)
    tyr_host = {}
    for r in csv.DictReader(open(TYR_TSV), delimiter="\t"):
        tyr_host[r["protein"]] = r["host_group"]
    rows, our_rows = [], []
    for rep in range(1, reps + 1):
        rng = random.Random(rep)
        seed = rng.sample(names, k)
        held = [n for n in names if n not in seed]
        tag = f"reseed{rep}"
        hmm = build_hmm({n: fam[n] for n in seed}, tag, f"{WORK}/{tag}.hmm")
        # (i) our five: recovered by an HMM that never saw them?
        hits_our = {t: s for t, q, s, e in search(hmm, MIC5_FAA, f"{WORK}/{tag}_ours.tbl")}
        for n in sorted(ours):
            our_rows.append(dict(replicate=rep, seed_size=k, protein=n, score=hits_our.get(n, 0.0),
                                 recovered=int(hits_our.get(n, 0.0) >= SCORE)))
        # (ii) all archaeal representative proteins
        ar = search(hmm, AR_PROT, f"{WORK}/{tag}_ar.tbl")
        ar_keep = [(t, s) for t, q, s, e in ar if s >= SCORE]
        held_found = sum(1 for n in held if any(t == n and s >= SCORE for t, s in ar_keep))
        gen = collections.defaultdict(float)
        for t, s in ar_keep:
            a = acc_of(t)
            gen[a] = max(gen[a], s)
        order_n = collections.Counter(ar_tax.get(a, {}).get("order", "?") for a in gen)
        # (iii) the independent release element recombinases
        ty = [(t, s) for t, q, s, e in search(hmm, TYR_ALL, f"{WORK}/{tag}_tyr.tbl") if s >= SCORE]
        ty_host = collections.Counter(tyr_host.get(t, "?") for t, s in ty)
        rows.append(dict(replicate=rep, seed_size=k, seed_from="GTDB Micrarchaeales clade members, ours excluded",
                         held_out=len(held), held_out_recovered=held_found,
                         our_proteins_recovered=sum(1 for r in our_rows if r["replicate"] == rep and r["recovered"]),
                         our_min_score=min(r["score"] for r in our_rows if r["replicate"] == rep),
                         archaeal_proteins_ge300=len(ar_keep), archaeal_genomes_ge300=len(gen),
                         genomes_micrarchaeales=order_n.get("Micrarchaeales", 0),
                         genomes_other_orders=sum(v for kk, v in order_n.items() if kk != "Micrarchaeales"),
                         other_orders=";".join(f"{kk}:{v}" for kk, v in sorted(order_n.items())
                                               if kk != "Micrarchaeales") or "none",
                         release_tyr_ge300=len(ty),
                         release_tyr_by_host=";".join(f"{kk}:{v}" for kk, v in sorted(ty_host.items())) or "none"))
        print(f"  rep {rep}: our 5 min score {rows[-1]['our_min_score']:.0f}, held-out "
              f"{held_found}/{len(held)}, archaeal genomes {len(gen)} "
              f"(Micrarchaeales {order_n.get('Micrarchaeales', 0)}), release tyr {len(ty)}", flush=True)
    wr(f"{OUT}/reseed_replicates.tsv", rows)
    wr(f"{OUT}/reseed_our_proteins.tsv", our_rows)


# ----------------------------------------------------------------------------- denovo
def step_denovo():
    """Seed-free: cluster every archaeal tyrosine recombinase and see whether the group appears by itself."""
    pf = f"{WORK}/PF00589.hmm"
    if not os.path.exists(pf):
        with open(pf, "w") as o:
            sh([f"{BIN}/hmmfetch", PFAM, "Phage_integrase"], stdout=o)
    tbl = f"{WORK}/ar_pf00589.tbl"
    if not os.path.exists(tbl):
        search(pf, AR_PROT, tbl, extra=("--cut_ga",))
    keep = {t for t, q, s, e in tblout(tbl)}
    print(f"archaeal tyrosine recombinases (PF00589 GA): {len(keep)}", flush=True)
    # pull the sequences out of the 5.5 GB file in one pass
    sub = f"{WORK}/ar_tyr.faa"
    if not os.path.exists(sub):
        with open(sub, "w") as o:
            on = False
            for line in open(AR_PROT):
                if line.startswith(">"):
                    on = line[1:].split()[0] in keep
                    if on:
                        o.write(">" + line[1:].split()[0] + "\n")
                elif on:
                    o.write(line)
    ours = fasta(MIC5_FAA)
    allf = f"{WORK}/denovo_in.faa"
    with open(allf, "w") as o:
        o.write(open(sub).read())
        for n, s in ours.items():
            o.write(f">{n}\n{s}\n")
    ar_tax = gtdb_tax(AR_META)
    rows = []
    for mid in (0.30, 0.40, 0.50):
        pre = f"{WORK}/clu{int(mid * 100)}"
        sh([f"{BIN}/mmseqs", "easy-cluster", allf, pre, f"{WORK}/mmtmp{int(mid * 100)}",
            "--min-seq-id", str(mid), "-c", "0.5", "--cov-mode", "0", "--threads", CPU, "-v", "1"])
        memb = collections.defaultdict(list)
        for line in open(f"{pre}_cluster.tsv"):
            r, m = line.split()
            memb[r].append(m)
        mine = [r for r, ms in memb.items() if any(m in ours for m in ms)]
        for r in mine:
            ms = memb[r]
            o_n = collections.Counter(ar_tax.get(acc_of(m), {}).get("order", "this study" if m in ours else "?")
                                      for m in ms)
            mic = o_n.get("Micrarchaeales", 0)
            rows.append(dict(min_seq_id=mid, cluster_rep=r, size=len(ms),
                             ours_in_cluster=sum(1 for m in ms if m in ours),
                             micrarchaeales=mic, other_orders=len(ms) - mic - sum(1 for m in ms if m in ours),
                             purity_micrarchaeales=round(mic / max(1, len(ms) - sum(1 for m in ms if m in ours)), 3),
                             composition=";".join(f"{kk}:{v}" for kk, v in o_n.most_common())))
            print(f"  id {mid}: cluster {r} size {len(ms)}, ours {rows[-1]['ours_in_cluster']}, "
                  f"Micrarchaeales {mic}", flush=True)
    wr(f"{OUT}/denovo_clusters.tsv", rows)


# ----------------------------------------------------------------------------- bacteria
def step_bac():
    """The missing half of the census: all GTDB R226 bacterial representatives."""
    hmms = f"{WORK}/census.hmm"
    with open(hmms, "w") as o:
        o.write(open(MIC5_HMM).read())
        r1 = f"{WORK}/reseed1.hmm"
        if os.path.exists(r1):
            o.write(open(r1).read())                 # confirmation with an HMM our proteins never seeded
    tbl = f"{WORK}/bac_census.tbl"
    search(hmms, BAC_PROT, tbl, extra=("-E", "1e-3"))
    print("bacterial search done, collating", flush=True)
    hits = tblout(tbl)
    bac_tax = gtdb_tax(BAC_META)
    rows = []
    for t, q, s, e in hits:
        a = acc_of(t)
        tx = bac_tax.get(a, {})
        rows.append(dict(protein=t, hmm=q, score=s, evalue=e, accession=a, phylum=tx.get("phylum", "?"),
                         cls=tx.get("cls", "?"), order=tx.get("order", "?"), genus=tx.get("genus", "?")))
    wr(f"{OUT}/bac_hits.tsv", rows)
    print(f"bacterial hits E<=1e-3: {len(rows)}; genomes {len({r['accession'] for r in rows})}; "
          f"score>=300: {sum(1 for r in rows if r['score'] >= SCORE)}", flush=True)
    with open(f"{OUT}/bac_total_genomes.txt", "w") as o:
        o.write(str(len(bac_tax)) + "\n")


# ----------------------------------------------------------------------------- place
def step_place():
    """Which described recombinase subfamily is this, and what rank word is right."""
    fam = fasta(FAM137)
    fam.update(fasta(MIC5_FAA))
    q = f"{WORK}/place_in.faa"
    write_faa(q, fam)
    rows = []
    for db, tag, extra in ((PROMGE, "proMGE_TRdb_subfamily", ("--cut_ga",)),
                           (PFAM, "Pfam36", ("--cut_ga",))):
        tbl = f"{WORK}/place_{tag}.tbl"
        if not os.path.exists(f"{db}.h3i"):
            sh([f"{BIN}/hmmpress", db])
        sh([f"{BIN}/hmmscan", "--cpu", CPU, "-o", "/dev/null", "--tblout", tbl, *extra, db, q])
        per = collections.defaultdict(list)
        for t, pq, s, e in tblout(tbl):
            per[pq].append((t, s))
        best = collections.Counter()
        for pq, hs in per.items():
            best[max(hs, key=lambda x: x[1])[0]] += 1
        for name, n in best.most_common():
            rows.append(dict(db=tag, best_hit=name, n_proteins=n, n_queries=len(fam),
                             share=round(n / len(fam), 3)))
            print(f"  {tag}: {name} best for {n}/{len(fam)}", flush=True)
        nohit = len(fam) - len(per)
        rows.append(dict(db=tag, best_hit="(no hit at GA)", n_proteins=nohit, n_queries=len(fam),
                         share=round(nohit / len(fam), 3)))
    wr(f"{OUT}/place_subfamily.tsv", rows)


# ----------------------------------------------------------------------------- collate
def step_collate():
    ar_tax = gtdb_tax(AR_META)
    gt = [r for r in csv.DictReader(open(f"{REP0}/mic_gtdb_hits.tsv"), delimiter="\t")]
    rows = []
    bac_rows = list(csv.DictReader(open(f"{OUT}/bac_hits.tsv"), delimiter="\t")) \
        if os.path.exists(f"{OUT}/bac_hits.tsv") else []
    n_bac = int(open(f"{OUT}/bac_total_genomes.txt").read()) if os.path.exists(f"{OUT}/bac_total_genomes.txt") else 0
    ar_tot = collections.Counter()
    for a, tx in ar_tax.items():
        ar_tot[lineage(tx)] += 1
    for th in THRESHOLDS:
        car = collections.defaultdict(set)
        for r in gt:
            if float(r["score"]) >= th:
                tx = ar_tax.get(r["acc"])
                if tx:
                    car[lineage(tx)].add(r["acc"])
        for lin, tot in sorted(ar_tot.items()):
            rows.append(dict(threshold=th, domain="Archaea", lineage=lin, carrying=len(car.get(lin, ())),
                             total=tot, percent=round(100 * len(car.get(lin, ())) / tot, 2)))
        bg = {r["accession"] for r in bac_rows if float(r["score"]) >= th and r["hmm"] == "MicInt"} \
            if bac_rows else set()
        if n_bac:
            rows.append(dict(threshold=th, domain="Bacteria", lineage="all bacteria", carrying=len(bg),
                             total=n_bac, percent=round(100 * len(bg) / n_bac, 4)))
    wr(f"{OUT}/carriage_by_threshold.tsv", rows)
    for th in (200, 300, 400):
        sel = [r for r in rows if r["threshold"] == th]
        print(f"score >= {th}: " + ", ".join(f"{r['lineage']} {r['carrying']}/{r['total']}" for r in sel), flush=True)


def lineage(tx):
    DPANN = {"Nanobdellota", "Aenigmatarchaeota", "Iainarchaeota", "Nanohalarchaeota", "Undinarchaeota",
             "Huberarchaeota", "B1Sed10-29", "Altiarchaeota", "EX4484-52"}
    if tx["order"] == "Micrarchaeales":
        return "Micrarchaeales"
    if tx["phylum"] == "Micrarchaeota":
        return "other Micrarchaeota"
    if tx["phylum"] in DPANN:
        return "other DPANN"
    return "other archaea"


def wr(path, rows):
    if not rows:
        print(f"no rows for {path}")
        return
    keys = list(rows[0])
    with open(path, "w", newline="") as o:
        w = csv.DictWriter(o, fieldnames=keys, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--step", required=True, choices=["reseed", "denovo", "bac", "place", "collate"])
    ap.add_argument("--reps", type=int, default=10)
    ap.add_argument("--seed-size", type=int, default=20)
    a = ap.parse_args()
    os.makedirs(WORK, exist_ok=True)
    print(f"step {a.step}, {CPU} threads", flush=True)
    {"reseed": lambda: step_reseed(a.reps, a.seed_size), "denovo": step_denovo, "bac": step_bac,
     "place": step_place, "collate": step_collate}[a.step]()
