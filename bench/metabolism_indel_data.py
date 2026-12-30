#!/usr/bin/env python
"""Metabolism genes on the complete InDels of the release, every genome and habitat (shuai 2026-11-12).

Input: release/complete_indels_2026-11-11 (table) and the proteins of every InDel sequence (pyrodigal -p meta; DEL = removed,
INS = inserted, REP = both sides) written by bench/metal_indel_data.py (<metal fig dir>/work/all_indels.faa).

Steps (each skipped when its output exists in <out dir>/work):
  1. KOfam (/shared/db/kegg/kofam/latest, 26,899 profiles) on all proteins with pyhmmer; a protein gets a KO when its score reaches
     the KO's own adaptive threshold (ko_list: full-sequence or best-domain score); the best-scoring KO is kept. KOs without a
     threshold are not used.
  2. KO -> KEGG pathway from ko00001.keg (KEGG FTP 2020-02-10). A gene is "metabolism" when its KO sits in a pathway map of
     A09100 Metabolism (B 09101-09111). NOT metabolism here although KEGG files them in a map: the DNA methyltransferases and
     nucleases of restriction-modification / phage DNA modification (NOT_METAB), which are defence, not metabolism.
  3. per record: the metabolism genes, their KEGG categories and pathways.

Output in <out dir>: metabolism_indel_genes.tsv (one row per metabolism gene), metabolism_indel_records.tsv (one row per record
with >= 1 metabolism gene, with the release columns), metabolism_all_records.tsv (every record of the release: n CDS, n KO,
n metabolism genes).
usage: python bench/metabolism_indel_data.py <out dir> [threads]     (env finddel)
       python bench/metabolism_indel_data.py <out dir> <threads> <first KO> <task> <n tasks>     (one chunk of step 1, scripts/run_metabolism_kofam_slurm.sh)
"""
import collections
import csv
import os
import re
import sys

OUT = sys.argv[1]
CPU = int(sys.argv[2]) if len(sys.argv) > 2 else 12
PART = sys.argv[3:6]  # optional: <first KO> <task index> <n tasks>
W = f"{OUT}/work"
os.makedirs(W, exist_ok=True)
# METAB_REL / METAB_FAA: another release and its proteins (2026-11-18: the increment of release 2026-11-16, where the KOfam search
# runs on the proteins of the 9,082 new records only and kofam_hits.tsv is the old hits plus the new ones)
REL = os.environ.get("METAB_REL", "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-11")
FAA = os.environ.get("METAB_FAA", "/groups/banfield/projects/multienv/findel/bench/figures/metal_indels/work/all_indels.faa")
KOFAM = "/shared/db/kegg/kofam/latest"
KEG = f"{W}/ko/ko00001.keg"  # tar -xzf /shared/db/kegg/ftp/latest/brite/ko.tar.gz ko/ko00001.keg
# KOs that KEGG places in a metabolic map (cysteine / methionine, pyrimidine ...) but that are DNA modification / defence
NOT_METAB = {"K00558": "DNA (cytosine-5)-methyltransferase (R-M)", "K17398": "DNMT3A", "K17399": "DNMT3B", "K00571": "N6-adenine MTase",
             "K07319": "adenine-specific MTase", "K00590": "N4-cytosine MTase", "K06223": "Dam", "K13581": "CcrM"}
csv.field_size_limit(10 ** 9)


def name(x):
    return x.decode() if isinstance(x, bytes) else x


def read_thresholds():
    thr = {}
    for r in csv.DictReader(open(f"{KOFAM}/metadata/ko_list"), delimiter="\t"):
        if r["threshold"] != "-":
            thr[r["knum"]] = (float(r["threshold"]), r["score_type"], r["definition"])
    return thr


def step_kofam():
    out = f"{W}/kofam_hits.tsv"
    if os.path.exists(out):
        return out
    import pyhmmer
    thr = read_thresholds()
    if PART:  # SLURM array task: the KOs >= PART[0], every PART[2]-th one from offset PART[1]; the parts are concatenated into kofam_hits.tsv
        kos = set(sorted(k for k in thr if k >= PART[0])[int(PART[1])::int(PART[2])])
        thr = {k: v for k, v in thr.items() if k in kos}
        out = f"{W}/kofam_part_{PART[1]}_of_{PART[2]}.tsv"
    with pyhmmer.easel.SequenceFile(FAA, digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as sf:
        seqs = sf.read_block()
    with pyhmmer.plan7.HMMFile(f"{KOFAM}/hmm/kofam.all.hmm") as hf, open(out + ".tmp", "w") as fo:
        fo.write("protein\tko\tscore\tbest_domain_score\tevalue\tthreshold\tscore_type\n")
        hmms = (h for h in hf if name(h.name) in thr)
        for hits in pyhmmer.hmmsearch(hmms, seqs, cpus=CPU, E=1e-3):
            ko = name(hits.query.name)
            t, st, _ = thr[ko]
            for h in hits:
                dom = max((d.score for d in h.domains), default=0.0)
                s = h.score if st == "full" else dom
                if s >= t:
                    fo.write(f"{name(h.name)}\t{ko}\t{h.score:.1f}\t{dom:.1f}\t{h.evalue:.2g}\t{t}\t{st}\n")
    os.rename(out + ".tmp", out)
    return out


def read_keg():
    """ko -> list of (A, B, pathway) for every placement in ko00001."""
    place = collections.defaultdict(list)
    a = b = c = ""
    for l in open(KEG):
        if l.startswith("A"):
            a = l[1:].strip()
        elif l.startswith("B  "):
            b = l[3:].strip()
        elif l.startswith("C    "):
            c = re.sub(r"\s*\[(PATH|BR):.*\]$", "", l[5:].strip())
        elif l.startswith("D      "):
            place[l.split()[1]].append((a, b, c))
    return place


def main():
    hits_fn = step_kofam()
    if PART:
        return
    thr = read_thresholds()
    place = read_keg()
    best = {}
    for r in csv.DictReader(open(hits_fn), delimiter="\t"):
        s = float(r["score"])
        if r["protein"] not in best or s > best[r["protein"]][1]:
            best[r["protein"]] = (r["ko"], s, r["evalue"])
    coords, ncds = {}, collections.Counter()
    for l in open(FAA):
        if l[0] == ">":
            f = l[1:].split(" # ")
            coords[f[0]] = (f[1], f[2], "+" if f[3].strip() == "1" else "-")
            ncds[f[0].rsplit("_", 1)[0]] += 1
    rel = {r["record_uid"]: r for r in csv.DictReader(open(f"{REL}/complete_indels_ge500bp.tsv"), delimiter="\t")}
    genes = collections.defaultdict(list)
    nko = collections.Counter()
    for p, (ko, s, e) in best.items():
        seq = p.rsplit("_", 1)[0]
        nko[seq] += 1
        met = [(b, c) for a, b, c in place.get(ko, []) if a.startswith("09100") and not b.startswith("09112")]
        if not met or ko in NOT_METAB:
            continue
        uid, side = (seq.rsplit("|", 1) + [""])[:2] if seq.count("|") == 2 else (seq, "")
        cats = sorted({b.split(" ", 1)[1] for b, c in met})
        paths = sorted({c for b, c in met})
        genes[uid].append(dict(record_uid=uid, side=side, protein=p, start=coords[p][0], end=coords[p][1], strand=coords[p][2], ko=ko, score=f"{s:.1f}",
                               evalue=e, definition=thr[ko][2], kegg_categories="; ".join(cats), kegg_pathways="; ".join(paths)))
    keep = ["dataset", "habitat", "sample", "genome_id", "host_group", "tax_domain", "tax_phylum", "tax_class", "tax_family", "tax_genus", "type", "start", "end",
            "event_bp", "filter", "support", "af", "sv_class", "mobility_edge_gene"]
    with open(f"{OUT}/metabolism_indel_genes.tsv", "w") as fo:
        cols = ["record_uid", "habitat", "tax_phylum", "tax_genus", "type", "event_bp", "side", "protein", "start", "end", "strand", "ko", "definition", "kegg_categories",
                "kegg_pathways", "score", "evalue"]
        w = csv.DictWriter(fo, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for uid in rel:
            for g in sorted(genes.get(uid, []), key=lambda g: (g["side"], int(g["start"]))):
                w.writerow({**{k: rel[uid][k] for k in ("habitat", "tax_phylum", "tax_genus", "type", "event_bp")}, **g})
    with open(f"{OUT}/metabolism_indel_records.tsv", "w") as fo, open(f"{OUT}/metabolism_all_records.tsv", "w") as fa:
        fo.write("\t".join(["record_uid"] + keep + ["n_cds", "n_ko", "n_metabolism_genes", "kegg_categories", "metabolism_genes"]) + "\n")
        fa.write("\t".join(["record_uid", "dataset", "habitat", "host_group", "tax_phylum", "type", "event_bp", "n_cds", "n_ko", "n_metabolism_genes", "kegg_categories"]) + "\n")
        for uid, r in rel.items():
            sides = [uid] if r["type"] != "REP" else [uid + "|removed", uid + "|inserted"]
            nc, nk = sum(ncds[s] for s in sides), sum(nko[s] for s in sides)
            gs = sorted(genes.get(uid, []), key=lambda g: (g["side"], int(g["start"])))
            cats = collections.Counter(c for g in gs for c in g["kegg_categories"].split("; "))
            cat_s = "; ".join(f"{c} ({n})" for c, n in cats.most_common())
            fa.write("\t".join([uid] + [r[k] for k in ("dataset", "habitat", "host_group", "tax_phylum", "type", "event_bp")] + [str(nc), str(nk), str(len(gs)), cat_s]) + "\n")
            if gs:
                gene_s = "; ".join(f"{g['ko']} {g['definition']}" + (f" <{g['side']}>" if g["side"] else "") for g in gs)
                fo.write("\t".join([uid] + [r[k] for k in keep] + [str(nc), str(nk), str(len(gs)), cat_s, gene_s]) + "\n")
    print(f"proteins {sum(ncds.values())}, with a KO {len(best)}, metabolism genes {sum(len(v) for v in genes.values())} on {len(genes)} of {len(rel)} records")


main()
