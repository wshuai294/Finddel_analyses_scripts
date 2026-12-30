#!/usr/bin/env python3
"""Screen of every complete InDel for integrated elements with a rolling-circle replication initiator and no integrase
(shuai 2026-11-15: "系统性筛查"). The case that asks the question: the 8.2 kb insertion of JADJGJ01 in the Madison
activated-sludge series (madison_211020a_84_C findel_INS_15: 18 genes, a rolling-circle Rep, a capsid seen only by
structure, a cell-wall hydrolase, no integrase, AF 0.1-0.25 over 20 months). Is it one of a kind or a class?

Size is NOT a criterion (the lesson of the satellite screen): every complete INS / DEL / REP sequence >= MINLEN (1.5 kb,
the room for a Rep gene and one more) enters, whatever its length; the size of what is found is a result.

Stages (one output folder OUT, default /groups/banfield/projects/multienv/findel/rcrep_screen_2026-11-15):
  collect   records.tsv + all.fna: the release complete_indels_2026-11-11 (13 datasets, the sequence of every record) and
            the public runs 2026-11-11_014a30a / 2026-11-13_3323e5a (annot/sv_annotation.tsv + annot/work/findel_sv.fna of
            every annotated genome, complete = INS / DEL / REP without a lower bound)
  genes     proteins.faa, genes.tsv. The EXISTING bakta genes are taken wherever a record was annotated (shuai
            2026-11-15: "沿用现成的 bakta 基因"): the genome's annotation folders (<run>/<dataset>/<genome_id>/annot and
            annot_gap500, sv_genes.tsv + work/bakta/findel_sv.faa) are searched for an annotated sequence IDENTICAL to
            the record's; only a sequence no folder holds (below an annotation scope not yet gap-filled, a REP's removed
            side, > 100 kb) gets pyrodigal (meta mode). genes.tsv names the caller and the bakta locus tag.
  rep       stage 1, wide: pyhmmer hmmsearch of the PHROG profiles annotated as a replication initiator (REP_ANNOT; E <=
            1e-5 with Z = 38,880 as bench/phage_phrog_search.py) and of the Pfam 36 rolling-circle Rep families (RC_PFAM,
            GA cut-offs) -> rep_hits.tsv, candidates.faa (all proteins of every sequence with a hit)
  classify  stage 2, on the candidates only: needs candidates.phrog.best.tsv (bench/phage_phrog_search.py, ALL PHROG
            profiles: a protein's best PHROG decides what it is) ; runs the whole Pfam 36 (GA) on candidates.faa and
            writes proteins_annot.tsv and elements.tsv with the class of every candidate sequence:
              rc_rep        a protein whose best PHROG is a rolling-circle initiator (RC_ANNOT) or that carries an RC_PFAM
                            domain; other initiators (theta-type Rep, generic PHROG "replication initiation protein")
                            are rep_other and are not the class asked for
              integrase / transposase / relaxase   by Pfam family and PHROG annotation (lists below)
              virion        PHROG category head and packaging / connector / tail
            the class asked for = rc_rep and no integrase, no transposase, no relaxase (`rcrep_no_integrase`)
Usage: python bench/rcrep_element_screen.py <collect|genes|rep|classify> [OUT]   (env finddel; login node, minutes)
"""
import csv, glob, os, re, sys
from collections import defaultdict
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix

csv.field_size_limit(sys.maxsize)
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
RUNS = f"{ROOT}/batch/runs"
PUBLIC = ("2026-11-11_014a30a", "2026-11-13_3323e5a")
PHROG = f"{ROOT}/db/phrog/pharokka_v1.11.0_databases"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
N_PHROG = 38880
MINLEN = 1500
THREADS = int(os.environ.get("SLURM_CPUS_ON_NODE", 12))
STAGE = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else f"{ROOT}/rcrep_screen_2026-11-15"

# stage 1 (wide): PHROG annotations of replication initiators of any kind
REP_ANNOT = {"rolling circle DNA replication initiation", "replication initiation by nicking",
             "nicking at origin of replication", "replication initiation protein", "replication protein",
             "DNA replication initiation", "replication"}
# stage 2: the annotations that say rolling circle (a nick at the origin by an HUH endonuclease)
RC_ANNOT = {"rolling circle DNA replication initiation", "replication initiation by nicking",
            "nicking at origin of replication"}
# Pfam 36 families of rolling-circle (HUH) replication initiators of plasmids and ssDNA / small dsDNA phages and viruses
RC_PFAM = {"Rep_1", "Rep_2", "Rep_trans", "Phage_CRI", "Phage_GPA", "Viral_Rep", "Gemini_AL1", "Rol_Rep_N", "Rep_N"}
INT_PFAM = {"Phage_integrase", "Resolvase", "Recombinase", "Phage_int_SAM_1", "Phage_int_SAM_3", "Phage_int_SAM_4",
            "Phage_int_SAM_5", "Phage_int_SAM_6", "Integrase_AP2", "Arm-DNA-bind_3", "Arm-DNA-bind_4", "Arm-DNA-bind_5"}
RELAX_PFAM = {"Relaxase", "TrwC", "MobA_MobL", "Mob_Pre", "Replic_Relax", "MobL", "MobC"}
TNP_RE = re.compile(r"transposase|^rve$|^rve_|^Y1_Tnp$|^Y2_Tnp$|^DDE_|^HTH_Tnp|^Zn_Tnp|^Tnp_", re.I)   # on the Pfam NAME + DESC
VIRION_CAT = {"head and packaging", "connector", "tail"}


def tsv(path):
    with open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def collect():
    import pysam
    os.makedirs(OUT, exist_ok=True)
    cols = ["seq_id", "uid", "part", "dataset", "habitat", "sample", "genome_id", "taxonomy", "type", "pos", "seq_len",
            "event_bp", "af", "support", "filter", "sv_class", "n_integrase", "n_transposase", "source"]
    n = 0
    with open(f"{OUT}/records.tsv", "w") as rt, open(f"{OUT}/all.fna", "w") as fa:
        w = csv.DictWriter(rt, cols, delimiter="\t")
        w.writeheader()

        def put(seq, **k):
            nonlocal n
            if len(seq) < MINLEN:
                return
            n += 1
            w.writerow(dict(seq_id=f"s{n:06d}", seq_len=len(seq), **k))
            fa.write(f">s{n:06d}\n{seq}\n")
        f = pysam.FastaFile(f"{REL}/complete_indels_ge500bp.fna")
        names = defaultdict(list)
        for x in f.references:
            names[x.split("|removed")[0].split("|inserted")[0]].append(x)
        for r in tsv(f"{REL}/complete_indels_ge500bp.tsv"):
            for x in names.get(r["record_uid"], []):
                put(f.fetch(x), uid=r["record_uid"], part=x[len(r["record_uid"]) + 1:] or "all", dataset=r["dataset"],
                    habitat=r["habitat"], sample=r["sample"], genome_id=r["genome_id"], taxonomy=r["taxonomy"],
                    type=r["type"], pos=r["vcf_pos"], event_bp=r["event_bp"], af=r["af"], support=r["support"],
                    filter=r["filter"], sv_class=r["sv_class"], n_integrase=r["n_integrase"],
                    n_transposase=r["n_transposase"], source="release_2026-11-11")
        for tag in PUBLIC:
            for man in sorted(glob.glob(f"{ROOT}/batch/*/manifest.tsv")):
                cat = os.path.basename(os.path.dirname(man))
                if not os.path.isdir(f"{RUNS}/{tag}/{cat}"):
                    continue
                for g in tsv(man):
                    a = f"{RUNS}/{tag}/{cat}/{g['genome_id']}/annot"
                    if not (os.path.exists(f"{a}/sv_annotation.tsv") and os.path.exists(f"{a}/work/{annotation_prefix(a + '/work')}.fna")):
                        continue
                    f = pysam.FastaFile(f"{a}/work/{annotation_prefix(a + '/work')}.fna")
                    have = set(f.references)
                    for r in tsv(f"{a}/sv_annotation.tsv"):
                        if r["svtype"] not in ("INS", "DEL", "REP") or r["lower_bound"] not in ("", "0", "False", "NA") \
                                or r["fasta_id"] not in have:
                            continue
                        put(f.fetch(r["fasta_id"]), uid=f"{g['genome_id']}|{r['sv_id']}", part=r["seq_source"], dataset=cat,
                            habitat=cat, sample=g["sample"], genome_id=g["genome_id"], taxonomy=g["classification"],
                            type=r["svtype"], pos=r["pos"], event_bp=max(abs(int(r["svlen"] or 0)), int(r["seq_len"] or 0)),
                            af=r["af"], support=r["support"], filter=r["filter"], sv_class=r["sv_class"],
                            n_integrase=r["n_integrase"], n_transposase=r["n_transposase"], source=tag)
    by = defaultdict(int)
    for r in tsv(f"{OUT}/records.tsv"):
        by[r["dataset"]] += 1
    print(f"{n} sequences >= {MINLEN} bp -> {OUT}/all.fna; per dataset: " + ", ".join(f"{k} {v}" for k, v in sorted(by.items())))


def genes():
    import pyrodigal, pysam
    gf = pyrodigal.GeneFinder(meta=True)
    f = pysam.FastaFile(f"{OUT}/all.fna")
    folders = {}                                  # (dataset, genome) -> [(seq -> fasta_id, fasta_id -> cds rows, faa)]

    def annots(dataset, genome):
        if (dataset, genome) not in folders:
            out = []
            for a in sorted(glob.glob(f"{RUNS}/*/{dataset}/{genome}/annot*")):
                stem = annotation_prefix(a + "/work")
                fna, faa, sg = f"{a}/work/{stem}.fna", f"{a}/work/bakta/{stem}.faa", f"{a}/sv_genes.tsv"
                if not all(os.path.exists(x) and os.path.getsize(x) for x in (fna, faa, sg)):
                    continue
                af = pysam.FastaFile(fna)
                cds = defaultdict(list)
                for r in tsv(sg):
                    if r["feature_type"] == "cds" and r["locus_tag"]:
                        cds[r["fasta_id"]].append(r)
                pf = pysam.FastaFile(faa)
                out.append(({af.fetch(x): x for x in af.references}, cds, pf, a))
            folders[dataset, genome] = out
        return folders[dataset, genome]
    n = defaultdict(int)
    with open(f"{OUT}/proteins.faa", "w") as fa, open(f"{OUT}/genes.tsv", "w") as gt:
        gt.write("protein\tseq_id\tgene_index\tstart\tend\tstrand\taa\tcaller\tlocus_tag\tannot_dir\n")
        for r in tsv(f"{OUT}/records.tsv"):
            s, seq = r["seq_id"], f.fetch(r["seq_id"])
            hit = next(((cds[m[seq]], pf, a) for m, cds, pf, a in annots(r["dataset"], r["genome_id"]) if seq in m), None)
            if hit:
                n["sequences with bakta genes"] += 1
                have = set(hit[1].references)
                for i, g in enumerate(sorted(hit[0], key=lambda g: int(g["start"])), 1):
                    if g["locus_tag"] not in have:
                        n["bakta cds without a protein"] += 1
                        continue
                    p = hit[1].fetch(g["locus_tag"]).rstrip("*")
                    fa.write(f">{s}__{i}\n{p}\n")
                    gt.write(f"{s}__{i}\t{s}\t{i}\t{g['start']}\t{g['end']}\t{g['strand']}\t{len(p)}\tbakta\t{g['locus_tag']}\t{hit[2]}\n")
                    n["proteins bakta"] += 1
            else:
                n["sequences with pyrodigal genes"] += 1
                for i, g in enumerate(gf.find_genes(seq.encode()), 1):
                    p = g.translate().rstrip("*")
                    fa.write(f">{s}__{i}\n{p}\n")
                    gt.write(f"{s}__{i}\t{s}\t{i}\t{g.begin}\t{g.end}\t{'+' if g.strand > 0 else '-'}\t{len(p)}\tpyrodigal\t\t\n")
                    n["proteins pyrodigal"] += 1
    print(", ".join(f"{k} {v}" for k, v in sorted(n.items())) + f" -> {OUT}/proteins.faa")
    by = defaultdict(lambda: [0, 0])
    called = {}
    for g in tsv(f"{OUT}/genes.tsv"):
        called[g["seq_id"]] = g["caller"]
    for r in tsv(f"{OUT}/records.tsv"):
        if called.get(r["seq_id"]) == "pyrodigal":
            by[r["source"]][0] += 1
            by[r["source"]][1] += int(r["seq_len"]) < 10000
    print("pyrodigal sequences with >= 1 gene, per source (of which < 10 kb): " + ", ".join(f"{k} {v[0]} ({v[1]})" for k, v in by.items()))


def phrog_annot():
    out = {}
    with open(f"{PHROG}/phrog_annot_v4.tsv", newline="") as fh:
        for r in csv.DictReader((l.replace("\r", "") for l in fh), delimiter="\t"):
            out[f"phrog_{r['phrog']}"] = (r["annot"], r["category"])
    return out


def nm(x):
    """pyhmmer names: str since 0.11, bytes before."""
    return x.decode() if isinstance(x, bytes) else (x or "")


def load_seqs(path):
    import pyhmmer
    with pyhmmer.easel.SequenceFile(path, digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as sf:
        return sf.read_block()


def rep():
    import pyhmmer
    ann = phrog_annot()
    seqs = load_seqs(f"{OUT}/proteins.faa")
    with pyhmmer.plan7.HMMFile(f"{PHROG}/all_phrogs.h3m") as hf:
        ph = [h for h in hf if ann.get(nm(h.name), ("", ""))[0] in REP_ANNOT]
    with pyhmmer.plan7.HMMFile(PFAM) as hf:
        pf = [h for h in hf if nm(h.name) in RC_PFAM]
    print(f"stage 1: {len(ph)} PHROG initiator profiles + {len(pf)} Pfam RC families ({sorted(nm(h.name) for h in pf)}) "
          f"x {len(seqs)} proteins", flush=True)
    hits = []
    for top in pyhmmer.hmmsearch(ph, seqs, cpus=THREADS, E=1e-5, Z=N_PHROG):
        q = nm(top.query.name)
        hits += [(nm(h.name), "PHROG", q, ann[q][0], h.evalue, h.score) for h in top if h.included or h.evalue <= 1e-5]
    for top in pyhmmer.hmmsearch(pf, seqs, cpus=THREADS, bit_cutoffs="gathering"):
        q = nm(top.query.name)
        hits += [(nm(h.name), "Pfam", q, "RC Rep family", h.evalue, h.score) for h in top if h.included]
    with open(f"{OUT}/rep_hits.tsv", "w") as fh:
        fh.write("protein\tdb\tprofile\tannot\tevalue\tscore\n")
        for h in sorted(hits):
            fh.write("%s\t%s\t%s\t%s\t%.3g\t%.1f\n" % h)
    cand = {h[0].split("__")[0] for h in hits}
    n = 0
    with open(f"{OUT}/proteins.faa") as fi, open(f"{OUT}/candidates.faa", "w") as fo:
        keep = False
        for line in fi:
            if line.startswith(">"):
                keep = line[1:].split("__")[0] in cand
                n += keep
            if keep:
                fo.write(line)
    print(f"{len({h[0] for h in hits})} proteins with an initiator hit on {len(cand)} sequences; "
          f"{n} proteins of those sequences -> {OUT}/candidates.faa")


def classify():
    import pyhmmer
    ann = phrog_annot()
    best = {r["protein"]: r for r in tsv(f"{OUT}/candidates.phrog.best.tsv")}
    seqs = load_seqs(f"{OUT}/candidates.faa")
    pf = defaultdict(list)                       # protein -> [(name, desc, score)]
    with pyhmmer.plan7.HMMFile(PFAM) as hf:
        for top in pyhmmer.hmmsearch(hf, seqs, cpus=THREADS, bit_cutoffs="gathering"):
            name, desc = nm(top.query.name), nm(top.query.description)
            for h in top:
                if h.included:
                    pf[nm(h.name)].append((name, desc, h.score))
    gene = {r["protein"]: r for r in tsv(f"{OUT}/genes.tsv")}
    rec = {r["seq_id"]: r for r in tsv(f"{OUT}/records.tsv")}
    per = defaultdict(list)
    with open(f"{OUT}/proteins_annot.tsv", "w") as fh:
        fh.write("protein\tseq_id\tgene_index\tstart\tend\tstrand\taa\tphrog\tphrog_evalue\tphrog_annot\tphrog_category\t"
                 "pfam\troles\n")
        for s in seqs:
            p = nm(s.name)
            g, b = gene[p], best.get(p)
            a, c = (b["annot"], b["category"]) if b else ("", "")
            doms = sorted(pf.get(p, []), key=lambda x: -x[2])
            names = {d[0] for d in doms}
            roles = set()
            if a in RC_ANNOT or names & RC_PFAM:
                roles.add("rc_rep")
            elif a in REP_ANNOT:
                roles.add("rep_other")
            if names & INT_PFAM or re.search(r"integrase|site-specific recombinase|serine recombinase|tyrosine recombinase", a):
                roles.add("integrase")
            if any(TNP_RE.search(d[0]) or "ransposase" in d[1] for d in doms) or "transposase" in a:
                roles.add("transposase")
            if names & RELAX_PFAM or "relaxase" in a:
                roles.add("relaxase")
            if c in VIRION_CAT:
                roles.add("virion")
            if c == "lysis":
                roles.add("lysis")
            per[g["seq_id"]].append((int(g["gene_index"]), roles, a, names))
            fh.write("\t".join([p, g["seq_id"], g["gene_index"], g["start"], g["end"], g["strand"], g["aa"],
                                b["phrog"] if b else "", b["evalue"] if b else "", a, c,
                                ",".join(d[0] for d in doms), ",".join(sorted(roles))]) + "\n")
    cols = ["seq_id", "class", "uid", "part", "dataset", "habitat", "sample", "genome_id", "type", "seq_len", "af", "support",
            "filter", "n_cds", "n_rc_rep", "n_rep_other", "n_integrase", "n_transposase", "n_relaxase", "n_virion", "n_lysis",
            "n_no_annotation", "rep_evidence", "sv_class", "taxonomy"]
    rows = []
    for sid, gs in per.items():
        cnt = lambda k: sum(k in g[1] for g in gs)
        r = rec[sid]
        if cnt("rc_rep"):
            cls = "rcrep_no_integrase" if not (cnt("integrase") or cnt("transposase") or cnt("relaxase")) else \
                "rcrep_with_" + "+".join(k for k in ("integrase", "transposase", "relaxase") if cnt(k))
        else:
            cls = "rep_other_only"
        ev = ";".join(sorted({(g[2] if g[2] in RC_ANNOT else "") + "|" + ",".join(sorted(g[3] & RC_PFAM))
                              for g in gs if "rc_rep" in g[1]}))
        rows.append(dict(seq_id=sid, uid=r["uid"], part=r["part"], dataset=r["dataset"], habitat=r["habitat"],
                         sample=r["sample"], genome_id=r["genome_id"], type=r["type"], seq_len=r["seq_len"], af=r["af"],
                         support=r["support"], filter=r["filter"], n_cds=len(gs), n_rc_rep=cnt("rc_rep"),
                         n_rep_other=cnt("rep_other"), n_integrase=cnt("integrase"), n_transposase=cnt("transposase"),
                         n_relaxase=cnt("relaxase"), n_virion=cnt("virion"), n_lysis=cnt("lysis"),
                         n_no_annotation=sum(not g[2] and not g[3] for g in gs), rep_evidence=ev,
                         sv_class=r["sv_class"], taxonomy=r["taxonomy"], **{"class": cls}))
    rows.sort(key=lambda r: (r["class"], r["dataset"], -int(r["seq_len"])))
    with open(f"{OUT}/elements.tsv", "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    by = defaultdict(int)
    for r in rows:
        by[r["class"]] += 1
    print(f"{len(rows)} candidate sequences: " + ", ".join(f"{k} {v}" for k, v in sorted(by.items())) + f" -> {OUT}/elements.tsv")


{"collect": collect, "genes": genes, "rep": rep, "classify": classify}[STAGE]()
