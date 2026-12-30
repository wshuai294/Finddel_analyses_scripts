#!/usr/bin/env python
"""Are cell-envelope / surface-polysaccharide genes enriched on CPR elements, and do the hosts of two such elements
already carry the pathway? (shuai 2026-11-20: two CPR elements, R15405 and R22754, carry polysaccharide genes.)

Q1  Enrichment of polysaccharide gene sets on the non-redundant CPR elements relative to the CPR genome background.
  genes       CPR genome ORFs  <loot dir>/orfs.faa (pyrodigal; header genome|index|start-end|strand), kept for the
              genomes of <loot dir>/cpr_genome_clusters.tsv; background = the representative genomes only (the
              removed-side elements of representative genomes are part of the background, so it is slightly
              conservative; not corrected). Element genes = the proteins of <ie dir>/context_proteins.faa whose
              class column of context_genes.tsv is in_element (flank / flank_edge genes lie outside the element).
  elements    <ie dir>/elements.tsv rows with host_group == CPR (every row, redundancy as in the table).
  gene sets   Pfam 36 NAMEs, hmmsearch --cut_ga; a protein is in a set with >= 1 domain hit of the set.
                assembly   strict headline set: Wzz, Polysacc_synt, Polysacc_synt_C, Polysacc_synt_3, EpsG, Wzy_C,
                           Wzy_C_2, O-antigen_lig, PS_pyruv_trans, Bac_transf, CoA_binding_3, LytR_cpsA_psr,
                           Poly_export, GNVR
                gt         Glycos_transf_1, Glyco_trans_1_*, Glyco_transf_4, Glyco_trans_4_*, Glycos_transf_2,
                           Glyco_tranf_2_*, Glyco_trans_2_* (Glycos_transf_4 = MraY excluded; Glyco_transf_20..25 etc.
                           are other GT families and are NOT matched by "Glyco_transf_2*")
                nt_sugar   Epimerase, GDP_Man_Dehyd, RmlD_sub_bind, NTP_transferase, dTDP_sugar_isom, Polysacc_synt_2
                           (broad, never a headline)
                assembly_or_gt = union of assembly and gt
  tests       for every gene set and every element subset (i) length >= 5000, (ii) the same without type REP,
              (iii) class_in_element LSR, (iv) DDE_IS_transposase, (v) none (iii-v inside (i)):
                gene level   hits / genes on elements vs background; fold, Fisher exact two-sided
                window permutation (the test that counts; the genes cluster): per element with n in_element genes a
                  random circular window of n consecutive genes on a random representative genome of the element's
                  tax_class (any representative when the class has none); 2,000 iterations, seed 20261120;
                  statistics = total hits, elements with >= 1 hit, elements with >= 2 hits; observed, null mean,
                  2.5 / 97.5 percentiles, empirical two-sided p = min(1, 2 * min(P(null >= obs), P(null <= obs)))
                  with a +1 correction.
Q2  Does the host already have the pathway? R15405 (deletion, the element is in the host reference) and R22754
  (insertion, the element is not in the reference). (a) diamond blastp of the element's pathway proteins against all
  ORFs of the host genome (E <= 1e-5), best hit outside the element; (b) host genes outside the element holding the
  pathway Pfam families (hmmsearch --cut_ga) and whether they cluster (<= 10 genes apart); (c) in how many representative
  CPR genomes a GDP-heptose-like module (SIS + GHMP_kinases + NTP_transferase within 10 genes) and a Wzx / Wzy locus
  (Polysacc_synt + (EpsG or Wzy_C) within 10 genes) exist, and whether those loci lie inside a removed-side element
  of the complete-indel table.
Writes into <out dir>: element_hits.tsv, genome_hits.tsv, tests.tsv, q2_*.tsv, hmm.domtbl files; the report markdown.
usage (env finddel; hmmsearch / diamond on PATH or of bakta_env):
  python bench/cpr_envelope_cargo.py [out dir] [report path] [threads=12]
"""
import collections
import csv
import math
import os
import re
import subprocess
import sys

import numpy as np
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix

REL = "/groups/banfield/projects/multienv/findel"
LOOT = f"{REL}/loot_release/2026-11-20"
IE = f"{REL}/release/indel_mobility_gene_2026-11-20_sides"
CI = f"{REL}/release/complete_indels_2026-11-20/complete_indels_ge500bp.tsv"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
HMMBIN = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
OUT = sys.argv[1] if len(sys.argv) > 1 else f"{REL}/cpr_envelope_cargo/2026-11-20"
REPORT = sys.argv[2] if len(sys.argv) > 2 else f"{REL}/ladder/reports/cpr_envelope_cargo_2026-11-20.md"
THREADS = int(sys.argv[3]) if len(sys.argv) > 3 else 12
NITER, SEED, MINLEN = 2000, 20261120, 5000

ASSEMBLY = ["Wzz", "Polysacc_synt", "Polysacc_synt_C", "Polysacc_synt_3", "EpsG", "Wzy_C", "Wzy_C_2", "O-antigen_lig",
            "PS_pyruv_trans", "Bac_transf", "CoA_binding_3", "LytR_cpsA_psr", "Poly_export", "GNVR"]
GT_RE = re.compile(r"^(Glycos_transf_1|Glyco_trans_1_\w+|Glyco_transf_4|Glyco_trans_4_\w+|Glycos_transf_2|"
                   r"Glyco_tranf_2_\w+|Glyco_trans_2_\w+)$")
NT_SUGAR = ["Epimerase", "GDP_Man_Dehyd", "RmlD_sub_bind", "NTP_transferase", "dTDP_sugar_isom", "Polysacc_synt_2"]
EXTRA = ["SIS", "SIS_2", "GHMP_kinases_N", "GHMP_kinases_C", "EPSP_synthase", "Hydrolase", "HAD_2", "NUDIX",
         "Thymidylate_kin"]
SETS = ["assembly", "gt", "nt_sugar", "assembly_or_gt"]


def sh(cmd, **kw):
    print("+", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True, **kw)


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].strip(), []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def fisher_two_sided(a, b, c, d):
    """Exact two-sided Fisher p for [[a, b], [c, d]] (sum of tables not more likely than the observed one)."""
    n1, n2, k = a + b, c + d, a + c
    n = n1 + n2

    def lp(x):
        return (math.lgamma(n1 + 1) - math.lgamma(x + 1) - math.lgamma(n1 - x + 1) + math.lgamma(n2 + 1)
                - math.lgamma(k - x + 1) - math.lgamma(n2 - k + x + 1) - (math.lgamma(n + 1) - math.lgamma(k + 1)
                                                                          - math.lgamma(n - k + 1)))
    lo, hi = max(0, k - n2), min(k, n1)
    xs = np.arange(lo, hi + 1)
    lps = np.array([lp(int(x)) for x in xs])
    lo_obs = lp(a)
    return float(min(1.0, np.exp(lps[lps <= lo_obs + 1e-7]).sum()))


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(os.path.dirname(REPORT), exist_ok=True)
    env_path = f"{HMMBIN}:{os.environ['PATH']}"
    os.environ["PATH"] = env_path
    cmdline = "python " + " ".join(sys.argv)

    # ---- inputs ----
    clus = list(csv.DictReader(open(f"{LOOT}/cpr_genome_clusters.tsv"), delimiter="\t"))
    cpr_genomes = {r["genome_id"]: r for r in clus}
    reps = sorted({r["representative"] for r in clus})
    reps_set = set(reps)
    elements = [r for r in csv.DictReader(open(f"{IE}/elements.tsv"), delimiter="\t") if r["host_group"] == "CPR"]
    print(len(cpr_genomes), "CPR genomes", len(reps), "representatives", len(elements), "CPR element rows")
    genes_in = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{IE}/context_genes.tsv"), delimiter="\t"):
        if r["class"] == "in_element":
            genes_in[r["rec"]].append(r["protein"])
    el_recs = {e["rec"] for e in elements}

    # ORFs of CPR genomes
    orf_ids, orf_seq = [], {}
    genome_genes = collections.OrderedDict()  # genome -> list of (protein id, start, end)
    for name, seq in read_fasta(f"{LOOT}/orfs.faa"):
        g, idx, coord, strand = name.split("|")
        if g not in cpr_genomes:
            continue
        s, e = (int(x) for x in coord.split("-"))
        genome_genes.setdefault(g, []).append((name, s, e))
        orf_seq[name] = seq
    n_orfs_file = sum(len(v) for v in genome_genes.values())
    el_prot = {}
    for name, seq in read_fasta(f"{IE}/context_proteins.faa"):
        rec = name.split("_")[0]
        if rec in el_recs and name in {p for p in genes_in[rec]}:
            el_prot[name] = seq

    # ---- Pfam subset ----
    names = [l.split()[1] for l in open(PFAM) if l.startswith("NAME")]
    nameset = set(names)
    gt = sorted(n for n in names if GT_RE.match(n))
    fam_sets = {"assembly": [n for n in ASSEMBLY if n in nameset], "gt": gt,
                "nt_sugar": [n for n in NT_SUGAR if n in nameset]}
    missing = [n for n in ASSEMBLY + NT_SUGAR + EXTRA if n not in nameset]
    fam_sets["assembly_or_gt"] = sorted(set(fam_sets["assembly"]) | set(gt))
    allfam = sorted(set(fam_sets["assembly"]) | set(gt) | set(fam_sets["nt_sugar"]) | {n for n in EXTRA if n in nameset})
    with open(f"{OUT}/families.txt", "w") as f:
        f.write("\n".join(allfam) + "\n")
    sh(f"hmmfetch -f {PFAM} {OUT}/families.txt > {OUT}/subset.hmm")
    with open(f"{OUT}/cpr_orfs.faa", "w") as f:
        for g, lst in genome_genes.items():
            for name, _, _ in lst:
                f.write(f">{name}\n{orf_seq[name]}\n")
    with open(f"{OUT}/element_proteins.faa", "w") as f:
        for n, s in el_prot.items():
            f.write(f">{n}\n{s}\n")
    for tag in ("cpr_orfs", "element_proteins"):
        if not os.path.exists(f"{OUT}/{tag}.domtbl"):
            sh(f"hmmsearch --cut_ga --cpu {THREADS} --noali -o /dev/null --domtblout {OUT}/{tag}.domtbl "
               f"{OUT}/subset.hmm {OUT}/{tag}.faa")

    def parse_dom(path):
        d = collections.defaultdict(set)
        for l in open(path):
            if l.startswith("#"):
                continue
            t = l.split()
            d[t[0]].add(t[3])
        return d
    fam_orf, fam_el = parse_dom(f"{OUT}/cpr_orfs.domtbl"), parse_dom(f"{OUT}/element_proteins.domtbl")
    setfam = {k: set(v) for k, v in fam_sets.items()}

    def inset(fams, s):
        return bool(fams & setfam[s])

    # ---- background arrays per representative genome ----
    rep_hits = {s: [] for s in SETS}  # per genome: np bool array
    rep_len = []
    tot_genes_bg, tot_hits_bg = 0, {s: 0 for s in SETS}
    genome_rows = []
    for g, lst in genome_genes.items():
        arrs = {s: np.array([inset(fam_orf.get(n, set()), s) for n, _, _ in lst], dtype=np.int64) for s in SETS}
        genome_rows.append([g, len(lst), "1" if g in reps_set else "0", cpr_genomes[g]["tax_class"]]
                           + [int(arrs[s].sum()) for s in SETS])
    with open(f"{OUT}/genome_hits.tsv", "w") as f:
        f.write("\t".join(["genome_id", "n_genes", "representative", "tax_class"] + SETS) + "\n")
        for r in genome_rows:
            f.write("\t".join(map(str, r)) + "\n")
    rep_order = [g for g in genome_genes if g in reps_set]
    for g in rep_order:
        lst = genome_genes[g]
        rep_len.append(len(lst))
        for s in SETS:
            a = np.array([inset(fam_orf.get(n, set()), s) for n, _, _ in lst], dtype=np.int64)
            rep_hits[s].append(a)
            tot_hits_bg[s] += int(a.sum())
        tot_genes_bg += len(lst)
    rep_len = np.array(rep_len)
    off = np.concatenate([[0], np.cumsum(rep_len + 1)])[:-1]
    flat = {}
    for s in SETS:
        parts = [np.concatenate([[0], np.cumsum(a)]) for a in rep_hits[s]]
        flat[s] = np.concatenate(parts)

    # ---- element table ----
    el_rows = []
    for e in elements:
        rec = e["rec"]
        prots = genes_in.get(rec, [])
        hits = {s: [p for p in prots if inset(fam_el.get(p, set()), s)] for s in SETS}
        el_rows.append({"e": e, "n": len(prots), "hits": hits, "prots": prots})
    with open(f"{OUT}/element_hits.tsv", "w") as f:
        f.write("\t".join(["rec", "record_uid", "genome_id", "type", "side", "length", "class_in_element", "n_genes"]
                          + [f"n_{s}" for s in SETS] + ["hit_proteins"]) + "\n")
        for r in el_rows:
            e = r["e"]
            hp = sorted({p for s in SETS for p in r["hits"][s]})
            desc = ";".join(f"{p}:{','.join(sorted(fam_el[p] & set(allfam)))}" for p in hp)
            f.write("\t".join([e["rec"], e["record_uid"], e["genome_id"], e["type"], e["side"], e["length"],
                               e["class_in_element"], str(r["n"])] + [str(len(r["hits"][s])) for s in SETS]
                              + [desc]) + "\n")

    # ---- tests ----
    sel_all = [i for i, r in enumerate(el_rows) if int(r["e"]["length"]) >= MINLEN]
    subsets = {
        "ge5kb": sel_all,
        "ge5kb_noREP": [i for i in sel_all if el_rows[i]["e"]["type"] != "REP"],
        "LSR": [i for i in sel_all if el_rows[i]["e"]["class_in_element"] == "LSR"],
        "DDE_IS": [i for i in sel_all if el_rows[i]["e"]["class_in_element"] == "DDE_IS_transposase"],
        "none": [i for i in sel_all if el_rows[i]["e"]["class_in_element"] == "none"],
    }
    E = len(el_rows)
    ngen = np.array([r["n"] for r in el_rows])
    obs = np.array([[len(r["hits"][s]) for s in SETS] for r in el_rows])  # E x S
    rng = np.random.default_rng(SEED)
    class_pool = collections.defaultdict(list)
    for gi, g in enumerate(rep_order):
        class_pool[cpr_genomes[g]["tax_class"]].append(gi)
    all_idx = np.arange(len(rep_order))
    gsel = np.zeros((NITER, E), dtype=np.int64)
    for j, r in enumerate(el_rows):
        pool = np.array(class_pool.get(r["e"]["tax_class"], all_idx)) if r["e"]["tax_class"] in class_pool else all_idx
        gsel[:, j] = pool[rng.integers(0, len(pool), NITER)]
    L = rep_len[gsel]
    start = (rng.random((NITER, E)) * L).astype(np.int64)
    n = np.minimum(ngen[None, :], L)
    end = start + n
    wrap = end > L
    null = np.zeros((NITER, E, len(SETS)), dtype=np.int32)
    for si, s in enumerate(SETS):
        fl = flat[s]
        base = off[gsel]
        c_start = fl[base + start]
        c_end_nowrap = fl[base + np.minimum(end, L)]
        c_total = fl[base + L]
        c_wrap_end = fl[base + np.maximum(end - L, 0)]
        w = np.where(wrap, c_total - c_start + c_wrap_end, c_end_nowrap - c_start)
        null[:, :, si] = w
    test_rows = []
    for sub, idx in subsets.items():
        idx = np.array(idx, dtype=np.int64)
        for si, s in enumerate(SETS):
            ng = int(ngen[idx].sum())
            oh = int(obs[idx, si].sum())
            bgh, bgn = tot_hits_bg[s], tot_genes_bg
            fold = (oh / ng) / (bgh / bgn) if ng and bgh else float("nan")
            fp = fisher_two_sided(oh, ng - oh, bgh, bgn - bgh) if ng else float("nan")
            row = [sub, s, len(idx), ng, oh, f"{oh / ng:.5f}" if ng else "nan", bgn, bgh, f"{bgh / bgn:.5f}",
                   f"{fold:.3f}", f"{fp:.3g}"]
            for stat, fn in (("hits", lambda m: m.sum(axis=1)), ("el_ge1", lambda m: (m >= 1).sum(axis=1)),
                             ("el_ge2", lambda m: (m >= 2).sum(axis=1))):
                nv = fn(null[:, idx, si])
                ov = int(fn(obs[idx, si][None, :])[0]) if len(idx) else 0
                p = min(1.0, 2 * min((np.sum(nv >= ov) + 1) / (NITER + 1), (np.sum(nv <= ov) + 1) / (NITER + 1)))
                row += [ov, f"{nv.mean():.2f}", f"{np.percentile(nv, 2.5):.1f}", f"{np.percentile(nv, 97.5):.1f}",
                        f"{p:.4f}"]
            test_rows.append(row)
    thead = ["subset", "set", "n_elements", "el_genes", "el_hits", "el_rate", "bg_genes", "bg_hits", "bg_rate",
             "fold", "fisher_p"]
    for stat in ("hits", "el_ge1", "el_ge2"):
        thead += [f"{stat}_obs", f"{stat}_null_mean", f"{stat}_null_p2.5", f"{stat}_null_p97.5", f"{stat}_perm_p"]
    with open(f"{OUT}/tests.tsv", "w") as f:
        f.write("\t".join(thead) + "\n")
        for r in test_rows:
            f.write("\t".join(map(str, r)) + "\n")

    top = sorted(range(E), key=lambda i: (-obs[i, 3], -obs[i, 0], -int(el_rows[i]["e"]["length"])))[:20]

    # ---- sanity: R22754 ----
    r22754 = next(r for r in el_rows if r["e"]["rec"] == "R22754")
    r22754_fams = sorted({f for p in r22754["hits"]["assembly_or_gt"] + r22754["hits"]["nt_sugar"]
                          for f in fam_el[p] & set(allfam)})

    # ================= Q2 =================
    q2 = {}
    ci_rows = list(csv.DictReader(open(CI), delimiter="\t"))
    removed_iv = collections.defaultdict(list)  # genome -> (start, end, uid)
    for r in ci_rows:
        if r["type"] in ("DEL", "REP"):
            removed_iv[r["genome_id"]].append((int(r["start"]), int(r["end"]), r["record_uid"], r["type"]))
    cases = [
        {"rec": "R15405", "host": "RES_RHZ_22_07_14_D2_R1_MG_PACBIO_3980_C", "sv": "findel_DEL_2", "g": (14, 22),
         "annot": f"{REL}/batch/runs/2026-11-09_f87bb97/rice/RES_RHZ_22_07_14_D2_R1_MG_PACBIO_3980_C/annot",
         "iv": (49184, 67575)},
        {"rec": "R22754", "host": "madison_210127a_114_C", "sv": "findel_INS_1", "g": (15, 27),
         "annot": f"{REL}/batch/runs/2026-11-13_3323e5a/sludge_madison/madison_210127a_114_C/annot", "iv": None},
    ]
    q2_report = []
    pathway_fams = set(allfam)
    for c in cases:
        a = c["annot"]
        faa = dict(read_fasta(f"{a}/work/bakta/{annotation_prefix(a + '/work')}.faa"))
        faa = {k.split()[0]: v for k, v in faa.items()}
        genes = []
        for r in csv.DictReader(open(f"{a}/sv_genes.tsv"), delimiter="\t"):
            if r["sv_id"] == c["sv"] and r["feature_type"] == "cds" and c["g"][0] <= int(r["gene_index"]) <= c["g"][1]:
                genes.append(r)
        d = f"{OUT}/q2_{c['rec']}"
        os.makedirs(d, exist_ok=True)
        with open(f"{d}/query.faa", "w") as f:
            for r in genes:
                f.write(f">{r['locus_tag']}\n{faa[r['locus_tag']]}\n")
        with open(f"{d}/host.faa", "w") as f:
            for name, s, e in genome_genes[c["host"]]:
                f.write(f">{name}\n{orf_seq[name]}\n")
        sh(f"diamond makedb --in {d}/host.faa -d {d}/host --quiet && diamond blastp -q {d}/query.faa -d {d}/host "
           f"--very-sensitive -e 1e-5 -k 100 --outfmt 6 qseqid sseqid pident length qstart qend qlen evalue bitscore "
           f"-o {d}/blast.tsv --threads {THREADS} --quiet")
        coords = {n: (s, e, i + 1) for i, (n, s, e) in enumerate(genome_genes[c["host"]])}
        hits = collections.defaultdict(list)
        for l in open(f"{d}/blast.tsv"):
            t = l.split()
            hits[t[0]].append((t[1], float(t[2]), (int(t[5]) - int(t[4]) + 1) / int(t[6]), float(t[7]), float(t[8])))
        iv = c["iv"]

        def inside(name):
            if iv is None:
                return False
            s, e, _ = coords[name]
            return s <= iv[1] and e >= iv[0]
        rows_a = []
        for r in genes:
            lt = r["locus_tag"]
            hs = sorted(hits.get(lt, []), key=lambda x: -x[4])
            out = [h for h in hs if not inside(h[0])]
            ins = [h for h in hs if inside(h[0])]
            fams = r["pfam"] or "-"

            def fmt(h):
                if not h:
                    return "none"
                s, e, gi = coords[h[0]]
                return f"gene {gi} {s}-{e} id {h[1]:.1f}% qcov {h[2] * 100:.0f}% E {h[3]:.1e}"
            rows_a.append((r["gene_index"], lt, r["product"][:48], fams, fmt(out[0] if out else None),
                           fmt(ins[0] if ins else None) if iv else "n/a"))
        q2_report.append(("a", c, rows_a))
        # (b) host genes outside the element holding pathway families
        hostg = genome_genes[c["host"]]
        found = []
        for gi, (name, s, e) in enumerate(hostg, 1):
            fams = fam_orf.get(name, set()) & pathway_fams
            if fams and not inside(name):
                found.append((gi, s, e, sorted(fams)))
        chains, cur = [], []
        for item in found:
            if cur and item[0] - cur[-1][0] <= 10:
                cur.append(item)
            else:
                if cur:
                    chains.append(cur)
                cur = [item]
        if cur:
            chains.append(cur)
        q2_report.append(("b", c, found, [ch for ch in chains if len({f for it in ch for f in it[3]}) >= 3 or len(ch) >= 3]))
        with open(f"{d}/host_family_genes.tsv", "w") as f:
            f.write("gene_index\tstart\tend\tfamilies\n")
            for it in found:
                f.write(f"{it[0]}\t{it[1]}\t{it[2]}\t{','.join(it[3])}\n")

    # (c) loci in representative genomes
    def loci(genome, need_all):
        """Windows [i, i+10] (circular) holding a gene of every family group of need_all; merged spans (gene indexes)."""
        lst = genome_genes[genome]
        N = len(lst)
        fam = [fam_orf.get(n, set()) for n, _, _ in lst]
        found = []
        for i in range(N):
            idxs = [(i + k) % N for k in range(0, 11)]
            ok = True
            for grp in need_all:
                if not any(fam[j] & set(grp) for j in idxs):
                    ok = False
                    break
            if ok:
                members = [j for j in idxs if any(fam[j] & set(grp) for grp in need_all)]
                found.append((min(members), max(members)))
        # merge overlapping windows
        found = sorted(set(found))
        merged = []
        for a_, b_ in found:
            if merged and a_ <= merged[-1][1] + 0:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b_))
            else:
                merged.append((a_, b_))
        return merged
    mods = {"gdp_heptose_like": [["SIS"], ["GHMP_kinases_N", "GHMP_kinases_C"], ["NTP_transferase"]],
            "wzx_wzy": [["Polysacc_synt"], ["EpsG", "Wzy_C", "Wzy_C_2"]]}
    c_rows = []
    for mod, groups in mods.items():
        for g in rep_order:
            lst = genome_genes[g]
            for a_, b_ in loci(g, groups):
                s = min(lst[a_][1], lst[b_][1])
                e = max(lst[a_][2], lst[b_][2])
                inel = [u for (x, y, u, t) in removed_iv.get(g, []) if s <= y and e >= x]
                c_rows.append((mod, g, a_ + 1, b_ + 1, s, e, ";".join(inel)))
    with open(f"{OUT}/q2_context_loci.tsv", "w") as f:
        f.write("module\tgenome_id\tgene_from\tgene_to\tstart\tend\tinside_removed_side_element\n")
        for r in c_rows:
            f.write("\t".join(map(str, r)) + "\n")
    c_summary = {}
    for mod in mods:
        rr = [r for r in c_rows if r[0] == mod]
        c_summary[mod] = (len({r[1] for r in rr}), len(rr), sum(1 for r in rr if r[6]))

    # ---------------- report ----------------
    def tbl(head, rows):
        out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
        for r in rows:
            out.append("| " + " | ".join(str(x) for x in r) + " |")
        return "\n".join(out)
    L_ = []
    L_.append("# CPR elements: envelope / polysaccharide cargo (2026-11-20)\n")
    L_.append(f"Command: `{cmdline}`\n\nScript: /home/shuaiw/Finddel/bench/cpr_envelope_cargo.py; data dir {OUT}\n")
    L_.append("## Sanity checks\n")
    L_.append(f"- CPR genomes in cluster table: {len(cpr_genomes)}; representatives: {len(reps)}; "
              f"genomes with ORFs: {len(genome_genes)}; CPR ORFs used: {n_orfs_file:,} (file total 171,632)")
    L_.append(f"- CPR element rows: {len(elements)}; element in_element proteins: {sum(len(v) for k, v in genes_in.items() if k in el_recs):,}; "
              f"elements >= {MINLEN} bp: {len(sel_all)}")
    L_.append(f"- Pfam names requested but absent from Pfam-A.hmm: {missing or 'none'}")
    L_.append(f"- R22754 assembly-set hit families: "
              f"{sorted({f for p in r22754['hits']['assembly'] for f in fam_el[p] & set(fam_sets['assembly'])})}; "
              f"gt: {sorted({f for p in r22754['hits']['gt'] for f in fam_el[p] & set(fam_sets['gt'])})}; "
              f"nt_sugar: {sorted({f for p in r22754['hits']['nt_sugar'] for f in fam_el[p] & set(fam_sets['nt_sugar'])})}\n")
    L_.append("## Gene sets (Pfam 36 NAMEs, --cut_ga)\n")
    for k in SETS:
        L_.append(f"- **{k}** ({len(fam_sets[k])}): {', '.join(fam_sets[k])}")
    L_.append("- extra families searched for Q2: " + ", ".join(n for n in EXTRA if n in nameset) + "\n")
    L_.append("## Q1 tests\n")
    L_.append("Gene level: element hits / element genes vs background (representative genomes). Permutation: "
              f"{NITER} window draws (seed {SEED}); obs / null mean [2.5, 97.5] / p. Caveat: removed-side elements of "
              "representative genomes are part of the background (slightly conservative, not corrected); elements are all "
              "table rows (redundancy kept); REP removed sides include host core genome.\n")
    rows = []
    for r in test_rows:
        d_ = dict(zip(thead, r))
        rows.append((d_["subset"], d_["set"], d_["n_elements"], f"{d_['el_hits']}/{d_['el_genes']}",
                     f"{d_['bg_hits']}/{d_['bg_genes']}", d_["fold"], d_["fisher_p"],
                     f"{d_['hits_obs']} / {d_['hits_null_mean']} [{d_['hits_null_p2.5']}, {d_['hits_null_p97.5']}] / {d_['hits_perm_p']}",
                     f"{d_['el_ge1_obs']} / {d_['el_ge1_null_mean']} [{d_['el_ge1_null_p2.5']}, {d_['el_ge1_null_p97.5']}] / {d_['el_ge1_perm_p']}",
                     f"{d_['el_ge2_obs']} / {d_['el_ge2_null_mean']} [{d_['el_ge2_null_p2.5']}, {d_['el_ge2_null_p97.5']}] / {d_['el_ge2_perm_p']}"))
    L_.append(tbl(["subset", "set", "n el", "el hits/genes", "bg hits/genes", "fold", "Fisher p", "perm total hits",
                   "perm elements >=1", "perm elements >=2"], rows) + "\n")
    L_.append("## Top 20 elements by assembly_or_gt hits\n")
    rows = []
    for i in top:
        r, e = el_rows[i], el_rows[i]["e"]
        fam = sorted({f for p in r["hits"]["assembly_or_gt"] for f in fam_el[p] & setfam["assembly_or_gt"]})
        rows.append((e["rec"], e["record_uid"], e["type"], e["length"], e["class_in_element"], r["n"], obs[i, 3],
                     obs[i, 0], obs[i, 1], obs[i, 2], ",".join(fam)))
    L_.append(tbl(["rec", "record_uid", "type", "length", "class", "genes", "assembly_or_gt", "assembly", "gt",
                   "nt_sugar", "families"], rows) + "\n")
    L_.append("## Q2\n")
    for item in q2_report:
        if item[0] == "a":
            _, c, rows_a = item
            L_.append(f"### {c['rec']} ({c['host']}, {c['sv']}): (a) element pathway proteins vs all host ORFs "
                      f"(diamond very-sensitive, E <= 1e-5; best hit outside the element"
                      + ("; last column = best hit inside the element interval, sanity" if c["iv"] else "") + ")\n")
            L_.append(tbl(["gene", "locus_tag", "product", "Pfam", "best host hit outside element",
                           "inside element"], rows_a) + "\n")
        else:
            _, c, found, chains = item
            L_.append(f"### {c['rec']} (b) host genes outside the element holding a pathway family "
                      f"(hmmsearch --cut_ga; {len(found)} genes)\n")
            L_.append(tbl(["host gene", "start-end", "families"], [(it[0], f"{it[1]}-{it[2]}", ",".join(it[3]))
                                                                   for it in found]) + "\n")
            L_.append("Clusters (chained <= 10 genes, >= 3 genes or >= 3 families): " + (
                "; ".join(f"genes {ch[0][0]}-{ch[-1][0]} ({len(ch)} genes: " + ",".join(sorted({f for it in ch for f in it[3]})) + ")"
                          for ch in chains) or "none") + "\n")
    L_.append("### (c) context across representative CPR genomes\n")
    L_.append(tbl(["module", "genomes", "loci", "loci overlapping a removed-side (DEL / REP) element"],
                  [(m, v[0], v[1], v[2]) for m, v in c_summary.items()]) + "\n")
    L_.append("Loci listed in " + f"{OUT}/q2_context_loci.tsv" + ".\n")
    open(REPORT, "w").write("\n".join(L_) + "\n")
    print("report", REPORT)


if __name__ == "__main__":
    main()
