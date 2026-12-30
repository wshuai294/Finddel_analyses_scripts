#!/usr/bin/env python
"""Where on the prophage do the spacers come from, are they shared between samples, and does the phage escape?

Works on the tables of bench/crispr_prophage_reads.py for the organisms of Figure A that carry many spacers against one
polymorphic prophage (SETS below: organism, Cas type, PAM, the arrays and prophage record of each sample, and one
reference copy of the prophage). Writes into --out:

  protospacer_map.tsv      every distinct spacer of the sets' arrays (leader-side reads; a new spacer needs >= 2 reads)
                           placed on the reference prophage (<= 2 edits, either strand): PAM-proximal coordinate,
                           strand, edits, PAM present, the samples that carry it as a new / as an assembly spacer
  pam_sites.tsv            candidate protospacers of the reference prophage (every PAM, both strands) per 1 kb window:
                           the expectation the observed positions are tested against
  protospacer_stats.tsv    per set: strand (exact binomial against the PAM sites' strand share), position along the
                           prophage (Kolmogorov-Smirnov D against the PAM sites, P by sampling as many sites at random),
                           clustering (index of dispersion of counts in 1 kb windows, and pairs within 50 bp, same P)
  prophage_genes.tsv       genes of the reference prophage (annot/sv_genes.tsv of its run)
  spacer_sharing.tsv       distinct new leader spacers per sample and per pair of samples (clusters at <= 2 edits)
  spacer_sharing_k.tsv     per set: new spacers found in 1, 2, .. samples, split by "on the prophage" or not
  multi_background.tsv     new leader spacers that sit in front of >= 2 different spacers (each in >= 2 reads) within
                           one sample: the same protospacer gained on two backgrounds, or a deletion behind it
  match_quality.tsv        (a) per set: spacers against the sample's OWN prophage copy by kind (assembly / new):
                           perfect, 1 to 2 edits, PAM present; (b) the whole screen: polymorphic against fixed spacers
                           that match a polymorphic prophage of their genome, perfect against 1 to 2 edits
  escape_sites.tsv         samples whose prophage copy is in the assembly: per position class (PAM + 8 nt seed, the
                           rest of the protospacer, the rest of the prophage) positions covered and positions with a
                           minor allele (>= 5 reads and >= 5 % of the reads of the genome's BAM); Fisher against the
                           rest of the prophage
  escape_variants.tsv      the variable positions themselves

Coordinates are 1-based on the reference prophage record. A protospacer is given in the orientation of the spacer as
read from the leader; "PAM-proximal coordinate" = the protospacer base next to the PAM.
Usage: python bench/crispr_protospacer_analysis.py --screen DIR --reads DIR/reads --out DIR/protospacers
"""
import argparse
import collections
import csv
import math
import os
import random
import re
import sys

import edlib
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_prophage_screen import BATCH, rc, read_fasta, tsv_rows, write_tsv  # noqa: E402
from fig_crispr_data import cas_type, fisher  # noqa: E402

# PAM = (motif, offset of its first base from the first base of the protospacer, in the spacer's orientation)
SETS = [
    dict(name="Megasphaera elsdenii, type I-F", organism="Megasphaera elsdenii", cas="I-F", pam=("CC", -2),
         samples=[("cow_bioreactor_1_636_C", "findel_DEL_88", "rumen reactor 1"),
                  ("cow_bioreactor_2_601_C", "findel_INS_101", "rumen reactor 2"),
                  ("cow_bioreactor_4_1750_C", "findel_DEL_42", "rumen reactor 4"),
                  ("cow_bioreactor_5_1162_C", "findel_DEL_36", "rumen reactor 5")],
         reference=("cow_bioreactor_1_636_C", "findel_DEL_88")),
    dict(name="Thiobacillaceae JADJCP01, type II-C", organism="Thiobacillaceae JADJCP01", cas="II-C", pam=("TTGC", -8),
         samples=[("madison_200702a_39_C", "findel_INS_4", "replicate A"),
                  ("madison_200702b_595_C", "findel_INS_15", "replicate B")],
         reference=("madison_200702b_595_C", "findel_INS_15")),
    dict(name="Thiobacillaceae JADJCP01, type I-C", organism="Thiobacillaceae JADJCP01", cas="I-C", pam=("TTC", -3),
         samples=[("madison_200702a_39_C", "findel_INS_4", "replicate A"),
                  ("madison_200702b_595_C", "findel_INS_15", "replicate B")],
         reference=("madison_200702b_595_C", "findel_INS_15")),
]
TOK = re.compile(r"([an]\d+)")


def place(seq, ref):
    """Best placement of a spacer on the reference, either strand: (edits, start, end, strand) 1-based, or None."""
    best = None
    for strand, q in (("+", seq), ("-", rc(seq))):
        r = edlib.align(q, ref, mode="HW", task="locations", k=2)
        if r["editDistance"] < 0:
            continue
        s, e = r["locations"][0]
        if best is None or r["editDistance"] < best[0]:
            best = (r["editDistance"], s + 1, e + 1, strand)
    return best


def flank5(ref, start, end, strand, n=10):
    """The n bases before the protospacer in the spacer's orientation."""
    return ref[max(0, start - 1 - n):start - 1] if strand == "+" else rc(ref[end:end + n])


def pam_ok(f5, pam):
    motif, off = pam
    i = len(f5) + off
    return int(i >= 0 and f5[i:i + len(motif)] == motif)


def pam_sites(ref, pam):
    """[(PAM-proximal coordinate 1-based, strand)] of every candidate protospacer."""
    motif, off = pam
    out, L = [], len(ref)
    for strand, s in (("+", ref), ("-", rc(ref))):
        for m in re.finditer(f"(?={motif})", s):
            p = m.start() - off                      # 0-based first base of the protospacer on this strand
            if 0 <= p < L:
                out.append((p + 1 if strand == "+" else L - p, strand))
    return out


def binom_two_sided(k, n, p):
    pk = [math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(n + 1)]
    return min(1.0, sum(x for x in pk if x <= pk[k] + 1e-12))


def ks(obs, exp_sorted):
    """Kolmogorov-Smirnov D of observed coordinates against the candidate sites."""
    import bisect
    obs = sorted(obs)
    d, n, m = 0.0, len(obs), len(exp_sorted)
    for i, x in enumerate(obs):
        f = bisect.bisect_right(exp_sorted, x) / m
        d = max(d, abs((i + 1) / n - f), abs(i / n - bisect.bisect_left(exp_sorted, x) / m))
    return d


def dispersion(pos, L, w=1000):
    c = collections.Counter((p - 1) // w for p in pos)
    v = [c.get(i, 0) for i in range((L - 1) // w + 1)]
    mean = sum(v) / len(v)
    return (sum((x - mean) ** 2 for x in v) / len(v)) / mean if mean else 0.0


def close_pairs(pos, d=50):
    p = sorted(pos)
    return sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[j] - p[i] <= d)


def cluster(seqs):
    """Greedy clusters of spacer sequences at <= 2 edits: {sequence: cluster id}."""
    reps, out = [], {}
    for s in sorted(set(seqs), key=lambda x: (-len(x), x)):
        for i, r in enumerate(reps):
            if abs(len(r) - len(s)) <= 2 and min(edlib.align(q, r, mode="NW", task="distance", k=2)["editDistance"]
                                                 for q in (s,)) != -1:
                out[s] = i
                break
        else:
            reps.append(s)
            out[s] = len(reps) - 1
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--screen", required=True)
    ap.add_argument("--reads", required=True, help="output folder of crispr_prophage_reads.py with the sets' genomes")
    ap.add_argument("--out", required=True)
    ap.add_argument("--permutations", type=int, default=10000)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    random.seed(1)
    ginfo = {g["genome"]: g for g in tsv_rows(f"{a.screen}/genomes.tsv")}
    want = {f"{g}|{rec}" for s in SETS for g, rec, _ in s["samples"]}
    tseq = {k: v for k, v in read_fasta(f"{a.screen}/targets.fa").items() if k in want}

    map_rows, site_rows, stat_rows, gene_rows, share_rows, sharek_rows, multi_rows, match_rows = ([] for _ in range(8))
    esc_rows, var_rows = [], []
    for S in SETS:
        ref = tseq["|".join(S["reference"])]
        L = len(ref)
        # ---- the spacers of every sample
        per_sample, seq_all = {}, []
        for g, rec, sname in S["samples"]:
            gdir = f"{a.reads}/{g}"
            arrays = {o["array"]: o for o in tsv_rows(f"{gdir}/arrays_oriented.tsv")
                      if o["leader"] and cas_type(o["cas_pfam"]) == S["cas"]}
            seq_of = {}
            for x in tsv_rows(f"{gdir}/spacer_labels.tsv"):
                if x["array"] in arrays and x["side"] == arrays[x["array"]]["leader"]:
                    seq_of.setdefault((x["array"], x["label"]), x["seq"])
            reads, lead, nxt = collections.Counter(), collections.Counter(), collections.defaultdict(collections.Counter)
            n_reads = collections.Counter()
            for r in tsv_rows(f"{gdir}/array_reads.tsv"):
                if r["array"] not in arrays or r["side"] != arrays[r["array"]]["leader"]:
                    continue
                labs = [m.group(1) for m in (TOK.match(t) for t in r["order"].split()) if m]
                n_reads[r["array"]] += 1
                k = int(r["n_new_leader"])
                for i, lab in enumerate(labs):
                    reads[(r["array"], lab)] += 1
                    if i < k:
                        lead[(r["array"], lab)] += 1
                        if i + 1 < len(labs):
                            nxt[(r["array"], lab)][labs[i + 1]] += 1
            sp = []
            for (arr, lab), n in reads.items():
                kind = "assembly" if lab.startswith("a") else "new"
                if (kind == "new" and n < 2) or (arr, lab) not in seq_of:
                    continue
                sp.append(dict(array=arr, label=lab, kind=kind, seq=seq_of[(arr, lab)], reads=n,
                               leading=int(lead[(arr, lab)] >= 2)))
            per_sample[g] = dict(spacers=sp, name=sname, record=rec, arrays=arrays, n_reads=sum(n_reads.values()))
            seq_all += [x["seq"] for x in sp]
            for (arr, lab), c in nxt.items():
                solid = {k2: v for k2, v in c.items() if v >= 2}
                if len(solid) >= 2:
                    multi_rows.append(dict(set=S["name"], sample=sname, genome=g, array=arr.split("|")[1], label=lab,
                                           spacer=seq_of.get((arr, lab), ""), reads_leading=lead[(arr, lab)],
                                           backgrounds=len(solid),
                                           behind="; ".join(f"{k2} x{v}" for k2, v in sorted(solid.items(), key=lambda kv: -kv[1]))))
        cl = cluster(seq_all)
        # ---- on the reference prophage
        placed = {}
        for s in set(seq_all):
            p = place(s, ref)
            if p:
                placed[cl[s]] = min(placed.get(cl[s], p), p)
        info = collections.defaultdict(lambda: dict(new=set(), assembly=set(), reads=0, seq="", leading=0))
        for g, d in per_sample.items():
            for x in d["spacers"]:
                c = info[cl[x["seq"]]]
                c[x["kind"]].add(d["name"])
                c["reads"] += x["reads"]
                c["seq"] = c["seq"] or x["seq"]
                c["leading"] |= x["leading"]
        sites = pam_sites(ref, S["pam"])
        obs_new, obs_strand = [], []
        seen_site = set()
        for cid, c in sorted(info.items()):
            p = placed.get(cid)
            row = dict(set=S["name"], organism=S["organism"], cas_type=S["cas"], spacer_cluster=cid, spacer=c["seq"],
                       reads=c["reads"], samples_new=", ".join(sorted(c["new"])),
                       samples_assembly=", ".join(sorted(c["assembly"])), n_samples=len(c["new"] | c["assembly"]),
                       kind="new" if c["new"] and not c["assembly"] else ("assembly" if not c["new"] else "both"),
                       leading_new=c["leading"], on_prophage=int(p is not None))
            if p:
                ed, st, en, strand = p
                f5 = flank5(ref, st, en, strand)
                prox = st if strand == "+" else en
                row.update(start=st, end=en, strand=strand, edits=ed, flank5=f5, pam=pam_ok(f5, S["pam"]),
                           pam_proximal=prox)
                if c["new"] and (prox, strand) not in seen_site:
                    seen_site.add((prox, strand))
                    obs_new.append(prox)
                    obs_strand.append(strand)
            map_rows.append(row)
        win = collections.Counter(((p - 1) // 1000, s) for p, s in sites)
        for w in range((L - 1) // 1000 + 1):
            site_rows.append(dict(set=S["name"], window_start=w * 1000 + 1, plus=win[(w, "+")], minus=win[(w, "-")]))
        # ---- strand, position, clustering against the PAM sites
        n = len(obs_new)
        f_plus = sum(1 for _, s in sites if s == "+") / len(sites)
        k_plus = obs_strand.count("+")
        cand = sorted(p for p, _ in sites)
        d_obs, disp_obs, pairs_obs = ks(obs_new, cand), dispersion(obs_new, L), close_pairs(obs_new)
        ge_d = ge_disp = ge_pairs = 0
        disp_null, pairs_null = [], []
        for _ in range(a.permutations):
            x = random.sample(cand, n)
            ge_d += ks(x, cand) >= d_obs
            dn, pn = dispersion(x, L), close_pairs(x)
            disp_null.append(dn)
            pairs_null.append(pn)
            ge_disp += dn >= disp_obs
            ge_pairs += pn >= pairs_obs
        P = lambda k: round((k + 1) / (a.permutations + 1), 5)
        stat_rows.append(dict(set=S["name"], reference="|".join(S["reference"]), prophage_bp=L, pam=S["pam"][0],
                              pam_sites=len(sites), pam_sites_plus_share=round(f_plus, 4),
                              new_spacer_clusters=sum(1 for c in info.values() if c["new"]),
                              protospacers_on_reference=n, plus=k_plus, minus=n - k_plus,
                              strand_p=round(binom_two_sided(k_plus, n, f_plus), 5) if n else "",
                              ks_d=round(d_obs, 4), ks_p=P(ge_d), dispersion=round(disp_obs, 3),
                              dispersion_null_mean=round(sum(disp_null) / len(disp_null), 3), dispersion_p=P(ge_disp),
                              pairs_within_50bp=pairs_obs, pairs_null_mean=round(sum(pairs_null) / len(pairs_null), 2),
                              pairs_p=P(ge_pairs),
                              with_pam=sum(1 for r in map_rows if r["set"] == S["name"] and r.get("pam") and
                                           r["kind"] != "assembly" and r["on_prophage"])))
        # ---- genes of the reference prophage
        gref, rref = S["reference"]
        gpath = f"{ginfo[gref]['dir'].strip()}/annot/sv_genes.tsv"
        if os.path.exists(gpath) and not any(x["set"] == S["name"] for x in gene_rows):
            for x in tsv_rows(gpath):
                if x["sv_id"] == rref and x["feature_type"] == "cds":
                    gene_rows.append(dict(set=S["name"], start=x["start"], end=x["end"], strand=x["strand"],
                                          product=x["product"], tags=x.get("tags", ""),
                                          virus_hallmark=x.get("virus_hallmark", "")))
        # ---- sharing between samples (new leader spacers, clusters)
        new_of = {d["name"]: {cl[x["seq"]] for x in d["spacers"] if x["kind"] == "new"} for d in per_sample.values()}
        names = [s[2] for s in S["samples"]]
        for i, x in enumerate(names):
            for y in names[i:]:
                share_rows.append(dict(set=S["name"], sample_1=x, sample_2=y, new_1=len(new_of[x]), new_2=len(new_of[y]),
                                       shared=len(new_of[x] & new_of[y]),
                                       shared_on_prophage=len({c for c in new_of[x] & new_of[y] if c in placed})))
        cnt = collections.Counter()
        for cid in set().union(*new_of.values()):
            cnt[(sum(cid in v for v in new_of.values()), int(cid in placed))] += 1
        for (k, onp), v in sorted(cnt.items()):
            sharek_rows.append(dict(set=S["name"], in_samples=k, on_prophage=onp, new_spacers=v))
        # ---- match quality against the sample's own copy, assembly against new spacers
        for g, d in per_sample.items():
            own = tseq[f"{g}|{d['record']}"]
            tally = collections.Counter()
            for x in d["spacers"]:
                p = place(x["seq"], own)
                if not p:
                    continue
                ed, st, en, strand = p
                ok = pam_ok(flank5(own, st, en, strand), S["pam"])
                tally[(x["kind"], "perfect" if ed == 0 else "1 to 2 edits", ok)] += 1
            for kind in ("assembly", "new"):
                tot = sum(v for k2, v in tally.items() if k2[0] == kind)
                match_rows.append(dict(scope=S["name"], sample=d["name"], spacers=kind, on_own_prophage=tot,
                                       perfect=sum(v for k2, v in tally.items() if k2[0] == kind and k2[1] == "perfect"),
                                       edits_1_2=sum(v for k2, v in tally.items() if k2[0] == kind and k2[1] != "perfect"),
                                       with_pam=sum(v for k2, v in tally.items() if k2[0] == kind and k2[2]),
                                       perfect_with_pam=tally[(kind, "perfect", 1)]))
        # ---- escape: variable positions of the prophage copy in the reads, samples with the copy in the assembly
        for g, d in per_sample.items():
            t = next((x for x in tsv_rows(f"{a.reads}/{g}/prophage_states.tsv") if x["record"] == d["record"]), None)
            if not t or t["svtype"] != "DEL":
                continue
            own = tseq[f"{g}|{d['record']}"]
            chrom = read_fasta(ginfo[g]["fa"])
            contig = next(iter(chrom))
            p0 = chrom[contig].find(own[:200])          # 0-based start of the copy on the chromosome
            if p0 < 0:
                continue
            bam = pysam.AlignmentFile(f"{BATCH}/{ginfo[g]['category']}/genomes/{g}/{g}.nc.bam")
            cov = bam.count_coverage(contig, p0, p0 + len(own), quality_threshold=0)
            cls = ["rest of the prophage"] * len(own)
            for x in d["spacers"]:
                if x["kind"] != "new":
                    continue
                p = place(x["seq"], own)
                if not p or p[0] != 0:
                    continue
                ed, st, en, strand = p
                motif, off = S["pam"]
                for i in range(st - 1, en):
                    if cls[i] == "rest of the prophage":
                        cls[i] = "rest of the protospacer"
                seed = range(st - 1, st + 7) if strand == "+" else range(en - 8, en)
                pamr = range(st - 1 + off, st - 1 + off + len(motif)) if strand == "+" else \
                    range(en - off - len(motif), en - off)
                for i in list(seed) + list(pamr):
                    if 0 <= i < len(own):
                        cls[i] = "PAM and seed"
            tot, var = collections.Counter(), collections.Counter()
            for i in range(len(own)):
                c = [cov[b][i] for b in range(4)]
                depth, major = sum(c), max(c)
                if depth < 20:
                    continue
                tot[cls[i]] += 1
                if depth - major >= 5 and (depth - major) / depth >= 0.05:
                    var[cls[i]] += 1
                    var_rows.append(dict(set=S["name"], sample=d["name"], genome=g, record=d["record"], position=i + 1,
                                         position_class=cls[i], depth=depth, minor_reads=depth - major,
                                         minor_fraction=round((depth - major) / depth, 4)))
            r0 = "rest of the prophage"
            for c in ("PAM and seed", "rest of the protospacer", r0):
                pval, odds = fisher(var[c], tot[c] - var[c], var[r0], tot[r0] - var[r0]) if c != r0 else ("", "")
                esc_rows.append(dict(set=S["name"], sample=d["name"], genome=g, record=d["record"], position_class=c,
                                     positions=tot[c], variable=var[c],
                                     variable_per_kb=round(1000 * var[c] / tot[c], 2) if tot[c] else "",
                                     odds_ratio_vs_rest=round(odds, 2) if odds != "" and odds != float("inf") else odds,
                                     fisher_p=f"{pval:.3g}" if pval != "" else ""))
    # ---- the whole screen: polymorphic against fixed spacers that match a polymorphic prophage of their genome
    arrays = list(tsv_rows(f"{a.screen}/arrays.tsv"))
    clean = {x["array"] for x in arrays if float(x["redundant_fraction"]) <= 0.3}
    targets = {t["target"]: t for t in tsv_rows(f"{a.screen}/targets.tsv")}
    viral = {t for t, r in targets.items() if r["viral"] and int(r["seq_len"]) >= 5000}
    poly, g_unit = set(), set()
    for r in tsv_rows(f"{a.screen}/array_records.tsv"):
        if r["array"] in clean and r["kind"] in ("spacer_units", "insert_with_spacers"):
            poly.update(x for x in r["spacers"].split(",") if x)
            g_unit.add(r["genome"])
    g_both = g_unit & {targets[t]["genome"] for t in viral}      # the genomes of panel a's enrichment
    best = {}
    for h in tsv_rows(f"{a.screen}/hits.tsv"):
        if h["target_in_array"] == "0" and h["array"] in clean and h["target"] in viral and \
                h["spacer_genome"] in g_both and targets[h["target"]]["genome"] == h["spacer_genome"]:
            best[h["spacer"]] = min(best.get(h["spacer"], 9), int(h["edit"]))
    for kind, sel in (("polymorphic", lambda s: s in poly), ("fixed", lambda s: s not in poly)):
        v = [e for s, e in best.items() if sel(s)]
        match_rows.append(dict(scope="screen, genomes with both polymorphisms", sample="all", spacers=kind,
                               on_own_prophage=len(v),
                               perfect=sum(e == 0 for e in v), edits_1_2=sum(e > 0 for e in v), with_pam="",
                               perfect_with_pam=""))

    def out(name, rows):
        fields = []
        for r in rows:
            fields += [k for k in r if k not in fields]
        write_tsv(f"{a.out}/{name}", rows, fields or ["empty"])

    for name, rows in (("protospacer_map.tsv", map_rows), ("pam_sites.tsv", site_rows),
                       ("protospacer_stats.tsv", stat_rows), ("prophage_genes.tsv", gene_rows),
                       ("spacer_sharing.tsv", share_rows), ("spacer_sharing_k.tsv", sharek_rows),
                       ("multi_background.tsv", multi_rows), ("match_quality.tsv", match_rows),
                       ("escape_sites.tsv", esc_rows), ("escape_variants.tsv", var_rows)):
        out(name, rows)
    for r in stat_rows:
        print(f"{r['set']}: prophage {r['prophage_bp']} bp, {r['pam_sites']} {r['pam']} sites ({r['pam_sites_plus_share']} on +); "
              f"{r['new_spacer_clusters']} new spacers, {r['protospacers_on_reference']} on the reference "
              f"({r['with_pam']} with PAM); strand {r['plus']} / {r['minus']} P {r['strand_p']}; KS D {r['ks_d']} P {r['ks_p']}; "
              f"dispersion {r['dispersion']} (null {r['dispersion_null_mean']}) P {r['dispersion_p']}; pairs within 50 bp "
              f"{r['pairs_within_50bp']} (null {r['pairs_null_mean']}) P {r['pairs_p']}")
    for r in share_rows:
        if r["sample_1"] != r["sample_2"]:
            print(f"  sharing {r['set'][:24]:24s} {r['sample_1']} ({r['new_1']}) x {r['sample_2']} ({r['new_2']}): "
                  f"{r['shared']} shared, {r['shared_on_prophage']} of them on the prophage")
    for r in sharek_rows:
        print(f"  {r['set'][:30]:30s} in {r['in_samples']} samples, on prophage {r['on_prophage']}: {r['new_spacers']}")
    print(f"  multi-background new spacers: {len(multi_rows)}")
    for r in match_rows:
        print(f"  match {r['scope'][:30]:30s} {r['sample']:16s} {r['spacers']:11s} on own prophage {r['on_own_prophage']:4d} "
              f"perfect {r['perfect']:4d} edits 1-2 {r['edits_1_2']:3d} with PAM {r['with_pam']} perfect+PAM {r['perfect_with_pam']}")
    for r in esc_rows:
        print(f"  escape {r['sample']:16s} {r['record']:14s} {r['position_class']:24s} positions {r['positions']:6d} variable "
              f"{r['variable']:4d} per kb {r['variable_per_kb']} OR {r['odds_ratio_vs_rest']} P {r['fisher_p']}")


if __name__ == "__main__":
    csv.field_size_limit(1 << 30)
    main()
