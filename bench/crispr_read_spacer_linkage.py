#!/usr/bin/env python3
"""Do the spacers read from single reads add host-to-target links that the assembled arrays do not give (bench only).

Test of the statement "read-level spacers give more linkage". For the CRISPR arrays of a sample, every spacer sequence
of spacers.tsv is put in one of three sets:
  assembly   the sequence stands verbatim (either strand) in the assembled array (arrays_oriented.tsv interval of the
             host genome, fetched from the sample assembly): what an assembly-only analysis has;
  variant    a read form of an assembly spacer (label a<k>: <= 2 edits from it), not verbatim in the assembly;
  new        a spacer seen only in reads (label n<k>, new = 1).
All were searched against the sample assembly by bench/crispr_spacer_contig_targets.py (whole spacer aligned, <= 2
differences, hits inside arrays removed). The unit of evidence is the protospacer locus, not the spacer sequence:
hits of one host on one contig whose start and end both lie within 4 nt are one locus (read forms of one spacer
differ by a base or a boundary and would otherwise count several times). A link = (host genome, target contig) with
>= 1 locus; a locus belongs to the assembly when a verbatim assembly spacer hits it, else to "variant", else to "new".
Target contigs that are host genomes of the screen are counted apart and are not part of the headline.

Per sample: links from the assembly spacers, with the variants, with the new spacers; the links only the reads give;
target contigs and phage contigs (hallmark gene) that get a host; the same for links with >= 2 loci. Checks:
  agreement  on contigs that assembly spacers already link to a host, the share of new-spacer loci whose host is one
             of those hosts (same genome / same genus label), beside the same share for assembly loci against the
             other assembly loci of the contig (leave one out).
  chance     the same search with every spacer sequence shuffled (DIR/<sample>.shuffled): links the match rule gives
             for sequences that are no spacers.
Two kinds of spacer are set aside first, in every set alike: low-complexity ones (microsatellite-like: >= 80 % of
positions equal to the base 1 to 4 positions on; they match unrelated repeats) and repeat-family ones (hits on more
than --max-contigs contigs: the target is a multi-copy element spread over many genomes, e.g. two new spacers of hot
spring 2 BPHB01 a1 on ~400 contigs each; such a spacer names no particular target contig). A phage population that
hifiasm split into strain contigs gives up to ~35 contigs per spacer, so the default bound is 50; the spacers set
aside and the links they would have made are reported.

Writes into --out: linkage_by_sample.tsv, linkage_pairs.tsv (one row per link), linkage_agreement.tsv.

Usage: python bench/crispr_read_spacer_linkage.py --targets DIR/walks/contig_targets --screen DIR \
    --assemblies DIR/walks/contig_targets/assemblies.tsv --out DIR/linkage
"""
import argparse
import collections
import glob
import os

import pandas as pd
import pysam

COMP = str.maketrans("ACGT", "TGCA")


def low_complexity(s):
    return max(sum(1 for i in range(len(s) - k) if s[i] == s[i + k]) / (len(s) - k) for k in (1, 2, 3, 4)) >= 0.8


def assembled_arrays(screen, sample, fasta):
    """{genome: the sequence of its assembled arrays, both strands, joined} from arrays_oriented.tsv."""
    fa = pysam.FastaFile(fasta)
    names = set(fa.references)
    out = collections.defaultdict(str)
    for f in glob.glob(f"{screen}/reads_all/{sample}_*/arrays_oriented.tsv"):
        g = os.path.basename(os.path.dirname(f))
        if not g[len(sample) + 1:].split("_")[0].isdigit():
            continue
        for r in pd.read_csv(f, sep="\t", keep_default_na=False).itertuples():
            if r.contig not in names:                    # a genome of another assembly of the sample (soil_1_1513_C,
                continue                                 # DPANN, from the SR-VP assembly): no verbatim spacers here
            L = fa.get_reference_length(r.contig)
            s = fa.fetch(r.contig, max(0, int(r.start) - 60), min(L, int(r.end) + 60)).upper()
            out[g] += "|" + s + "|" + s.translate(COMP)[::-1]
    return out


def loci(rows):
    """Cluster hits (start, end, set) of one host on one contig: same locus when start and end are within 4 nt.
    Returns the list of sets ('assembly' < 'variant' < 'new': the best one of the locus)."""
    rank = {"assembly": 0, "variant": 1, "new": 2}
    out = []
    for st, en, kind in sorted(rows):
        if out and abs(st - out[-1][0]) <= 4 and abs(en - out[-1][1]) <= 4:
            if rank[kind] < rank[out[-1][2]]:
                out[-1][2] = kind
        else:
            out.append([st, en, kind])
    return [k for _, _, k in out]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--screen", required=True, help="the screen directory (profile/, reads_all/)")
    ap.add_argument("--assemblies", required=True, help="TSV sample, assembly FASTA")
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--max-contigs", type=int, default=50)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    prof = pd.read_csv(f"{a.screen}/profile/profile_arrays.tsv", sep="\t", keep_default_na=False)
    taxon = dict(zip(prof.genome, prof.taxon))
    category = dict(zip(prof.genome.str.rsplit("_", n=2).str[0], prof.category))
    asm = dict(x.rstrip("\n").split("\t")[:2] for x in open(a.assemblies) if x.strip() and not x.startswith("sample"))
    genus = lambda g: taxon.get(g, g).split()[0]
    samples = a.samples or sorted(s for s in asm if os.path.exists(f"{a.targets}/{s}/done")
                                  or os.path.exists(f"{a.targets}/{s}/spacer_targets.tsv"))
    rows, pair_rows, agree_rows = [], [], []
    for s in samples:
        d = f"{a.targets}/{s}"
        sp = pd.read_csv(f"{d}/spacer_targets.tsv", sep="\t", keep_default_na=False)
        n_low = int(sp.seq.map(low_complexity).sum())
        sp = sp[~sp.seq.map(low_complexity)].copy()
        arr = assembled_arrays(a.screen, s, asm[s])
        hosts_of = {r.spacer_id: sorted({x.split("|")[0] for x in r.arrays.split(",") if x}) for r in sp.itertuples()}
        kind = {}
        for r in sp.itertuples():
            if int(r.new):
                kind[r.spacer_id] = "new"
            else:
                kind[r.spacer_id] = "assembly" if any(r.seq in arr.get(h, "") for h in hosts_of[r.spacer_id]) else "variant"
        sp["set"] = sp.spacer_id.map(kind)
        hits = pd.read_csv(f"{d}/spacer_contig_hits.tsv", sep="\t", keep_default_na=False)
        hits = hits[(hits.kind != "array") & hits.spacer_id.isin(kind)]
        per = hits.groupby("spacer_id").contig.nunique()
        family = set(per.index[per > a.max_contigs])
        n_family_links = len({(h, c) for sid, c in zip(hits.spacer_id, hits.contig) if sid in family for h in hosts_of[sid]})
        hits = hits[~hits.spacer_id.isin(family)]
        tc = pd.read_csv(f"{d}/target_contigs.tsv", sep="\t", keep_default_na=False)
        cls = dict(zip(tc.contig, tc["class"]))
        length = dict(zip(tc.contig, tc.length))
        raw = collections.defaultdict(list)
        for r in hits.itertuples():
            for h in hosts_of[r.spacer_id]:
                raw[(h, r.contig)].append((min(r.sstart, r.send), max(r.sstart, r.send), kind[r.spacer_id]))
        link = {k: collections.Counter(loci(v)) for k, v in raw.items()}
        for (h, c), v in link.items():
            pair_rows.append(dict(sample=s, host=h, host_taxon=taxon.get(h, ""), contig=c, target_class=cls.get(c, ""),
                                  target_length=length.get(c, ""), loci_assembly=v["assembly"], loci_variant=v["variant"],
                                  loci_new=v["new"],
                                  source="assembly" if v["assembly"] else "variant of an assembly spacer" if v["variant"] else "new spacers only"))
        mob = {k: v for k, v in link.items() if cls.get(k[1]) != "own or other host genome"}
        own = {k: v for k, v in link.items() if cls.get(k[1]) == "own or other host genome"}

        def sets(links, n=1):
            A = {k for k, v in links.items() if v["assembly"] >= n}
            V = {k for k, v in links.items() if v["assembly"] + v["variant"] >= n}
            R = {k for k, v in links.items() if sum(v.values()) >= n}
            return A, V, R
        A, V, R = sets(mob)
        A2, V2, R2 = sets(mob, 2)
        phage = lambda K: {c for _, c in K if cls.get(c) == "phage (hallmark gene)"}
        sh, n_sh = f"{a.targets}/{s}.shuffled", ""
        if os.path.exists(f"{sh}/done"):
            hs = pd.read_csv(f"{sh}/spacer_contig_hits.tsv", sep="\t", keep_default_na=False)
            hs = hs[(hs.kind != "array") & hs.spacer_id.isin(kind)]
            n_sh = len({(h, r.contig) for r in hs.itertuples() for h in hosts_of[r.spacer_id]})
        hit_sp = set(hits.spacer_id)
        n_set = sp.groupby("set").size().to_dict()
        n_hit = sp[sp.spacer_id.isin(hit_sp)].groupby("set").size().to_dict()
        gained = R - V
        rows.append(dict(
            sample=s, category=category.get(s, ""), host_genomes=len({h for v in hosts_of.values() for h in v}),
            low_complexity_removed=n_low, repeat_family_spacers=len(family), repeat_family_links_set_aside=n_family_links,
            seqs_assembly=n_set.get("assembly", 0), seqs_variant=n_set.get("variant", 0), seqs_new=n_set.get("new", 0),
            seqs_assembly_with_target=n_hit.get("assembly", 0), seqs_variant_with_target=n_hit.get("variant", 0),
            seqs_new_with_target=n_hit.get("new", 0),
            loci_assembly=sum(v["assembly"] for v in mob.values()), loci_variant=sum(v["variant"] for v in mob.values()),
            loci_new=sum(v["new"] for v in mob.values()),
            links_assembly=len(A), links_with_variants=len(V), links_with_new=len(R), links_gained_by_new=len(gained),
            links_gained_2plus_loci=sum(1 for k in gained if mob[k]["new"] >= 2),
            links2_assembly=len(A2), links2_with_new=len(R2),
            targets_assembly=len({c for _, c in A}), targets_with_new=len({c for _, c in R}),
            phage_targets_assembly=len(phage(A)), phage_targets_with_new=len(phage(R)),
            hosts_assembly=len({h for h, _ in A}), hosts_with_new=len({h for h, _ in R}),
            host_genome_links_assembly=len(sets(own)[0]), host_genome_links_with_new=len(sets(own)[2]),
            links_shuffled_control=n_sh))
        # agreement: do the new loci of a contig point at a host that its assembly loci give
        ref = collections.defaultdict(dict)
        for (h, c), v in mob.items():
            if v["assembly"]:
                ref[c][h] = v["assembly"]
        for k in ("assembly", "new"):
            tot = same = gen = 0
            for (h, c), v in mob.items():
                if not v[k]:
                    continue
                # leave one out for the assembly loci: the host itself counts only with a second assembly locus
                r = {hh for hh, n in ref[c].items() if hh != h or n >= (2 if k == "assembly" else 1)}
                if not r:
                    continue
                tot += v[k]
                same += v[k] * (h in r)
                gen += v[k] * (genus(h) in {genus(x) for x in r})
            agree_rows.append(dict(sample=s, loci="assembly (leave one out)" if k == "assembly" else "new",
                                   loci_on_contigs_with_an_assembly_host=tot, same_host_genome=same, same_genus_label=gen))
    d = pd.DataFrame(rows)
    d.to_csv(f"{a.out}/linkage_by_sample.tsv", sep="\t", index=False)
    pd.DataFrame(pair_rows).to_csv(f"{a.out}/linkage_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(agree_rows).to_csv(f"{a.out}/linkage_agreement.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(d.T.to_string())
    print(pd.DataFrame(agree_rows).to_string(index=False))


if __name__ == "__main__":
    main()
