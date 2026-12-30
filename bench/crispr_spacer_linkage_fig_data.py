#!/usr/bin/env python3
"""Source data of the figure "read-level spacers and MGE-host links" (bench/plot_crispr_spacer_linkage.py).

Panel a, spacers. Per array of the screened genomes of a sample: the spacers of the assembled array (n_repeats - 1 of
arrays_oriented.tsv) and the spacers seen only in reads that hold the array (labels n<k> of spacer_labels.tsv). The
labels are given per side of the array and a read from the other side shows the spacer on the other strand, so the
read-only sequences of an array are clustered on either strand at <= 2 edits and the clusters are counted;
low-complexity sequences are left out.

Both panels count the read-level spacers of the clone only (clone_labels: the rule of panel a of the figure, shuai
2026-11-16): a spacer carried only by reads of a related strain (flank identity below the clone's) is left out; the
counts with those reads are kept in the columns *_any_strain.

Panel b, links. A link = (host genome, target contig) with a protospacer locus of a spacer of that host (search and
rules of bench/crispr_spacer_contig_targets.py and bench/crispr_read_spacer_linkage.py: whole spacer, <= 2 differences,
loci instead of sequences, low-complexity and repeat-family spacers set aside). Further here:
  - a hit beside the CRISPR repeat of the spacer's own array (repeat found within 70 nt at <= 20 % edit distance) is a
    hit in an array of another contig and is removed (the flank test of the search misses arrays cut by a contig end
    or with one repeat);
  - a hit on the host genome itself is no link;
  - the target must be an MGE by geNomad: the contig is called virus or plasmid, or the locus lies inside a provirus
    geNomad cuts out of the contig.
Links are counted with >= 1 and with >= 2 loci (distinct spacers): "assembly" from the spacers that stand verbatim in
the assembled array, "with reads" from all spacers (read forms of assembly spacers and read-only spacers added).

Writes into --out: crispr_spacer_linkage_source_data.csv (one row per sample), crispr_spacer_linkage_arrays.csv (one
row per array), crispr_spacer_linkage_links.csv (one row per link).

Order of the steps for a sample: the spacer search (scripts/run_crispr_spacer_contig_targets_slurm.sh), this script
with --write-targets (the target contigs of every sample as DIR/<sample>/target_contigs.fa), geNomad on them
(scripts/run_crispr_target_genomad_slurm.sh, output DIR/<sample>/genomad), this script without the option.

Usage: python bench/crispr_spacer_linkage_fig_data.py --targets DIR/walks/contig_targets --screen DIR \\
    --assemblies DIR/walks/contig_targets/assemblies.tsv --out bench/figures/crispr_spacer_linkage/source_data
"""
import argparse
import collections
import glob
import os
import statistics
import sys

import edlib
import pandas as pd
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_read_spacer_linkage import COMP, assembled_arrays, loci, low_complexity  # noqa: E402


def rc(s):
    return s.translate(COMP)[::-1]


def cluster_count(seqs, k=8):
    """Number of clusters of spacer sequences joined on either strand at <= 2 edits (greedy, longest first)."""
    reps, index = [], collections.defaultdict(set)
    for s in sorted(set(seqs), key=lambda x: (-len(x), x)):
        cand = set()
        for t in (s, rc(s)):
            for i in range(len(t) - k + 1):
                cand |= index.get(t[i:i + k], set())
        hit = False
        for j in cand:
            r = reps[j]
            if abs(len(r) - len(s)) > 2:
                continue
            if any(edlib.align(t, r, mode="NW", task="distance", k=2)["editDistance"] != -1 for t in (s, rc(s))):
                hit = True
                break
        if not hit:
            for i in range(len(s) - k + 1):
                index[s[i:i + k]].add(len(reps))
            reps.append(s)
    return len(reps)


def clone_labels(gdir):
    """{(array, side, label)} of the spacers carried by reads of the clone, the rule of bench/crispr_spacer_profile.py
    (panel a of the figure) per spacer: the median flank identity (2 kb outside the array, read against the assembly)
    of the reads that carry the spacer is >= 0.998, or within 0.001 of the median of the reads with the commonest end
    spacer of that side (libraries whose every read is below 0.998); a spacer whose reads have no flank identity stays in.
    Otherwise the reads are a related strain mapped onto the genome."""
    d = pd.read_csv(f"{gdir}/array_reads.tsv", sep="\t", keep_default_na=False)
    out = set()
    for (arr, side), sub in d.groupby(["array", "side"]):
        labs = [[t.split("[")[0] for t in o.split()] for o in sub.order]
        ident = [float(x) if x != "" else None for x in sub.flank2k_identity]
        first = collections.Counter(x[0] for x in labs if x)
        if not first:
            continue
        modal = first.most_common(1)[0][0]
        ym = [i for x, i in zip(labs, ident) if x and x[0] == modal and i is not None]
        y = statistics.median(ym) if ym else None
        per = collections.defaultdict(list)
        for x, i in zip(labs, ident):
            for lab in set(x):
                per[lab].append(i)
        for lab, v in per.items():
            v = [i for i in v if i is not None]
            x = statistics.median(v) if v else None
            if x is None or x >= 0.998 or (y is not None and x >= y - 0.001):
                out.add((arr, side, lab))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--screen", required=True)
    ap.add_argument("--assemblies", required=True)
    ap.add_argument("--max-contigs", type=int, default=50)
    ap.add_argument("--samples", nargs="*", help="only these samples of --assemblies")
    ap.add_argument("--genomad-pooled", help="a geNomad run on the target contigs of several samples "
                    "(scripts/run_crispr_target_genomad_pooled_slurm.sh), for the samples without a run of their own")
    ap.add_argument("--write-targets", action="store_true",
                    help="only write DIR/<sample>/target_contigs.fa (the contigs with a hit), the input of geNomad")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    prof = pd.read_csv(f"{a.screen}/profile/profile_arrays.tsv", sep="\t", keep_default_na=False)
    taxon = dict(zip(prof.genome, prof.taxon))
    category = dict(zip(prof.genome.str.rsplit("_", n=2).str[0], prof.category))
    table = [x.rstrip("\n").split("\t") for x in open(a.assemblies) if x.strip() and not x.startswith("sample")]
    asm = {x[0]: x[1] for x in table if not a.samples or x[0] in a.samples}
    category.update({x[0]: x[2] for x in table if len(x) > 2 and x[2]})        # a third column names the environment
    rows, arr_rows, link_rows = [], [], []
    for s in asm:
        d = f"{a.targets}/{s}"
        if a.write_targets:
            if not os.path.exists(f"{d}/spacer_contig_hits.tsv"):
                continue
            sp = pd.read_csv(f"{d}/spacer_targets.tsv", sep="\t", keep_default_na=False)
            ok = set(sp.spacer_id[~sp.seq.map(low_complexity).astype(bool)])
            hits = pd.read_csv(f"{d}/spacer_contig_hits.tsv", sep="\t", keep_default_na=False)
            hits = hits[(hits.kind != "array") & hits.spacer_id.isin(ok)]
            per = hits.groupby("spacer_id").contig.nunique()
            hits = hits[~hits.spacer_id.isin(set(per.index[per > a.max_contigs]))]
            fa = pysam.FastaFile(asm[s])
            with open(f"{d}/target_contigs.fa", "w") as fh:
                for c in sorted(set(hits.contig)):
                    fh.write(f">{c}\n{fa.fetch(c)}\n")
            print(f"{s}: {hits.contig.nunique()} target contigs -> {d}/target_contigs.fa")
            continue
        G = f"{d}/genomad/target_contigs_summary/target_contigs_"
        if not os.path.exists(f"{d}/genomad/done"):
            pooled = a.genomad_pooled and os.path.exists(f"{a.genomad_pooled}/done") and \
                s in open(f"{a.genomad_pooled}/samples.txt").read().split()
            if not pooled or not os.path.exists(f"{d}/done"):
                continue
            G = f"{a.genomad_pooled}/target_contigs_summary/target_contigs_"
        # ---- panel a: spacers per array
        repeat, clone, label_of = {}, set(), collections.defaultdict(set)
        own = collections.defaultdict(set)               # genome -> its contigs (the mine genomes keep the assembly's names)
        for f in sorted(glob.glob(f"{a.screen}/reads_all/{s}_*/arrays_oriented.tsv")):
            g = os.path.basename(os.path.dirname(f))
            if not g[len(s) + 1:].split("_")[0].isdigit():
                continue
            ori = pd.read_csv(f, sep="\t", keep_default_na=False)
            lab = pd.read_csv(f"{os.path.dirname(f)}/spacer_labels.tsv", sep="\t", keep_default_na=False)
            clone |= clone_labels(os.path.dirname(f))
            for x in lab.itertuples():
                label_of[(x.array, x.seq.upper())].add((x.array, x.side, x.label))
            for r in ori.itertuples():
                repeat[r.array] = r[7].upper()
                own[g].add(r.contig)
                nl = lab[(lab.array == r.array) & lab.label.str.startswith("n")]
                ok = lambda x: len(x) >= 20 and not set(x) - set("ACGT") and not low_complexity(x)
                new = [x.upper() for x in nl.seq if ok(x.upper())]
                new_c = [x.seq.upper() for x in nl.itertuples() if ok(x.seq.upper()) and (x.array, x.side, x.label) in clone]
                arr_rows.append(dict(sample=s, genome=g, taxon=taxon.get(g, ""), array=r.array.split("|")[1],
                                     spacers_assembly=int(r.n_repeats) - 1, spacers_read_only=cluster_count(new_c),
                                     spacers_read_only_any_strain=cluster_count(new)))
        # ---- panel b: links
        sp = pd.read_csv(f"{d}/spacer_targets.tsv", sep="\t", keep_default_na=False)
        sp = sp[~sp.seq.map(low_complexity).astype(bool)]
        arr = assembled_arrays(a.screen, s, asm[s])
        hosts_of = {r.spacer_id: sorted({x.split("|")[0] for x in r.arrays.split(",") if x}) for r in sp.itertuples()}
        kind = {r.spacer_id: "new" if int(r.new) else "assembly" if any(r.seq in arr.get(h, "") for h in hosts_of[r.spacer_id])
                else "variant" for r in sp.itertuples()}
        # a read-level spacer counts for its host when a read of the clone carries it in that host's array
        in_clone = {(r.spacer_id, h): any(k in clone for ar in r.arrays.split(",") if ar.split("|")[0] == h
                                          for q in (r.seq, rc(r.seq)) for k in label_of.get((ar, q), ()))
                    for r in sp.itertuples() for h in hosts_of[r.spacer_id]}
        hits = pd.read_csv(f"{d}/spacer_contig_hits.tsv", sep="\t", keep_default_na=False)
        hits = hits[(hits.kind != "array") & hits.spacer_id.isin(kind)]
        per = hits.groupby("spacer_id").contig.nunique()
        hits = hits[~hits.spacer_id.isin(set(per.index[per > a.max_contigs]))]
        fa = pysam.FastaFile(asm[s])
        none = pd.DataFrame(columns=["seq_name", "coordinates"])               # a sample without a target contig
        vs = pd.read_csv(G + "virus_summary.tsv", sep="\t", keep_default_na=False) if os.path.exists(G + "virus_summary.tsv") else none
        ps = pd.read_csv(G + "plasmid_summary.tsv", sep="\t", keep_default_na=False) if os.path.exists(G + "plasmid_summary.tsv") else none
        virus = {x for x in vs.seq_name if "|provirus" not in x}
        plasmid = set(ps.seq_name)
        prov = collections.defaultdict(list)
        for r in vs.itertuples():
            if "|provirus" in r.seq_name:
                x, y = r.coordinates.split("-")
                prov[r.seq_name.split("|")[0]].append((int(x), int(y)))
        n_array = n_self = 0
        raw = collections.defaultdict(list)
        mge_type = {}
        for r in hits.itertuples():
            st, en = min(r.sstart, r.send), max(r.sstart, r.send)
            L = fa.get_reference_length(r.contig)
            w = fa.fetch(r.contig, max(0, st - 71), min(L, en + 70)).upper()
            near = False
            for ar in r.arrays.split(","):
                q = repeat.get(ar)
                if q and min(edlib.align(t, w, mode="HW", task="distance")["editDistance"] for t in (q, rc(q))) <= 0.2 * len(q):
                    near = True
            if near:
                n_array += 1
                continue
            if r.contig in virus:
                t = "virus"
            elif r.contig in plasmid:
                t = "plasmid"
            elif any(st >= x and en <= y for x, y in prov.get(r.contig, ())):
                t = "provirus"
            else:
                t = "not an MGE by geNomad"
            for h in hosts_of[r.spacer_id]:
                if h == r.contig or r.contig in own[h]:
                    n_self += 1
                    continue
                raw[(h, r.contig, t != "not an MGE by geNomad")].append(
                    (st, en, kind[r.spacer_id], kind[r.spacer_id] == "assembly" or in_clone[(r.spacer_id, h)]))
                if t != "not an MGE by geNomad":
                    mge_type[(h, r.contig)] = t
        cnt = collections.Counter()
        for (h, c, is_mge), v in raw.items():
            n = collections.Counter(loci([x[:3] for x in v if x[3]]))          # the clone
            n_any = collections.Counter(loci([x[:3] for x in v]))            # with the reads of related strains
            tot, tot_any = sum(n.values()), sum(n_any.values())
            link_rows.append(dict(sample=s, host=h, host_taxon=taxon.get(h, ""), target_contig=c,
                                  target=mge_type[(h, c)] if is_mge else "not an MGE by geNomad",
                                  loci_assembly=n["assembly"], loci_read_form=n["variant"], loci_read_only=n["new"],
                                  loci_read_form_any_strain=n_any["variant"], loci_read_only_any_strain=n_any["new"]))
            key = "mge" if is_mge else "other"
            for m in (1, 2):
                cnt[f"{key}_links{m}_assembly"] += n["assembly"] >= m
                cnt[f"{key}_links{m}_with_reads"] += tot >= m
                cnt[f"{key}_links{m}_any_strain"] += tot_any >= m
        sh, n_sh = f"{a.targets}/{s}.shuffled", ""
        if os.path.exists(f"{sh}/done"):
            hs = pd.read_csv(f"{sh}/spacer_contig_hits.tsv", sep="\t", keep_default_na=False)
            n_sh = int((hs.kind != "array").sum())
        mine = [r for r in arr_rows if r["sample"] == s]
        rows.append(dict(sample=s, category=category.get(s, ""), host_genomes=len({r["genome"] for r in mine}), arrays=len(mine),
                         spacers_assembly=sum(r["spacers_assembly"] for r in mine),
                         spacers_read_only=sum(r["spacers_read_only"] for r in mine),
                         spacers_read_only_any_strain=sum(r["spacers_read_only_any_strain"] for r in mine),
                         mge_links_2plus_any_strain=cnt["mge_links2_any_strain"], mge_links_1plus_any_strain=cnt["mge_links1_any_strain"],
                         mge_links_2plus_assembly=cnt["mge_links2_assembly"], mge_links_2plus_with_reads=cnt["mge_links2_with_reads"],
                         mge_links_1plus_assembly=cnt["mge_links1_assembly"], mge_links_1plus_with_reads=cnt["mge_links1_with_reads"],
                         other_links_2plus_assembly=cnt["other_links2_assembly"], other_links_2plus_with_reads=cnt["other_links2_with_reads"],
                         other_links_1plus_assembly=cnt["other_links1_assembly"], other_links_1plus_with_reads=cnt["other_links1_with_reads"],
                         hits_in_arrays_removed=n_array, hits_on_own_genome=n_self, shuffled_control_hits=n_sh))
        print(s, rows[-1], flush=True)
    if a.write_targets:
        return
    pd.DataFrame(rows).to_csv(f"{a.out}/crispr_spacer_linkage_source_data.csv", index=False)
    pd.DataFrame(arr_rows).to_csv(f"{a.out}/crispr_spacer_linkage_arrays.csv", index=False)
    pd.DataFrame(link_rows).to_csv(f"{a.out}/crispr_spacer_linkage_links.csv", index=False)
    d = pd.DataFrame(rows)
    print(d.drop(columns=["category"]).set_index("sample").T.to_string())
    print("sum", d.select_dtypes("number").sum().to_dict())


if __name__ == "__main__":
    main()
