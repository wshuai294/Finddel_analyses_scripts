"""The curated Saccharibacteria InDels as extra elements of the recombinase tree (shuai 2026-11-10: "把 sacchari 的
indel 也放进去。作为 jack_rice habitat").

Source: the CPR element catalogue (cpr_elements/2026-11-09/catalogue.tsv, sources curated_xs / curated_ms1 = the 6
curated Saccharibacteria genomes x 30 RES rice-rhizosphere metagenomes) and its record sequences (all_records.fna).
One element per (catalogue element_id, host genome): 30 samples carrying the same element in the same genome are ONE
observation, not 30 tips. The record kept = PASS before any other filter, then the highest support, then the cross-
sample arm (curated_xs) before the min-support-1 arm. Sequence = the catalogue's primary sequence (the longer side of a
REP), >= 5 kb like the batch set.

Writes <out>/extra_elements.tsv (the columns bench/indel_recombinase_tree.py reads from the satellite screen's
elements.tsv, plus genome_fa and habitat) and <out>/extra_elements.fna.

usage: python bench/cpr_serine_tree_rice_elements.py <out dir>
"""
import collections, csv, sys
import pysam

F = "/groups/banfield/projects/multienv/findel"
CAT = f"{F}/cpr_elements/2026-11-09"
MINLEN = 5000
LINEAGE = "d__Bacteria;p__Patescibacteriota;c__Saccharimonadia;o__;f__;g__;s__"


def main(out):
    gen = {r["genome_id"]: r for r in csv.DictReader(open(f"{F}/curated_cpr/genomes.tsv"), delimiter="\t")}
    recs = [r for r in csv.DictReader(open(f"{CAT}/catalogue.tsv"), delimiter="\t")
            if r["source"].startswith("curated") and int(r["seq_len"]) >= MINLEN and r["no_sequence"] == "0"]
    grp = collections.defaultdict(list)
    for r in recs:
        grp[(r["element_id"], r["genome_id"])].append(r)
    fna = pysam.FastaFile(f"{CAT}/all_records.fna")
    names = set(fna.references)
    fas = {g: pysam.FastaFile(v["fasta"]) for g, v in gen.items()}
    rows, n = [], 0
    with open(f"{out}/extra_elements.fna", "w") as fo:
        for (eid, g), rs in sorted(grp.items()):
            rs.sort(key=lambda r: (r["filter"] != "PASS", -int(r["support"] or 0), r["source"] != "curated_xs",
                                   r["sample"]))
            r = rs[0]
            base = f"{r['source']}|{g}|{r['sample']}|{r['id']}"
            name = base if base in names else f"{base}|{r['rep_longer']}"
            seq = fna.fetch(name)
            pos, end = int(r["pos"]), int(r["end"])
            if r["type"] == "DEL":     # the tree script asserts genome[pos:end] == the element for a deletion
                assert fas[g].fetch(fas[g].references[0], pos, end).upper() == seq.upper(), (name, "DEL != genome")
            n += 1
            el = f"R{n:05d}"
            fo.write(f">{el}\n{seq}\n")
            rows.append(dict(element=el, set="jack_rice", genome_id=g, sample=r["sample"], lineage=LINEAGE,
                             sv_id=r["id"], svtype=r["type"], contig=r["contig"], pos=pos, end=end, size=len(seq),
                             af=r["af"], support=r["support"], filter=r["filter"], sv_class=r["sv_class"],
                             cluster=eid, cluster_size=len(rs), genome_fa=gen[g]["fasta"], habitat="jack_rice",
                             catalogue_record=name, n_records=len(rs),
                             n_samples=len({x["sample"] for x in rs}), curated_element=r["curated_element"],
                             integration_site=r["integration_site"]))
    with open(f"{out}/extra_elements.tsv", "w") as fo:
        w = csv.DictWriter(fo, list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
    print(len(recs), "curated records >= 5 kb ->", len(rows), "elements (element_id x genome),",
          len({r["cluster"] for r in rows}), "catalogue elements;",
          dict(collections.Counter(r["genome_id"] for r in rows)))


if __name__ == "__main__":
    main(sys.argv[1])
