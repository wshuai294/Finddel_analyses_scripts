"""The InDels of the run2-environment / rice batch run as extra elements of the recombinase tree (shuai 2026-11-10:
"对于检测到的所有有serine recombinase的indel，和CPR的一起，建树").

Elements = the complete INS / DEL / REP records of batch run 2026-11-09_f87bb97 (categories mock, mouse, sugarcane,
ocean, cow, rice, soil): not LOWER_BOUND, sequence in the VCF (DEL = the reference interval, INS / REP = the inserted
sequence; finddel.annotate.load_sv_sequences), size >= 5 kb like the CPR / DPANN / human set of
bench/indel_recombinase_tree.py, size < 100 kb for every type (shuai 2026-11-10: annotate only < 100 kb). Which
elements carry a serine recombinase is decided by the tree script itself (its edge-gene rule), not here.

The six Saccharibacteria circles of the rice category are left out: the same genomes are in the tree already as the
curated `jack_rice` set (the curated genome x 30 RES samples, bench/cpr_serine_tree_rice_elements.py), and the
hifiasm circles would give a second tip of the same gene. The jack_rice rows are copied in (the tree script takes one
--extra-elements file).

category column: CPR / DPANN when the host phylum is (bench/batch_select_genomes.py CPR_PHYLA / DPANN_PHYLA), else
the habitat; habitat column = the batch category.

Writes <out>/extra_elements.tsv + .fna.
usage: python bench/batch_env_recomb_elements.py <out dir> [jack_rice extra_elements.tsv]
"""
import csv, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from finddel.annotate import load_sv_sequences          # noqa: E402
from batch_select_genomes import CPR_PHYLA, DPANN_PHYLA   # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

B = "/groups/banfield/projects/multienv/findel/batch"
RUN = f"{B}/runs/2026-11-09_f87bb97"
CATS = ("mock", "mouse", "sugarcane", "ocean", "cow", "rice", "soil")
JACK = f"{B}/runs/2026-11-05_a2a5675/indel5k_recombinase_tree_rice/extra_elements.tsv"
MINLEN, MAXLEN = 5000, 100000


def read_fasta(fn):
    d, n = {}, None
    for l in open(fn):
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def main(out, jack=JACK):
    os.makedirs(out, exist_ok=True)
    rows, seqs, n = [], {}, 0
    skipped = {"no_vcf": 0, "lower_bound": 0, "ge_100kb": 0, "sacchari_in_jack_rice": 0}
    for cat in CATS:
        for m in csv.DictReader(open(f"{B}/{cat}/manifest.tsv"), delimiter="\t"):
            g = m["genome_id"]
            phylum = m["phylum"]
            if cat == "rice" and phylum in CPR_PHYLA:
                skipped["sacchari_in_jack_rice"] += 1
                continue
            vcf = find_vcf(f"{RUN}/{cat}/{g}/{g}")
            if not os.path.exists(vcf):
                skipped["no_vcf"] += 1
                continue
            ref = next(csv.DictReader(open(f"{RUN}/{cat}/{g}/run.tsv"), delimiter="\t"))["ref_fa"]
            catg = "CPR" if phylum in CPR_PHYLA else "DPANN" if phylum in DPANN_PHYLA else cat
            for s in load_sv_sequences(vcf, ref, min_len=MINLEN):
                if s.svtype not in ("INS", "DEL", "REP"):
                    continue
                if "LOWER_BOUND" in s.filt:
                    skipped["lower_bound"] += 1
                    continue
                if len(s.seq) >= MAXLEN:
                    skipped["ge_100kb"] += 1
                    continue
                n += 1
                el = f"X{n:05d}"
                seqs[el] = s.seq
                pos = s.pos
                end = s.pos if s.svtype == "INS" else s.end
                rows.append(dict(element=el, set=cat, category=catg, genome_id=g, sample=m["sample"],
                                 lineage=m["classification"], sv_id=s.sv_id, svtype=s.svtype, contig=s.contig,
                                 pos=pos, end=end, size=len(s.seq), af=s.info.get("AF", ""),
                                 support=s.info.get("SUPPORT", ""), filter=s.filt, sv_class="", cluster=el,
                                 cluster_size=1, genome_fa=ref, habitat=cat))
    if jack:
        js = list(csv.DictReader(open(jack), delimiter="\t"))
        jseq = read_fasta(os.path.splitext(jack)[0] + ".fna")
        for r in js:
            r["category"] = "CPR"
            seqs[r["element"]] = jseq[r["element"]]
        rows += js
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(f"{out}/extra_elements.tsv", "w") as fo:
        w = csv.DictWriter(fo, cols, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)
    with open(f"{out}/extra_elements.fna", "w") as fo:
        for k, v in seqs.items():
            fo.write(f">{k}\n{v}\n")
    from collections import Counter
    print(n, "batch-env elements >= 5 kb,", len(rows) - n, "jack_rice rows; skipped", skipped)
    print(dict(Counter((r["habitat"], r["category"]) for r in rows)))


if __name__ == "__main__":
    main(*sys.argv[1:])
