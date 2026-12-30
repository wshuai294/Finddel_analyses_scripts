#!/usr/bin/env python
"""Is a block shared between a CPR genome and a non-CPR contig on a Finddel record? (shuai 2026-11-21)

Adds the InDel status to the tables of bench/cpr_host_screen.py. For every block whose host contig is classified
non-CPR, the VCF of the CPR genome (release complete_indels_2026-11-20, all records, complete or one-sided) is read:
  complete   a DEL / INS / REP / DUP / INV record that overlaps the block and is not a far larger event
             (a record reaching more than 2 kb beyond both block ends is listed under `spanning` instead)
  bnd        a BND (one-sided) record inside the block or within 500 bp of a block end
  spanning   a larger record that contains the block with more than 2 kb on both sides
indel_status of a block: complete_indel > bnd_only > spanning_only > none.
A BND at a block end is not by itself a polymorphism of this genome: with one-genome mapping the reads of ANOTHER
organism's copy map onto the block and leave it at its ends (seen for the F5 cargo unit, where the BND tails map at
99-100 % to other carrier contigs). The table reports the records; it does not decide that.
The same three columns are written for the host contig when it is a complete genome of the release.
All coordinates 1-based closed.

LSR columns (shuai 2026-11-21: "加上一列，是否有LSR"): the block with 2 kb of flank on each side is cut from the CPR
genome and from the host contig, genes are called with pyrodigal -p meta and searched with the Pfam 36 models
Resolvase, Recombinase and Zn_ribbon_recom (hmmsearch --cut_ga). LSR = one gene with Resolvase AND Recombinase (the
rule of the 2026-11-16 screen); a gene with only one of the two is `partial` (a split or truncated gene).
  cpr_lsr / host_lsr   in_block (the gene overlaps the block) > flank_2kb (gene within 2 kb of a block end) >
                       partial_in_block > partial_flank_2kb > none
  cpr_lsr_genes / host_lsr_genes   start-end:strand:aa:domains in the coordinates of the genome / contig
A serine recombinase farther than 2 kb from the block is not seen by this column.
cpr_habitat / host_habitat = the release habitat of the CPR genome's sample and of the host contig's sample.

Output in <run dir>: blocks_noncpr_indel.tsv (one row per non-CPR block),
families_noncpr_indel.tsv (one row per family with a non-CPR block; indel_status = the best status of its blocks).
usage: python bench/cpr_host_screen_indel_status.py <run dir of cpr_host_screen.py>
"""
import collections
import csv
import os
import re
import subprocess
import sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix

PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
FLANK = 2000
LSR_RANK = {"in_block": 4, "flank_2kb": 3, "partial_in_block": 2, "partial_flank_2kb": 1, "none": 0}

REL = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-20"
RANK = {"complete_indel": 3, "bnd_only": 2, "spanning_only": 1, "none": 0}


def load_vcf(path):
    recs = []
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.split("\t")
        info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
        pos = int(f[1])
        recs.append((pos, int(info.get("END", pos)), strip_id_prefix(f[2]), info.get("SVTYPE", ""),
                     info.get("AF", ""), info.get("SUPPORT", "")))
    return recs


def status(recs, s, e):
    comp, bnd, span = [], [], []
    for pos, end, rid, typ, af, sup in recs:
        lab = f"{rid}:{pos}-{end}:AF{af}:n{sup}"
        if typ == "BND":
            if s <= pos <= e or min(abs(pos - s), abs(pos - e)) <= 500:
                bnd.append(lab)
        elif pos < s - 2000 and end > e + 2000:
            span.append(lab)
        elif pos <= e and end >= s:
            comp.append(lab)
    st = "complete_indel" if comp else "bnd_only" if bnd else "spanning_only" if span else "none"
    return st, ";".join(comp), ";".join(bnd), ";".join(span)


def lsr_calls(regions, work):
    """regions: {name: (fasta, contig, block start, block end, contig length)} -> {name: (status, genes)}"""
    os.makedirs(work, exist_ok=True)
    fa, off = f"{work}/regions.fa", {}
    with open(fa, "w") as fh:
        for name, (fasta, ctg, s, e, clen) in regions.items():
            a, b = max(1, s - FLANK), min(clen, e + FLANK)
            seq = subprocess.run(["samtools", "faidx", fasta, f"{ctg}:{a}-{b}"], capture_output=True, text=True,
                                 check=True).stdout.split("\n", 1)[1]
            fh.write(f">{name}\n{seq}")
            off[name] = a
    hmm = f"{work}/lsr.hmm"
    if not os.path.exists(hmm):
        with open(hmm, "w") as fh:
            for m in ("Resolvase", "Recombinase", "Zn_ribbon_recom"):
                fh.write(subprocess.run(["hmmfetch", PFAM, m], capture_output=True, text=True, check=True).stdout)
    subprocess.run(["pyrodigal", "-p", "meta", "-i", fa, "-a", f"{work}/regions.faa", "-f", "gff", "-o",
                    f"{work}/regions.gff"], check=True, capture_output=True)
    subprocess.run(["hmmsearch", "--cut_ga", "--cpu", "8", "--tblout", f"{work}/lsr.tbl", "-o", os.devnull, hmm,
                    f"{work}/regions.faa"], check=True)
    dom = collections.defaultdict(set)
    for line in open(f"{work}/lsr.tbl"):
        if line[0] != "#":
            f = line.split()
            dom[f[0]].add(f[2])
    best = {n: ("none", []) for n in regions}
    for line in open(f"{work}/regions.gff"):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        gid = f[0] + "_" + re.search(r"ID=([^;]+)", f[8]).group(1).split("_")[-1]
        d = dom.get(gid)
        if not d or not (d & {"Resolvase", "Recombinase"}):
            continue
        name = f[0]
        gs, ge = int(f[3]) + off[name] - 1, int(f[4]) + off[name] - 1
        s, e = regions[name][2], regions[name][3]
        full = {"Resolvase", "Recombinase"} <= d
        inside = gs <= e and ge >= s
        st = ("in_block" if inside else "flank_2kb") if full else ("partial_in_block" if inside else "partial_flank_2kb")
        cur, genes = best[name]
        genes.append(f"{gs}-{ge}:{f[6]}:{(ge - gs + 1) // 3}aa:{'+'.join(sorted(d))}")
        best[name] = (st if LSR_RANK[st] > LSR_RANK[cur] else cur, genes)
    return best


def host_fasta_index(run):
    """sample -> list of (fasta, {contig: length}) from assemblies.tsv (a sample may have two assemblies)"""
    idx = collections.defaultdict(list)
    for line in open(run + "/assemblies.tsv"):
        samples, fasta = line.rstrip("\n").split("\t")
        lens = {x.split("\t")[0]: int(x.split("\t")[1]) for x in open(fasta + ".fai")}
        for smp in samples.split(","):
            idx[smp].append((fasta, lens))
    return idx


def main():
    run = sys.argv[1]
    gen = {r["genome_id"]: r for r in csv.DictReader(open(REL + "/genomes.tsv"), delimiter="\t")}
    fam = {r["family"]: r for r in csv.DictReader(open(run + "/families.tsv"), delimiter="\t")}
    habitat = {g["sample"]: g["habitat"] for g in gen.values()}        # sample -> habitat of the release (shuai: "加上一列，生境")
    cache = {}

    def vcf(gid):
        if gid not in cache:
            cache[gid] = load_vcf(REL + "/" + gen[gid]["vcf"])
        return cache[gid]

    rows = [r for r in csv.DictReader(open(run + "/blocks.tsv"), delimiter="\t") if r["host_class"] == "non_cpr"]
    keep = ["family", "cpr_genome", "cpr_sample", "cpr_taxonomy", "cpr_start", "cpr_end", "host_contig", "host_sample",
            "host_start", "host_end", "block_len", "identity", "host_contig_len", "reliable", "host_gtdb",
            "host_release_genome_id", "same_sample"]
    hidx = host_fasta_index(run)
    regions = {}
    for n, r in enumerate(rows):
        g = gen[r["cpr_genome"]]
        regions[f"c{n}"] = (g["genome_fasta"], g["contig"], int(r["cpr_start"]), int(r["cpr_end"]), int(g["genome_length"]))
        for fasta, lens in hidx[r["host_sample"]]:
            if r["host_contig"] in lens:
                regions[f"h{n}"] = (fasta, r["host_contig"], int(r["host_start"]), int(r["host_end"]), lens[r["host_contig"]])
                break
    lsr = lsr_calls(regions, run + "/work/lsr_status")
    out = csv.writer(open(run + "/blocks_noncpr_indel.tsv", "w"), delimiter="\t", lineterminator="\n")
    out.writerow(keep + ["host_block_at_contig_end", "cpr_indel_status", "cpr_complete_records", "cpr_bnd_records",
                         "cpr_spanning_records", "host_indel_status", "host_complete_records", "host_bnd_records",
                         "host_spanning_records", "cpr_lsr", "cpr_lsr_genes", "host_lsr", "host_lsr_genes", "cpr_habitat",
                         "host_habitat"])
    agg = collections.OrderedDict()
    for n, r in enumerate(rows):
        cl = lsr[f"c{n}"]
        hl = lsr.get(f"h{n}", ("no_sequence", []))
        st = status(vcf(r["cpr_genome"]), int(r["cpr_start"]), int(r["cpr_end"]))
        hg = r["host_release_genome_id"]
        hst = status(vcf(hg), int(r["host_start"]), int(r["host_end"])) if hg in gen else ("not_a_release_genome", "", "", "")
        hlen, hs, he = int(r["host_contig_len"]), int(r["host_start"]), int(r["host_end"])
        at_end = "yes" if (hs <= 1500 or he >= hlen - 1500) else "no"
        out.writerow([r[k] for k in keep] + [at_end, *st, *hst, cl[0], ";".join(cl[1]), hl[0], ";".join(hl[1]),
                      habitat.get(r["cpr_sample"], "NA"), habitat.get(r["host_sample"], "NA")])
        a = agg.setdefault(r["family"], dict(n=0, maxlen=0, maxid=0.0, cpr=set(), host=set(), ends=0, st="none",
                                             recs=set(), bnd=set(), hst=set(), hrecs=set(), clsr="none", hlsr="none", chab=set(), hhab=set()))
        a["chab"].add(habitat.get(r["cpr_sample"], "NA"))
        a["hhab"].add(habitat.get(r["host_sample"], "NA"))
        if LSR_RANK.get(cl[0], 0) > LSR_RANK[a["clsr"]]:
            a["clsr"] = cl[0]
        if LSR_RANK.get(hl[0], 0) > LSR_RANK[a["hlsr"]]:
            a["hlsr"] = hl[0]
        a["n"] += 1
        a["maxlen"] = max(a["maxlen"], int(r["block_len"]))
        a["maxid"] = max(a["maxid"], float(r["identity"]))
        a["cpr"].add(r["cpr_genome"])
        a["host"].add(";".join(x for x in r["host_gtdb"].split(";") if x[:3] in ("p__", "c__", "g__") and len(x) > 3))
        a["ends"] += at_end == "yes"
        if RANK[st[0]] > RANK[a["st"]]:
            a["st"] = st[0]
        a["recs"].update(f"{r['cpr_genome']}|{x}" for x in st[1].split(";") if x)
        a["bnd"].update(f"{r['cpr_genome']}|{x}" for x in st[2].split(";") if x)
        a["hst"].add(hst[0])
        a["hrecs"].update(f"{hg}|{x}" for x in hst[1].split(";") if x)
    fo = csv.writer(open(run + "/families_noncpr_indel.tsv", "w"), delimiter="\t", lineterminator="\n")
    fo.writerow(["family", "n_noncpr_blocks", "n_blocks_family", "max_len", "max_identity", "cpr_genomes",
                 "host_lineages", "noncpr_blocks_at_contig_end", "rrna", "known_family", "cpr_indel_status",
                 "cpr_complete_records", "cpr_bnd_records", "host_indel_status", "host_complete_records", "cpr_lsr",
                 "host_lsr", "cpr_habitat", "host_habitat"])
    count = collections.Counter()
    for k, a in agg.items():
        f = fam[k]
        hs = "complete_indel" if "complete_indel" in a["hst"] else "bnd_only" if "bnd_only" in a["hst"] else \
            "spanning_only" if "spanning_only" in a["hst"] else "none" if "none" in a["hst"] else "not_a_release_genome"
        fo.writerow([k, a["n"], f["n_blocks"], a["maxlen"], round(a["maxid"], 4), ";".join(sorted(a["cpr"])),
                     " | ".join(sorted(a["host"])), a["ends"], f.get("rrna", ""), f.get("known_family", ""), a["st"],
                     ";".join(sorted(a["recs"])), ";".join(sorted(a["bnd"])), hs, ";".join(sorted(a["hrecs"])),
                     a["clsr"], a["hlsr"], " | ".join(sorted(a["chab"])), " | ".join(sorted(a["hhab"]))])
        count[a["st"]] += 1
    print(f"{len(rows)} non-CPR blocks, {len(agg)} families; CPR-side status of the families: {dict(count)}")


if __name__ == "__main__":
    main()
