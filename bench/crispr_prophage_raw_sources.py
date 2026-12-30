#!/usr/bin/env python
"""Where does a new spacer without a target come from? A search of the sample's raw reads.

bench/crispr_prophage_reads.py matches every spacer (<= 2 edits) against assembled sequence only: the polymorphic records
of the genome, the genome itself and the circular phage genomes of the sample. A spacer taken from an element too rare to
be assembled finds nothing there. This script takes the new spacers (label n<k>, leader side) that have no target and
scans ALL reads of the sample (the whole-metagenome fastq) for their exact sequence, either strand:

  array read        a repeat of one of the genome's arrays lies beside the spacer or inside it (a "spacer" that is a
                    misread piece of repeat): the spacer itself, in an array
  protospacer read  no repeat beside it: the sequence the spacer was taken from. The read is aligned (minimap2 map-hifi)
                    to the same subjects (records, genome, sample phages); the alignment that covers the protospacer names
                    the element it is a relative of, with the alignment identity and the edit distance of the spacer to
                    that element (> 2 by construction, or the spacer would have matched). Reads no subject covers (up
                    to --place-cap per spacer) are then aligned to the whole sample assembly: a contig that is neither a
                    record of the genome nor one of the sample's circular phage genomes (a phage assembled in linear
                    pieces, a plasmid, another genome)

Per genome, into --reads-dir/<genome>/:
  raw_sources.tsv       one row per new spacer without a target: array reads, protospacer reads, the element most
                        protospacer reads are placed on (P = polymorphic viral record, E = other polymorphic record,
                        G = the genome, F = phage genome of the sample), its identity, the 10 nt flanks (PAM); for
                        the others the contig of the sample assembly most of the tested reads lie on (name, length,
                        reads of those tested, identity)
  raw_source_reads.tsv  one row per protospacer read

Usage: python bench/crispr_prophage_raw_sources.py --screen DIR --reads-dir DIR/reads --genomes G1 G2 ... [--jobs 6]
One pass over each sample's fastq (several GB, minutes); samples run side by side.
"""
import argparse
import collections
import concurrent.futures
import os
import shlex
import shutil
import subprocess
import sys

import edlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from crispr_prophage_screen import BATCH, rc, read_fasta, tsv_rows, write_tsv  # noqa: E402


def untargeted_new_spacers(gdir):
    """{(array, label): [sequence variants]} of the leader-side new spacers no variant of which has a target, and the
    oriented arrays."""
    ori = {o["array"]: o for o in tsv_rows(f"{gdir}/arrays_oriented.tsv")}
    by = collections.defaultdict(lambda: dict(seqs=[], targets=set()))
    for r in tsv_rows(f"{gdir}/spacer_labels.tsv"):
        o = ori.get(r["array"])
        if not o or r["side"] != o["leader"] or not r["label"].startswith("n"):
            continue
        d = by[(r["array"], r["label"])]
        if len(r["seq"]) >= 24:
            d["seqs"].append(r["seq"])
        d["targets"].update(t for t in r["targets"].split(";") if t)
    return {k: v["seqs"] for k, v in by.items() if not v["targets"] and v["seqs"]}, ori


def scan(fastq, patterns, prefix, reuse=False):
    """Reads of a fastq(.gz) that hold one of the patterns exactly: [(name, sequence)]. reuse = read the .hits file of
    an earlier pass when its pattern file is the same."""
    text = "\n".join(sorted(patterns)) + "\n"
    same = reuse and os.path.exists(prefix + ".hits") and os.path.exists(prefix + ".patterns") and \
        open(prefix + ".patterns").read() == text
    if not same:
        with open(prefix + ".patterns", "w") as fh:
            fh.write(text)
        cat = "pigz -dc -p 2" if shutil.which("pigz") else "zcat"
        cmd = (f"{cat} {shlex.quote(fastq)} | grep -B1 -F -f {shlex.quote(prefix + '.patterns')} | grep -v '^--$' "
               f"> {shlex.quote(prefix + '.hits')}")
        subprocess.run(["bash", "-c", cmd], check=False)      # grep exits 1 when nothing matches
    lines = [x.rstrip("\n") for x in open(prefix + ".hits")]
    out = []
    for head, seq in zip(lines[0::2], lines[1::2]):
        if head.startswith("@") and set(seq) <= set("ACGTN"):      # a header and its sequence line, not a quality line
            out.append((head[1:].split()[0], seq))
    return out


def has_repeat(window, repeats):
    """A copy (<= 20 % edits) of one of the repeats, either strand, in the window."""
    for repeat in repeats:
        k = max(2, len(repeat) // 5)
        if any(edlib.align(q, window, mode="HW", task="distance", k=k)["editDistance"] >= 0 for q in (repeat, rc(repeat))):
            return True
    return False


def place(reads_fa, subjects_fa, threads):
    """PAF rows of the reads on the subjects: {read: [(qstart, qend, subject, matches, alignment length, subject
    length)]}."""
    out = collections.defaultdict(list)
    p = subprocess.run(["minimap2", "-cx", "map-hifi", "-t", str(threads), subjects_fa, reads_fa], capture_output=True,
                       text=True)
    for line in p.stdout.splitlines():
        f = line.split("\t")
        out[f[0]].append((int(f[2]), int(f[3]), f[5], int(f[9]), int(f[10]), int(f[6])))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--screen", required=True, help="output folder of crispr_prophage_screen.py")
    ap.add_argument("--reads-dir", required=True, help="output folder of crispr_prophage_reads.py")
    ap.add_argument("--genomes", nargs="+", required=True)
    ap.add_argument("--fastq", nargs="*", default=[], help="sample=path overrides of the raw reads")
    ap.add_argument("--assembly", nargs="*", default=[], help="sample=path overrides of the sample assembly (default: "
                    "ref_fa of the batch manifest)")
    ap.add_argument("--place-cap", type=int, default=50, help="reads per spacer aligned to the sample assembly")
    ap.add_argument("--reuse-scan", action="store_true", help="reuse raw_scan/<sample>.hits of an earlier pass")
    ap.add_argument("--jobs", type=int, default=6, help="samples scanned side by side")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    over = dict(x.split("=", 1) for x in a.fastq)
    asm = dict(x.split("=", 1) for x in a.assembly)
    ginfo = {g["genome"]: g for g in tsv_rows(f"{a.screen}/genomes.tsv") if g["genome"] in a.genomes}
    tinfo = {(t["genome"], t["record"]): t for t in tsv_rows(f"{a.screen}/targets.tsv") if t["genome"] in a.genomes}

    wanted, oriented, by_sample = {}, {}, collections.defaultdict(set)
    for g in a.genomes:
        wanted[g], oriented[g] = untargeted_new_spacers(f"{a.reads_dir}/{g}")
        sample = ginfo[g]["sample"]
        if sample not in asm:
            for m in tsv_rows(f"{BATCH}/{ginfo[g]['category']}/manifest.tsv"):
                if m["genome_id"] == g:
                    asm[sample] = m["ref_fa"]
        fq = over.get(sample) or f"{BATCH}/{ginfo[g]['category']}/reads/{sample}.fq.gz"
        for seqs in wanted[g].values():
            for s in seqs:
                by_sample[(sample, fq)].update((s, rc(s)))
        print(f"{g}: {len(wanted[g])} new spacers without a target, reads {fq}", flush=True)

    os.makedirs(f"{a.reads_dir}/raw_scan", exist_ok=True)
    found = {}
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
        futs = {ex.submit(scan, fq, pats, f"{a.reads_dir}/raw_scan/{sample}", a.reuse_scan): sample
                for (sample, fq), pats in by_sample.items() if pats}
        for f in concurrent.futures.as_completed(futs):
            found[futs[f]] = f.result()
            print(f"  {futs[f]}: {len(found[futs[f]])} reads hold one of the spacers", flush=True)

    for g in a.genomes:
        gdir = f"{a.reads_dir}/{g}"
        reads = found.get(ginfo[g]["sample"], [])
        subj = read_fasta(f"{gdir}/subjects.fa")
        rows, read_rows, fa = [], [], []
        per = {}
        for (array, label), seqs in wanted[g].items():
            repeats = sorted({o["repeat"] for o in oriented[g].values()})
            n_array, protos = 0, []
            for name, seq in reads:
                hit = None
                for s in seqs:                           # the read in the orientation of the spacer as labelled
                    for strand, q in (("+", seq), ("-", rc(seq))):
                        i = q.find(s)
                        if i >= 0:
                            hit = (s, strand, q, i)
                            break
                    if hit:
                        break
                if not hit:
                    continue
                s, strand, q, i = hit
                w = max(map(len, repeats)) + 12
                if has_repeat(q[max(0, i - w):i + len(s) + w], repeats):
                    n_array += 1
                    continue
                rid = f"{name}|{array.split('|')[1]}|{label}"
                protos.append(dict(read=name, rid=rid, spacer=s, strand=strand, pos=i + 1, read_len=len(q),
                                   flank5=q[max(0, i - 10):i], flank3=q[i + len(s):i + len(s) + 10]))
                fa.append((rid, q))
            per[(array, label)] = (n_array, protos)
        placed = {}
        if fa:
            with open(f"{gdir}/raw_source_reads.fa", "w") as fh:
                for rid, q in fa:
                    fh.write(f">{rid}\n{q}\n")
            placed = place(f"{gdir}/raw_source_reads.fa", f"{gdir}/subjects.fa", a.threads)
        for (array, label), (n_array, protos) in sorted(per.items()):
            on = collections.Counter()
            for p in protos:
                lo, hi = p["pos"] - 1, p["pos"] - 1 + len(p["spacer"])
                cover = [x for x in placed.get(p["rid"], []) if x[0] <= lo and x[1] >= hi]
                tag, ident, edits = "", "", ""
                if cover:
                    qs, qe, subject, m, n, _ = max(cover, key=lambda x: x[3])
                    kind, _, rest = subject.partition("|")
                    if kind == "R":
                        rec = rest.split("|")[-1]
                        t = tinfo.get((g, rec), {})
                        tag = ("P" if t.get("viral") and int(t.get("seq_len", 0)) >= 5000 else "E") + ":" + rec
                    else:
                        tag = "G" if kind == "G" else "F:" + rest
                    ident = round(m / n, 4)
                    edits = min(edlib.align(x, subj[subject], mode="HW", task="distance")["editDistance"]
                                for x in (p["spacer"], rc(p["spacer"])))
                    on[tag] += 1
                read_rows.append(dict(genome=g, array=array, label=label, read=p["read"], rid=p["rid"], lo=lo, hi=hi,
                                      spacer=p["spacer"],
                                      read_strand=p["strand"], pos=p["pos"], read_len=p["read_len"], flank5=p["flank5"],
                                      flank3=p["flank3"], placed_on=tag, alignment_identity=ident,
                                      spacer_edits_to_element=edits))
            best = on.most_common(1)[0][0] if on else ""
            mine = [r for r in read_rows if r["array"] == array and r["label"] == label and r["placed_on"] == best and best]
            ids = sorted(float(r["alignment_identity"]) for r in mine)
            first = protos[0] if protos else {}
            rows.append(dict(genome=g, array=array, label=label, spacer=wanted[g][(array, label)][0], array_reads=n_array,
                             protospacer_reads=len(protos), placed_on=best, placed_reads=on[best] if best else 0,
                             alignment_identity_median=ids[len(ids) // 2] if ids else "",
                             spacer_edits_to_element=min((int(r["spacer_edits_to_element"]) for r in mine), default=""),
                             flank5=first.get("flank5", ""), flank3=first.get("flank3", "")))
        # the reads no subject covers, on the whole sample assembly
        seq_of = dict(fa)
        todo, per_label = [], collections.Counter()
        for r in read_rows:
            if not r["placed_on"] and per_label[(r["array"], r["label"])] < a.place_cap:
                per_label[(r["array"], r["label"])] += 1
                todo.append(r)
        ref = asm.get(ginfo[g]["sample"], "")
        if todo and os.path.exists(ref):
            with open(f"{gdir}/raw_source_unplaced.fa", "w") as fh:
                for r in todo:
                    fh.write(f">{r['rid']}\n{seq_of[r['rid']]}\n")
            on_asm = place(f"{gdir}/raw_source_unplaced.fa", ref, a.threads)
            for r in todo:
                cover = [x for x in on_asm.get(r["rid"], []) if x[0] <= r["lo"] and x[1] >= r["hi"]]
                r["assembly_tested"] = 1
                if cover:
                    qs, qe, contig, m, n, clen = max(cover, key=lambda x: x[3])
                    r.update(assembly_contig=contig, assembly_contig_len=clen, assembly_identity=round(m / n, 4))
        for row in rows:
            mine = [r for r in read_rows if r["array"] == row["array"] and r["label"] == row["label"]
                    and r.get("assembly_tested")]
            cont = collections.Counter(r["assembly_contig"] for r in mine if r.get("assembly_contig"))
            row["assembly_tested_reads"] = len(mine)
            if cont:
                top, k = cont.most_common(1)[0]
                ids = sorted(float(r["assembly_identity"]) for r in mine if r.get("assembly_contig") == top)
                row.update(assembly_contig=top, assembly_contig_reads=k, assembly_identity_median=ids[len(ids) // 2],
                           assembly_contig_len=next(r["assembly_contig_len"] for r in mine if r.get("assembly_contig") == top))
        write_tsv(f"{gdir}/raw_sources.tsv", rows, ["genome", "array", "label", "spacer", "array_reads",
                                                    "protospacer_reads", "placed_on", "placed_reads",
                                                    "alignment_identity_median", "spacer_edits_to_element", "flank5",
                                                    "flank3", "assembly_tested_reads", "assembly_contig",
                                                    "assembly_contig_len", "assembly_contig_reads",
                                                    "assembly_identity_median"])
        write_tsv(f"{gdir}/raw_source_reads.tsv", read_rows, ["genome", "array", "label", "read", "spacer", "read_strand",
                                                              "pos", "read_len", "flank5", "flank3", "placed_on",
                                                              "alignment_identity", "spacer_edits_to_element",
                                                              "assembly_contig", "assembly_contig_len",
                                                              "assembly_identity"])
        k = sum(1 for r in rows if r["protospacer_reads"])
        kp = sum(1 for r in rows if r["placed_on"].startswith("P:"))
        kc = sum(1 for r in rows if r.get("assembly_contig"))
        print(f"{g}: {len(rows)} new spacers without a target; {k} have a protospacer in the raw reads: {kp} on a relative "
              f"of a polymorphic viral record, {kc} on another contig of the sample assembly", flush=True)


if __name__ == "__main__":
    import csv
    csv.field_size_limit(1 << 30)
    main()
