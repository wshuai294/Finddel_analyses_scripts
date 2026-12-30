#!/usr/bin/env python
"""Prepare a folder for checking Finddel calls by eye (Geneious): per contig the FASTA, the VCF and the evidence BAM;
per VCF record a REF window, an ALT window (the reference with the call applied), the reads (site reads from the
BAM, reads named in the VCF/table, and reads newly recruited from the whole-read pool by the ALT sequence) and
those reads mapped to both windows, plus a summary with an automatic junction pre-check.

The idea (shuai, 2026-09-17): a call is checked on the ALTERNATIVE sequence. If it is right, reads that cross a
junction align through it without soft clips and without a stripe of mismatches, and the inside of an insert is
covered at about AF x depth; on the reference the same reads can only show clips.

Standalone: uses finddel as a library (ReadPool, PARTIAL parsing), adds nothing to the pipeline.

usage: python bench/prepare_review.py finddel.vcf --ref assembly.fa --bam evidence.bam -o review_dir
         [--reuse-pool POOL_DIR] [--ins-fasta F ...] [--table refined.tsv] [--window 10000] [--ids ID,ID]
         [--threads 8]
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from collections import OrderedDict

import mappy
import pysam

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from finddel.extend import revcomp, recruit_matching    # noqa: E402
from finddel.vcf_out import _seqs_from_fasta            # noqa: E402

README = """# Review folder (Finddel)

contig/<contig>.fa, .vcf, .bam : whole contig, its records and the evidence BAM (primary alignments only, header
                                  reduced to this contig; original clips visible).
sites/<ID>_<type>_<pos>/        : one folder per VCF record
   ref.fa       reference window [POS - W, END + W]            (sequence name <ID>_ref)
   alt.fa       the same window with the call applied          (<ID>_alt, one record per allele / tail)
   features.gff3  breakpoints on ref, insert / junction / inverted interval on alt
   reads.fa     site reads (BAM), reads named in the VCF, and 'recruit|...' reads: the ones finddel extend recruited
                (<extend out>.recruited.fa, --recruited) or, without that file, pulled from the whole pool by the ALT
   reads.tsv    read -> source (bam / vcf / recruit)
   ref.bam, alt.bam  reads.fa mapped to ref.fa / alt.fa (minimap2 map-hifi; primary alignments only, soft clips kept)
summary.tsv   one line per record with the automatic pre-check.

How to check an insertion in Geneious
1. Import alt.fa, then alt.bam (choose <ID>_alt as the reference), then features.gff3.
2. Right when: reads run through BOTH junction annotations without trimmed (soft-clipped) ends; coverage inside the
   insert is continuous and about AF x local depth; no vertical stripe of disagreements at one position; the reads
   clipped at POS in ref.bam are the ones aligning through in alt.bam. Turn on 'Highlight disagreements' and show
   trimmed ends.
3. Wrong / partial when: reads stop with clips at one junction (the sequence beyond it is not what the carriers
   have); a block inside the insert has no coverage (two tails joined wrongly); two read populations disagree from one
   position on (a second allele - look at the other ALLELE record or the other alt record).
4. ref.bam on ref.fa shows the original evidence: soft-clipped reads at POS (INS / BND), reads with a gap (DEL), and
   the reference-like reads (AF).
5. BND and LOWER_BOUND records carry one-sided haplotypes (flank + known tail): only the known part is testable.
6. summary.tsv: alt_clean_left/right >= 2, alt_clipped 0 (carrier reads still clipped on ALT) and alt_mismatch_cols 0
   is a clean call; alt_refclipped counts reference-allele reads clipped on ALT, which is expected at AF < 1.
"""


def parse_vcf(path):
    recs = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = OrderedDict()
        for kv in f[7].split(";"):
            if "=" in kv:
                k, v = kv.split("=", 1); info[k] = v
            elif kv:
                info[kv] = True
        recs.append(dict(contig=f[0], pos=int(f[1]), id=f[2], ref=f[3], alts=f[4].split(","), filt=f[6], info=info))
    return recs


def _partials_for(partial, contig, pos, tol=1000):
    r, l = [], []
    for s, side, allele, seq in partial.get(contig, []):
        if abs(s - pos) <= tol:
            (r if side == "R" else l).append(seq)
    return r, l


def build_alt(rec, window_seq, lo, partial):
    """-> (list of (name, sequence, features)), where features are (start, end, label) 1-based on that sequence.
    lo = 1-based reference position of window_seq[0]. Returns partial=True when only one-sided haplotypes exist."""
    vt = rec["info"].get("SVTYPE"); pos = rec["pos"]; end = int(rec["info"].get("END", pos))
    p = pos - lo                      # 0-based index of the POS base in the window
    e = end - lo
    out, is_partial = [], False
    name = rec["id"] + "_alt"
    alts = rec["alts"]
    if vt == "INS" and not alts[0].startswith("<"):
        for k, a in enumerate(alts):
            ins = a[1:]
            seq = window_seq[:p + 1] + ins + window_seq[p + 1:]
            nm = name if len(alts) == 1 else f"{name}{k + 1}"
            out.append((nm, seq, [(p + 2, p + 1 + len(ins), f"insert {len(ins)} bp"), (p + 1, p + 2, "left junction"),
                                  (p + 1 + len(ins), p + 2 + len(ins), "right junction")]))
    elif vt == "DEL":
        seq = window_seq[:p + 1] + window_seq[e + 1:]
        out.append((name, seq, [(p + 1, p + 2, f"deletion junction ({end - pos} bp removed)")]))
    elif vt == "REP" and not alts[0].startswith("<"):
        ins = alts[0][1:]
        seq = window_seq[:p + 1] + ins + window_seq[e + 1:]
        out.append((name, seq, [(p + 2, p + 1 + len(ins), f"replacement insert {len(ins)} bp (replaces {end - pos} bp)"),
                                (p + 1, p + 2, "left junction"), (p + 1 + len(ins), p + 2 + len(ins), "right junction")]))
    elif vt == "DUP":
        unit = window_seq[p + 1:e + 1]
        seq = window_seq[:e + 1] + unit + window_seq[e + 1:]
        out.append((name, seq, [(e + 2, e + 1 + len(unit), f"extra copy {len(unit)} bp"), (e + 1, e + 2, "left junction"),
                                (e + 1 + len(unit), e + 2 + len(unit), "right junction")]))
    elif vt == "INV":
        seq = window_seq[:p + 1] + revcomp(window_seq[p + 1:e + 1]) + window_seq[e + 1:]
        out.append((name, seq, [(p + 2, e + 1, f"inverted {end - pos} bp"), (p + 1, p + 2, "left junction"), (e + 1, e + 2, "right junction")]))
    elif vt == "BND":
        side = rec["info"].get("ONE_SIDED", "R")
        for k, a in enumerate(alts):
            tail = a.strip(".")
            tail = tail[1:] if side == "R" else tail[:-1]          # drop the anchor base
            if not tail:
                continue
            nm = name if len(alts) == 1 else f"{name}{k + 1}"
            if side == "R":
                seq = window_seq[:p + 1] + tail
                out.append((nm, seq, [(p + 1, p + 2, "junction"), (p + 2, p + 1 + len(tail), f"known tail {len(tail)} bp (R)")]))
            else:
                seq = tail + window_seq[p:]
                out.append((nm, seq, [(len(tail), len(tail) + 1, "junction"), (1, len(tail), f"known tail {len(tail)} bp (L)")]))
        is_partial = True
    if not out:
        # symbolic <INS> / <REP> (LOWER_BOUND): one-sided haplotypes from the PARTIAL tails
        pr, pl = _partials_for(partial, rec["contig"], pos if vt == "INS" else pos + 1)
        right_from = p + 1 if vt == "INS" else e + 1
        for k, t in enumerate(pr):
            out.append((f"{name}R{k + 1}", window_seq[:p + 1] + t, [(p + 1, p + 2, "junction"), (p + 2, p + 1 + len(t), f"known tail {len(t)} bp (R)")]))
        for k, t in enumerate(pl):
            out.append((f"{name}L{k + 1}", t + window_seq[right_from:], [(len(t), len(t) + 1, "junction"), (1, len(t), f"known tail {len(t)} bp (L)")]))
        is_partial = True
    return out, is_partial


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 100):
                fh.write(seq[i:i + 100] + "\n")


def write_gff(path, feats):
    with open(path, "w") as fh:
        fh.write("##gff-version 3\n")
        for seqid, st, en, label in feats:
            fh.write(f"{seqid}\tfinddel\tmisc_feature\t{st}\t{en}\t.\t+\t.\tName={label.replace(';', ',')}\n")


def site_reads_from_bam(bam, contig, lo, hi):
    out = {}
    for a in bam.fetch(contig, max(0, lo - 1), hi):
        if a.is_secondary or a.is_supplementary or a.query_sequence is None:
            continue
        seq = a.query_sequence
        out.setdefault(a.query_name, revcomp(seq) if a.is_reverse else seq)   # original read orientation
    return out


def recruit_reads(pool, alt_records, exclude):
    """Pool reads matching the novel parts of the ALT haplotypes (same rule as finddel extend's recruited.fa)."""
    kept = {}
    for _, seq, feats in alt_records:
        for st, en, lab in feats:
            if "insert" in lab or "tail" in lab or "inverted" in lab or "extra copy" in lab:
                kept.update(recruit_matching(pool, seq[st - 1:en], exclude=set(exclude) | set(kept)))
    return kept


def run(cmd):
    subprocess.run(cmd, shell=True, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def map_reads(reads_fa, target_fa, out_bam, threads):
    # primary alignments only (-F 0x900): Geneious refuses a BAM in which one read name occurs more than once
    # ("tried to associate two different sets of reads with the same reference"); with -Y the primary keeps the
    # whole read in its soft clips, so nothing visible is lost
    run(f"minimap2 -ax map-hifi -Y --secondary=no -t {threads} {target_fa} {reads_fa} 2>/dev/null | samtools view -b -F 0x900 - | "
        f"samtools sort -@ {max(1, threads // 2)} -o {out_bam} - && samtools index {out_bam}")


def contig_bam(src_bam, contig, out_bam, threads):
    """Evidence BAM restricted to one contig, primary alignments only, header reduced to that contig (a header with
    110,988 @SQ lines and secondary / supplementary records made Geneious reject the file)."""
    hdr = subprocess.run(f"samtools view -H {src_bam}", shell=True, check=True, capture_output=True, text=True).stdout.splitlines()
    sq = [l for l in hdr if l.startswith("@SQ") and l.split("\t")[1] == f"SN:{contig}"]
    rest = [l for l in hdr if not l.startswith("@SQ")]
    keep = rest[:1] + sq + rest[1:] if rest and rest[0].startswith("@HD") else sq + rest
    hpath = out_bam + ".header.sam"
    open(hpath, "w").write("\n".join(keep) + "\n")
    # through SAM text, not `samtools reheader`: the records' reference index must be renumbered for the new header
    run(f"{{ cat {hpath}; samtools view -@ {threads} -F 0x900 {src_bam} '{contig}'; }} | samtools view -b -o {out_bam} - && samtools index {out_bam}")
    os.remove(hpath)


def _clips(a, seq_len, edge=5):
    """(left clip, right clip) of an alignment, ignoring clips at the window boundaries: a read running off the end of
    the window is trimmed by the window, not by the sequence."""
    cig = a.cigartuples
    lclip = cig[0][1] if cig[0][0] in (4, 5) else 0
    rclip = cig[-1][1] if cig[-1][0] in (4, 5) else 0
    if a.reference_start <= edge:
        lclip = 0
    if a.reference_end >= seq_len - edge:
        rclip = 0
    return lclip, rclip


def _clipped_at(bam, name, positions, min_clip=50, slack=100):
    """Read names whose primary alignment is soft/hard-clipped (>= min_clip) within `slack` of one of `positions`."""
    out = set()
    L = bam.get_reference_length(name)
    for j in positions:
        for a in bam.fetch(name, max(0, j - slack - 1), j + slack):
            if a.is_secondary or a.is_supplementary:
                continue
            lclip, rclip = _clips(a, L)
            if (rclip >= min_clip and abs(a.reference_end - j) <= slack) or (lclip >= min_clip and abs(a.reference_start + 1 - j) <= slack):
                out.add(a.query_name)
    return out


def precheck(alt_bam, alt_records, ref_bam, ref_name, ref_breakpoints, flank=500, min_clip=50):
    """On the first ALT record: reads spanning each junction +-flank without a clip; carrier reads (clipped at the
    breakpoints on REF) that are STILL clipped somewhere on ALT (the ALT does not fit them: alt_clipped);
    reference-allele reads clipped on ALT (expected at AF < 1: alt_refclipped); mean depth and mismatch columns
    (>= 30 % disagreement, >= 3 reads) inside the novel interval."""
    name, seq, feats = alt_records[0]
    bam = pysam.AlignmentFile(alt_bam)
    junctions = [st for st, en, lab in feats if "junction" in lab]
    novel = [(st, en) for st, en, lab in feats if "insert" in lab or "tail" in lab or "inverted" in lab or "extra copy" in lab]
    carriers = _clipped_at(pysam.AlignmentFile(ref_bam), ref_name, ref_breakpoints, min_clip)
    # a carrier read whose primary alignment on ALT still ends in a clip ANYWHERE (window edges excepted) is a read
    # the ALT does not fully explain: 94_C:894280 DEL carriers align 1 kb past the junction and then leave again
    on_alt = set()
    for a in bam.fetch(name):
        if a.is_secondary or a.is_supplementary:
            continue
        lclip, rclip = _clips(a, len(seq))
        if lclip >= min_clip or rclip >= min_clip:
            on_alt.add(a.query_name)
    clipped, refclipped = len(on_alt & carriers), len(on_alt - carriers)
    clean = []
    for j in junctions:
        n = 0
        for a in bam.fetch(name, max(0, j - flank - 1), j + flank):
            if a.is_secondary or a.is_supplementary:
                continue
            lclip, rclip = _clips(a, len(seq))
            if a.reference_start <= j - flank - 1 and a.reference_end >= j + flank and lclip < min_clip and rclip < min_clip:
                n += 1
        clean.append(n)
    depth, mm = None, 0
    if novel:
        st, en = novel[0]
        st0, en0 = st - 1, min(en, len(seq))
        if en0 > st0:
            cov = bam.count_coverage(name, st0, en0, quality_threshold=0, read_callback=lambda a: not a.is_secondary and not a.is_supplementary)
            tot = [sum(c[i] for c in cov) for i in range(en0 - st0)]
            depth = round(sum(tot) / len(tot), 1)
            for i, t in enumerate(tot):
                if t >= 3 and max(c[i] for c in cov) / t < 0.7:
                    mm += 1
    return clean, clipped, refclipped, depth, mm


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("vcf"); ap.add_argument("--ref", required=True); ap.add_argument("--bam", required=True)
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--reuse-pool", help="pool dir (pool.fa + .mmi) of ALL raw reads: recruits reads by the ALT sequence")
    ap.add_argument("--ins-fasta", action="append", default=[], help="companion FASTAs (ins.fa, extended.fa) for PARTIAL tails")
    ap.add_argument("--table", help="refined / extended TSV: its 'reads' column names up to 50 supporting reads per row")
    ap.add_argument("--recruited", help="<prefix>.tsv/.fa written by `finddel extend` (reads recruited per site): used instead of "
                    "recruiting again; sites without an entry fall back to --reuse-pool when given")
    ap.add_argument("--window", type=int, default=10000); ap.add_argument("--read-flank", type=int, default=2000)
    ap.add_argument("--ids", help="comma-separated VCF IDs to prepare (default all)")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    recs = parse_vcf(a.vcf)
    if a.ids:
        want = set(a.ids.split(",")); recs = [r for r in recs if r["id"] in want]
    fa = pysam.FastaFile(a.ref); clen = dict(zip(fa.references, fa.lengths))
    bam = pysam.AlignmentFile(a.bam)
    _, partial, _ = _seqs_from_fasta(a.ins_fasta)
    table_reads = {}
    if a.table:
        import pandas as pd
        t = pd.read_csv(a.table, sep="\t", dtype=str)
        for _, r in t.iterrows():
            if isinstance(r.get("reads"), str):
                table_reads.setdefault((r.contig, int(r.start)), set()).update(x for x in r.reads.split(",") if x)
    recruited_by_site, recruited_seq = {}, {}     # (contig, start, end) -> reads
    if a.recruited:
        base = re.sub(r"\.(tsv|fa)$", "", a.recruited)
        for l in open(base + ".tsv"):
            f = l.rstrip("\n").split("\t")
            if f[0] == "read" or len(f) < 4 or f[-1] == "site_tail":
                continue
            c_, rng_ = f[1].rsplit(":", 1); s_, e_ = rng_.split("-")[:2]
            recruited_by_site.setdefault((c_, int(s_), int(e_)), set()).add(f[0])
        for rec in pysam.FastxFile(base + ".fa"):
            recruited_seq[rec.name] = rec.sequence
        print(f"recruited file: {len(recruited_seq)} reads for {len(recruited_by_site)} sites", file=sys.stderr)
    pool = None
    if a.reuse_pool:
        from finddel.pool import ReadPool
        pool = ReadPool(os.path.join(a.reuse_pool, "pool.fa"), n_threads=a.threads)
        print(f"pool: {pool.n} reads, index {pool.index_seconds}s", file=sys.stderr)

    # whole-contig view
    cdir = os.path.join(a.out, "contig"); os.makedirs(cdir, exist_ok=True)
    header = [l for l in open(a.vcf) if l.startswith("#")]
    for c in sorted({r["contig"] for r in recs}):
        write_fasta(os.path.join(cdir, f"{c}.fa"), [(c, fa.fetch(c))])
        with open(os.path.join(cdir, f"{c}.vcf"), "w") as fh:
            fh.writelines(header)
            for l in open(a.vcf):
                if not l.startswith("#") and l.split("\t", 1)[0] == c:
                    fh.write(l)
        cb = os.path.join(cdir, f"{c}.bam")
        if not os.path.exists(cb):
            contig_bam(a.bam, c, cb, a.threads)

    rows = []
    sdir = os.path.join(a.out, "sites"); os.makedirs(sdir, exist_ok=True)
    for rec in recs:
        c, pos, vt = rec["contig"], rec["pos"], rec["info"].get("SVTYPE")
        end = int(rec["info"].get("END", pos))
        lo, hi = max(1, pos - a.window), min(clen[c], end + a.window)
        window = fa.fetch(c, lo - 1, hi)
        d = os.path.join(sdir, f"{rec['id']}_{vt}_{pos}"); os.makedirs(d, exist_ok=True)
        ref_name = rec["id"] + "_ref"
        write_fasta(os.path.join(d, "ref.fa"), [(ref_name, window)])
        alt_records, is_partial = build_alt(rec, window, lo, partial)
        feats = [(ref_name, pos - lo + 1, pos - lo + 1, f"POS {pos} ({vt})")]
        if end != pos:
            feats.append((ref_name, end - lo + 1, end - lo + 1, f"END {end}"))
        for nm, seq, fs in alt_records:
            feats += [(nm, st, en, lab) for st, en, lab in fs]
        write_gff(os.path.join(d, "features.gff3"), feats)
        if alt_records:
            write_fasta(os.path.join(d, "alt.fa"), [(nm, seq) for nm, seq, _ in alt_records])
        # reads
        reads = site_reads_from_bam(bam, c, max(1, pos - a.read_flank), min(clen[c], end + a.read_flank))
        source = {rid: "bam" for rid in reads}
        named = set()
        for key in ("READS", "REFINE_READ"):
            named |= {x for x in rec["info"].get(key, "").replace("|", ",").split(",") if x and x != "True"}
        named |= table_reads.get((c, pos), set()) | table_reads.get((c, pos + 1), set())
        for rid in named:
            if rid in reads:
                source[rid] += ",vcf"
            elif pool is not None:
                s = pool.get([rid]).get(rid)
                if s:
                    reads[rid] = s; source[rid] = "vcf"
        n_rec = 0
        # reads `finddel extend` already recruited for this site (INS: site start = POS; REP / DEL: start = POS + 1)
        saved = set()
        for (c_, s_, e_), rids in recruited_by_site.items():
            if c_ == c and (abs(s_ - pos) <= 300 or abs(s_ - end) <= 300 or abs(e_ - end) <= 300 or abs(e_ - pos) <= 300):
                saved |= rids
        for rid in saved:
            if rid in reads:
                source[rid] += ",recruited"
            elif rid in recruited_seq:
                reads[f"recruit|{rid}"] = recruited_seq[rid]; source[f"recruit|{rid}"] = "recruited"; n_rec += 1
        if pool is not None and alt_records and not saved:
            rec_reads = recruit_reads(pool, alt_records, set(reads))
            for rid, s in rec_reads.items():
                reads[f"recruit|{rid}"] = s; source[f"recruit|{rid}"] = "recruit"
            n_rec = len(rec_reads)
        write_fasta(os.path.join(d, "reads.fa"), list(reads.items()))
        with open(os.path.join(d, "reads.tsv"), "w") as fh:
            fh.write("read\tsource\n")
            for rid in reads:
                fh.write(f"{rid}\t{source[rid]}\n")
        clean, clipped, refclipped, depth, mm = [], 0, 0, None, 0
        if reads:
            map_reads(os.path.join(d, "reads.fa"), os.path.join(d, "ref.fa"), os.path.join(d, "ref.bam"), a.threads)
            if alt_records:
                map_reads(os.path.join(d, "reads.fa"), os.path.join(d, "alt.fa"), os.path.join(d, "alt.bam"), a.threads)
                bps = [pos - lo + 1] + ([end - lo + 1] if end != pos else [])
                clean, clipped, refclipped, depth, mm = precheck(os.path.join(d, "alt.bam"), alt_records, os.path.join(d, "ref.bam"), ref_name, bps)
        length = rec["info"].get("INSLEN") or rec["info"].get("SVLEN") or (rec["info"].get("PARTIAL_R") or rec["info"].get("PARTIAL_L") or "")
        rows.append(dict(id=rec["id"], type=vt, contig=c, pos=pos, end=end, length=length, filter=rec["filt"],
                         closure=rec["info"].get("CLOSURE", ""), overlap=rec["info"].get("OVERLAP", ""),
                         support=rec["info"].get("SUPPORT", ""), af=rec["info"].get("AF", ""),
                         n_bam=sum(1 for v in source.values() if v.startswith("bam")), n_vcf_only=sum(1 for v in source.values() if v == "vcf"),
                         n_recruit=n_rec, alt_clean_left=clean[0] if clean else "", alt_clean_right=clean[1] if len(clean) > 1 else "",
                         alt_clipped=clipped, alt_refclipped=refclipped, alt_depth_inside=depth if depth is not None else "", alt_mismatch_cols=mm,
                         partial=int(is_partial), folder=os.path.relpath(d, a.out)))
        print(f"  {rec['id']} {vt} {c.rsplit('_PB_', 1)[-1]}:{pos} reads bam {rows[-1]['n_bam']} recruit {n_rec} "
              f"clean {clean} clipped {clipped} (ref-allele {refclipped}) depth {depth} mismatch_cols {mm}{' PARTIAL' if is_partial else ''}", file=sys.stderr)
    import pandas as pd
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "summary.tsv"), sep="\t", index=False)
    open(os.path.join(a.out, "REVIEW_README.md"), "w").write(README)
    print(f"wrote {len(rows)} sites to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
