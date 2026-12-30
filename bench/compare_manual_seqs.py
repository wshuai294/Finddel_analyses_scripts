"""Compare manually curated InDel sequences with the sequences Finddel REPORTS.

Finddel's reported sequences are: the VCF ALT allele (resolved insertions), PARTIAL records of the companion
insertion FASTA (known left/right parts of unresolved insertions and one-sided breakpoints) and, for deletions,
the reference interval [POS+1, END]. Each manual sequence is aligned (mappy, asm5) to all of them and the best hit
is reported as 'matched bases / manual length'.

usage: compare_manual_seqs.py manual.fa ref.fa finddel.vcf finddel.ins.fa [-o out.tsv]
"""
import argparse, re, sys
import mappy as mp
import pysam


def load_reported(ref_fa, vcf, ins_fa):
    """-> list of (label, sequence)"""
    ref = pysam.FastaFile(ref_fa)
    out = []
    for line in open(vcf):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
        pos, vid, alt = int(f[1]), f[2], f[4]
        if info.get("SVTYPE") == "DEL":
            end = int(info["END"])
            out.append((f"{vid} DEL {pos+1}-{end} (reference, {end-pos} bp)", ref.fetch(f[0], pos, end)))
        elif not alt.startswith("<"):
            out.append((f"{vid} {info.get('SVTYPE')} ALT ({len(alt)-1} bp)", alt[1:]))
    for rec in pysam.FastxFile(ins_fa):
        cm = rec.comment or ""
        if "PARTIAL" in cm:
            side = re.search(r"side=(\w)", cm).group(1)
            st = rec.name.rsplit(":", 1)[1].split("-")[0]
            out.append((f"PARTIAL {st} side={side} ({len(rec.sequence)} bp)", rec.sequence))
    return out


def best_hit(seq, reported):
    best = None
    for label, s in reported:
        al = mp.Aligner(seq=s, preset="asm5")
        if not al:
            continue
        for h in al.map(seq):
            m = h.mlen
            if best is None or m > best[0]:
                best = (m, label, h.q_st + 1, h.q_en, h.r_st + 1, h.r_en, "+" if h.strand > 0 else "-")
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manual"); ap.add_argument("ref"); ap.add_argument("vcf"); ap.add_argument("ins_fa")
    ap.add_argument("-o", "--out")
    a = ap.parse_args()
    reported = load_reported(a.ref, a.vcf, a.ins_fa)
    rows = ["manual_name\tmanual_len\tfinddel_reported_sequence\tmatched_bp\tmanual_interval\treported_interval\tstrand"]
    for rec in pysam.FastxFile(a.manual):
        b = best_hit(rec.sequence, reported)
        if b:
            rows.append(f"{rec.name}\t{len(rec.sequence)}\t{b[1]}\t{b[0]}\t{b[2]}-{b[3]}\t{b[4]}-{b[5]}\t{b[6]}")
        else:
            rows.append(f"{rec.name}\t{len(rec.sequence)}\tnone\t0\t\t\t")
    txt = "\n".join(rows) + "\n"
    sys.stdout.write(txt)
    if a.out:
        open(a.out, "w").write(txt)


if __name__ == "__main__":
    main()
