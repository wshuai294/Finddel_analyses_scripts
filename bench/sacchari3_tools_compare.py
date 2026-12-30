"""Score every caller on the Sacchari-3 real-data benchmark by SEQUENCE, the way bench/compare_manual_seqs.py scores
Finddel: each of the 19 curated sequences (sacchari-3-indels.fasta) is aligned (mappy asm5) to every sequence a
caller REPORTS, and the best hit is 'matched bases / curated length'.

A caller reports: the reference interval POS+1..END of a DEL record; the ALT allele of a record whose ALT is a
sequence (sniffles2 / cuteSV / SVIM write the inserted sequence in ALT; Finddel's one-sided BND records carry the
clipped tail in ALT, written as 'TAIL.' or '.TAIL'); and, for Finddel, the PARTIAL records of its insertion FASTA.
Symbolic ALTs (<INS>, <DEL>, <DUP>) and breakend brackets (N[ctg:pos[) carry no sequence.

Status of a curated sequence for a caller:
  verbatim        best hit covers >= 99 % of the curated length
  partial         best hit covers >= 20 % (and >= 500 bp) of the curated length, e.g. one clipped tail of a longer
                  insertion
  site_only       no sequence, but a record of any type has POS or END within --site-window (1 kb) of the site
  none            nothing
  reference_copy  the two curated sequences (845 kb, 848 kb) that are copies of the reference (docs/rhz_manual_truth.md):
                  Geneious placed a read a second time inside a tandem array; minimap2 places both reads end to end
                  with no variant. Nothing is there to detect; they are excluded from the counts.

Each caller also gets a record census: records total (after the support filter), records at a curated site
(within the window of any site position), records at the circular junction (POS or END within the window of a
contig end: the sniffles2 DUP / SVIM BND of the whole contig) and records elsewhere. Real data has no complete truth,
so 'elsewhere' is not a false-positive count.

usage: sacchari3_tools_compare.py --manual sacchari-3-indels.fasta --ref ref.fa \
          --caller Finddel=finddel.vcf,ins=all_ins.fa --caller SVIM=variants.vcf,minsup=1 ... -o out.tsv
"""
import argparse, re, sys
import mappy as mp
import pysam

# curated site -> position on the contig (1-based, Finddel's placement; docs/rhz_manual_truth.md). A DEL site lists
# both breakpoints. The kb label of a curated name is approximate, so the site is looked up by that label.
SITE_POS = {
    "157": (157908, 161173), "178": (173233, 183242), "206": (207295,), "349": (348574,), "385": (385418,),
    "489": (489588,), "554": (557163,), "557": (557163,), "631": (631433,), "676": (676053,), "677": (684991,),
    "936": (936453,), "965": (964844,),
}
REFERENCE_COPY = {"845", "848"}
VERBATIM = 0.99
PARTIAL_FRAC, PARTIAL_MIN = 0.20, 500


def site_of(name):
    m = re.search(r"(\d{3}) ?kb", name.replace("-", " ").replace("_", " "))
    return m.group(1) if m else name


def parse_info(s):
    return dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in s.split(";"))


def support_of(info):
    for k in ("SUPPORT", "RE", "SUPPORT_READS"):
        if k in info:
            try:
                return int(str(info[k]).split(",")[0])
            except ValueError:
                pass
    return None


def load_caller(vcf, ref, ins_fa=None, minsup=0):
    """-> (records, reported): records = dicts (pos, end, type, id, support); reported = [(label, sequence)]"""
    records, reported = [], []
    for line in open(vcf):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = parse_info(f[7])
        pos, vid, alt = int(f[1]), f[2], f[4]
        vt = info.get("SVTYPE", "NA")
        sup = support_of(info)
        if minsup and sup is not None and sup < minsup:
            continue
        end = int(info["END"]) if "END" in info and str(info["END"]).isdigit() else pos
        if vt == "DEL" and end > pos:
            reported.append((f"{vid} DEL {pos+1}-{end} ({end-pos} bp, reference)", ref.fetch(f[0], pos, end)))
        elif not alt.startswith("<") and not re.search(r"[\[\]]", alt):
            seq = alt.strip(".")
            if len(seq) > len(f[3]):
                reported.append((f"{vid} {vt} ALT ({len(seq)} bp)", seq))
        records.append({"id": vid, "pos": pos, "end": end, "type": vt, "support": sup})
    if ins_fa:
        # a PARTIAL tail is the companion of the VCF record at its position: when the support filter dropped the
        # record (a single-read one-sided site at min support 2), its tails are not reported either
        kept = [r["pos"] for r in records]
        for rec in pysam.FastxFile(ins_fa):
            cm = rec.comment or ""
            if "PARTIAL" in cm:
                side = re.search(r"side=(\w)", cm).group(1)
                st = int(rec.name.rsplit(":", 1)[1].split("-")[0])
                if minsup and not any(abs(st - p) <= 50 for p in kept):
                    continue
                reported.append((f"PARTIAL {st} side={side} ({len(rec.sequence)} bp)", rec.sequence))
    return records, reported


def best_hit(seq, reported):
    best = (0, "none")
    for label, s in reported:
        al = mp.Aligner(seq=s, preset="asm5")
        if not al:
            continue
        for h in al.map(seq):
            if h.mlen > best[0]:
                best = (h.mlen, label)
    return best


def near(records, positions, window):
    return [r for r in records if any(abs(r["pos"] - p) <= window or abs(r["end"] - p) <= window for p in positions)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manual", required=True); ap.add_argument("--ref", required=True)
    ap.add_argument("--caller", action="append", required=True, help="name=vcf[,ins=fasta][,minsup=N]")
    ap.add_argument("--site-window", type=int, default=1000)
    ap.add_argument("-o", "--out", required=True, help="per curated sequence x caller table")
    ap.add_argument("--census", required=True, help="per caller record census")
    a = ap.parse_args()
    ref = pysam.FastaFile(a.ref)
    contig_len = ref.get_reference_length(ref.references[0])
    manual = [(r.name, r.sequence) for r in pysam.FastxFile(a.manual)]
    all_sites = sorted({p for v in SITE_POS.values() for p in v})
    rows = ["caller\tmin_support\tsite_kb\tmanual_name\tmanual_len\tmatched_bp\tfraction\tbest_reported\tstatus\tsite_records"]
    census = ["caller\tmin_support\trecords\tat_curated_site\tcircular_junction\telsewhere\telsewhere_ids"]
    for spec in a.caller:
        name, rest = spec.split("=", 1)
        parts = rest.split(",")
        vcf, ins_fa, minsup = parts[0], None, 0
        for p in parts[1:]:
            k, v = p.split("=", 1)
            if k == "ins": ins_fa = v
            if k == "minsup": minsup = int(v)
        records, reported = load_caller(vcf, ref, ins_fa, minsup)
        for mname, mseq in manual:
            site = site_of(mname)
            m, label = best_hit(mseq, reported)
            frac = m / len(mseq)
            at_site = near(records, SITE_POS.get(site, ()), a.site_window)
            if site in REFERENCE_COPY:
                status = "reference_copy"
            elif frac >= VERBATIM:
                status = "verbatim"
            elif frac >= PARTIAL_FRAC and m >= PARTIAL_MIN:
                status = "partial"
            elif at_site:
                status = "site_only"
            else:
                status = "none"
            rows.append(f"{name}\t{minsup}\t{site}\t{mname}\t{len(mseq)}\t{m}\t{frac:.4f}\t{label}\t{status}\t"
                        + ";".join(f"{r['id']}:{r['type']}:{r['pos']}" for r in at_site))
        at_sites = {r["id"] for r in near(records, all_sites, a.site_window)}
        junction = {r["id"] for r in near(records, (1, contig_len), a.site_window)} - at_sites
        elsewhere = [r for r in records if r["id"] not in at_sites and r["id"] not in junction]
        census.append(f"{name}\t{minsup}\t{len(records)}\t{len(at_sites)}\t{len(junction)}\t{len(elsewhere)}\t"
                      + ";".join(f"{r['id']}:{r['type']}:{r['pos']}-{r['end']}:sup{r['support']}" for r in elsewhere))
    open(a.out, "w").write("\n".join(rows) + "\n")
    open(a.census, "w").write("\n".join(census) + "\n")
    sys.stdout.write("\n".join(census) + "\n")


if __name__ == "__main__":
    main()
