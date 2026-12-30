"""Phage-satellite screen, steps 1-2: the element universe and its proteins (plan 2026-11-09, shuai: "check our
detected indels, are there phage satellites?").

Every COMPLETE InDel >= MIN_LEN of every set below becomes one element (an element = the sequence an InDel adds or
removes: a DEL's reference segment, an INS / REP's inserted sequence; LOWER_BOUND, BND, symbolic and DEL >= 100 kb are
not complete). No upper size bound (shuai 2026-11-09: satellites up to 118 kb exist, PICJI; a satellite module can
sit inside a larger element); size is a reported field.

Sets (annotated = a `finddel annotate` output folder with sv_annotation.tsv, sv_genes.tsv, work/findel_sv.fna and
work/bakta/findel_sv.faa):
  batch CPR / DPANN / human    runs/2026-11-05_a2a5675/<cat>/<gid>/annot (>= 10 kb annotated) + the 5-10 kb complete
                               records cut fresh from <gid>.findel.vcf and the genome FASTA of run.tsv (not annotated:
                               proteins by pyrodigal meta)
  phage                        runs/2026-11-06_a900177/phage/<gid>/annot (>= 1 kb annotated)
  susan_nc / susan2_nc         results/susan_nc/circular/<gid>/annot, results/susan2_nc/targets/<gid>/annot
  curated_xs / curated_own     curated_cpr/summary/2026-11-06_50c1fe7/annot_all_xs, 2026-11-07_ms1/annot_all_own
  run2_legacy                  results/run2/annot_fig_2026-09-25 (one pooled folder; form-A mapping, flagged)

Proteins: the bakta proteins of the annotated folders (work/bakta/findel_sv.faa, locus tag -> sv_id and gene order
through sv_genes.tsv), pyrodigal (meta) for the fresh records. Written gembase-style for MacSyFinder
(>E00001_0001: element id, underscore, 4-digit gene rank; the last underscore separates replicon and gene).

Outputs in OUT: elements.tsv (one row per element), elements.fna, proteins.faa, proteins.tsv (element, rank, start,
end, strand, source, product, pfam), clusters.tsv (mmseqs easy-cluster, 95 % identity, 80 % bidirectional coverage:
identical / near-identical elements seen from several genomes or samples are one cluster; a module inside a larger
element stays its own element).
usage: python bench/satellite_screen/collect_elements.py [--out DIR] [--min-len 5000] [--threads 8]   (env finddel)

The phage set at any size (shuai 2026-11-09: "not limit 5 kb size, can be any size"):
  python bench/satellite_screen/collect_elements.py --sets phage --all-records --min-len 0 --prefix P \
      --out /groups/banfield/projects/multienv/findel/satellites/2026-11-09/phage_all_sizes/elements
`--all-records` (phage only) turns every INS / DEL / REP record of every VCF into rows (shuai 2026-11-09: only
INS, DEL and REP; BND, DUP and INV are not screened), flag column:
  ""               DEL = the deleted reference interval, INS / REP = the inserted sequence (complete records)
  rep_ref_side     the reference interval a REP removes (sv_id + ".ref")
  symbolic_alt_from_extension   a complete record whose ALT is symbolic in the VCF: the closed insert of
                   <gid>.extended.fa (same interval and inserted length)
  partial_tail     the walked tails of a LOWER_BOUND INS / REP (<gid>.extended.fa, PARTIAL entries matched by
                   position, side and PARTIAL_R / PARTIAL_L): a PART of an insertion, never a complete element
Records without any sequence (symbolic ALT and no matching tail) go to skipped_no_sequence.tsv. A record shorter
than --context-below (5 kb) cuts genes at its ends, so its proteins are the WHOLE genes that overlap it, predicted
(pyrodigal meta) on the haplotype window = --flank bp of reference + the record's sequence + --flank bp of reference
(protein_source pyrodigal_context; coordinates relative to the record's first base, so they can be negative).
"""
import argparse, collections, csv, glob, hashlib, os, re, subprocess, sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix, find_vcf

R = "/groups/banfield/projects/multienv/findel"
BATCH = f"{R}/batch/runs/2026-11-05_a2a5675"
PHAGE = f"{R}/batch/runs/2026-11-06_a900177"
MAXDEL = 100000
MMSEQS = "/shared/software/bin/mmseqs"

ap = argparse.ArgumentParser()
ap.add_argument("--out", default=f"{R}/satellites/2026-11-09/elements")
ap.add_argument("--min-len", type=int, default=5000)
ap.add_argument("--threads", type=int, default=8)
ap.add_argument("--sets", default="all", help="comma list of set names to (re)build, default all")
ap.add_argument("--all-records", action="store_true",
                help="phage set: every INS / DEL / REP record of the VCF at any size (REP reference side and "
                     "LOWER_BOUND tails included), not only the annotated complete ones")
ap.add_argument("--context-below", type=int, default=5000,
                help="--all-records: rows shorter than this take the whole genes overlapping them (haplotype window)")
ap.add_argument("--flank", type=int, default=3000, help="--all-records: reference flank of the haplotype window")
ap.add_argument("--prefix", default="E", help="element id prefix (E00001); use another letter for a second universe")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
sys.path.insert(0, os.environ.get("FINDDEL_ROOT", "/home/shuaiw/Finddel"))


# ---------------------------------------------------------------------------------------------------------------
# taxonomy lookups
# ---------------------------------------------------------------------------------------------------------------
def load_manifests():
    """batch/<cat>/manifest.tsv: genome_id -> (sample, contig, GTDB classification)."""
    tax = {}
    for cat in ("CPR", "DPANN", "human", "phage"):
        p = f"{R}/batch/{cat}/manifest.tsv"
        if not os.path.exists(p):
            continue
        for r in csv.DictReader(open(p), delimiter="\t"):
            tax[r["genome_id"]] = (r.get("sample", ""), r.get("contig", ""), r.get("classification", ""))
    return tax


def load_gtdb_summary(path):
    """GTDB-Tk summary (user_genome = contig name) -> {contig suffix like 1230_C: classification}."""
    out = {}
    if not os.path.exists(path):
        return out
    for r in csv.DictReader(open(path), delimiter="\t"):
        g = r["user_genome"]
        out[g] = r["classification"]
        m = re.search(r"_(\d+_[CL])$", g)
        if m:
            out[m.group(1)] = r["classification"]
    return out


MANIFEST = load_manifests()
SUSAN_TAX = load_gtdb_summary(f"{R}/results/susan_nc/gtdb_out/gtdbtk.all.summary.tsv")
SUSAN2_TAX = load_gtdb_summary(f"{R}/results/susan2_nc/gtdb_out/gtdbtk.all.summary.tsv")
CURATED_TAX = "d__Bacteria;p__Patescibacteriota;c__Saccharimonadia;o__Saccharimonadales (curated Saccharibacteria)"


# ---------------------------------------------------------------------------------------------------------------
# readers
# ---------------------------------------------------------------------------------------------------------------
def read_fasta(path):
    seqs, k = {}, None
    for line in open(path):
        if line[0] == ">":
            k = line[1:].split()[0]
            seqs[k] = []
        else:
            seqs[k].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def complete(row):
    """annotate's row is a complete element: INS / DEL / REP, not LOWER_BOUND, not a BND tail, DEL < 100 kb."""
    if row["svtype"] not in ("INS", "DEL", "REP"):
        return False
    if "LOWER_BOUND" in (row.get("filter") or "") or (row.get("lower_bound") or "0") not in ("0", "", "False"):
        return False
    if row.get("seq_source") == "bnd_tail":
        return False
    if row["svtype"] == "DEL" and abs(int(row.get("svlen") or 0)) >= MAXDEL:
        return False
    return True


def annotated_folder(set_name, annot_dir, genome_id, lineage, sample="", flag=""):
    """Every complete record >= min_len of one finddel annotate folder, with its bakta proteins."""
    ann_p, genes_p = f"{annot_dir}/sv_annotation.tsv", f"{annot_dir}/sv_genes.tsv"
    stem = annotation_prefix(f"{annot_dir}/work")
    fna_p, faa_p = f"{annot_dir}/work/{stem}.fna", f"{annot_dir}/work/bakta/{stem}.faa"
    if not (os.path.exists(ann_p) and os.path.exists(fna_p)):
        return []
    seqs = read_fasta(fna_p)
    faa = read_fasta(faa_p) if os.path.exists(faa_p) else {}
    genes = collections.defaultdict(list)
    if os.path.exists(genes_p):
        for g in csv.DictReader(open(genes_p), delimiter="\t"):
            genes[g["sv_id"]].append(g)
    out = []
    for r in csv.DictReader(open(ann_p), delimiter="\t"):
        if not complete(r):
            continue
        fid = r.get("fasta_id") or r["sv_id"]
        seq = seqs.get(fid) or seqs.get(r["sv_id"])
        if seq is None or len(seq) < a.min_len:
            continue
        prots = []
        for g in sorted(genes[r["sv_id"]], key=lambda x: int(x["start"])):
            if g["feature_type"] != "cds":
                continue
            lt = g["locus_tag"]
            aa = faa.get(lt)
            if aa is None:  # bakta pads locus tags by gene count; try the other width
                m = re.match(r"(.*_)0*(\d+)$", lt)
                if m:
                    for w in (3, 4, 5):
                        aa = faa.get(f"{m.group(1)}{int(m.group(2)):0{w}d}")
                        if aa:
                            break
            if aa:
                prots.append((int(g["start"]), int(g["end"]), g["strand"], "bakta", g["product"], g["pfam"], aa))
        rna = [g for g in genes[r["sv_id"]] if g["feature_type"] in ("tRNA", "tmRNA", "ncRNA", "rRNA")]
        gid = genome_id
        if set_name == "run2_legacy":  # sv_id = sample|contig|id
            parts = r["sv_id"].split("|")
            sample, gid = parts[0], f"{parts[0]}_{parts[1]}" if len(parts) == 3 else gid
        if set_name.startswith("curated"):  # sv_id = <gid>_<sample>_<id>
            m = re.match(r"(Sacchari_[0-9B]+)_(.+?)_(findd?el_.*)$", r["sv_id"])
            if m:
                gid, sample = m.group(1), m.group(2)
        out.append(dict(set=set_name, genome_id=gid, sample=sample, lineage=lineage, sv_id=r["sv_id"],
                        svtype=r["svtype"], contig=r["contig"], pos=r["pos"], end=r.get("end", ""),
                        size=len(seq), af=r.get("af", ""), support=r.get("support", ""), filter=r.get("filter", ""),
                        sv_class=r.get("sv_class", ""), confidence=r.get("confidence", ""),
                        mobility_edge=r.get("mobility_edge", ""), mobility_edge_gene=r.get("mobility_edge_gene", ""),
                        n_integrase=r.get("n_integrase", ""), n_t4ss=r.get("n_t4ss", ""), n_relaxase=r.get("n_relaxase", ""),
                        n_trna=str(sum(1 for g in rna if g["feature_type"] == "tRNA")),
                        rna_products=";".join(g["product"] for g in rna), gn_flag=r.get("gn_flag", ""),
                        gn_provirus_bp=r.get("gn_provirus_bp", ""), protein_source="bakta" if prots else "none",
                        flag=flag, annot_dir=annot_dir, seq=seq, prots=prots))
    return out


def fresh_records(set_name, cat, gid, lineage, sample, done_ids):
    """The complete 5-10 kb records of a batch genome that MINLEN=10000 left unannotated: cut from the VCF and the
    genome, proteins by pyrodigal (meta)."""
    from finddel.annotate import load_sv_sequences
    import pyrodigal
    d = f"{BATCH}/{cat}/{gid}"
    vcf = find_vcf(f"{d}/{gid}")
    if not os.path.exists(vcf):
        return []
    ref = None
    for r in csv.DictReader(open(f"{d}/run.tsv"), delimiter="\t"):
        ref = r["ref_fa"]
        break
    if not ref or not os.path.exists(ref):
        return []
    out = []
    finder = pyrodigal.GeneFinder(meta=True)
    for s in load_sv_sequences(vcf, ref, min_len=a.min_len):
        if s.sv_id in done_ids or "LOWER_BOUND" in s.filt:
            continue
        if s.svtype == "DEL" and len(s.seq) >= MAXDEL:
            continue
        prots = []
        for i, g in enumerate(finder.find_genes(s.seq)):
            prots.append((g.begin, g.end, "+" if g.strand == 1 else "-", "pyrodigal", "", "", g.translate().rstrip("*")))
        out.append(dict(set=set_name, genome_id=gid, sample=sample, lineage=lineage, sv_id=s.sv_id, svtype=s.svtype,
                        contig=s.contig, pos=str(s.pos), end=str(s.end), size=len(s.seq),
                        af=s.info.get("AF", ""), support=s.info.get("SUPPORT", ""), filter=s.filt, sv_class="",
                        confidence="", mobility_edge="", mobility_edge_gene="", n_integrase="", n_t4ss="",
                        n_relaxase="", n_trna="", rna_products="", gn_flag="", gn_provirus_bp="",
                        protein_source="pyrodigal", flag="unannotated_5_10kb", annot_dir="", seq=s.seq, prots=prots))
    return out


def _row(set_name, gid, sample, lineage, sv_id, svtype, contig, pos, end, seq, info, filt, flag, prots, src):
    return dict(set=set_name, genome_id=gid, sample=sample, lineage=lineage, sv_id=sv_id, svtype=svtype,
                contig=contig, pos=str(pos), end=str(end), size=len(seq), af=info.get("AF", ""),
                support=info.get("SUPPORT", ""), filter=filt, sv_class="", confidence="", mobility_edge="",
                mobility_edge_gene="", n_integrase="", n_t4ss="", n_relaxase="", n_trna="", rna_products="",
                gn_flag="", gn_provirus_bp="", protein_source=src, flag=flag, annot_dir="", seq=seq, prots=prots)


def phage_all_records(gid, lineage, sample, annotated):
    """--all-records: every record of one phage genome's VCF that carries a sequence, at any size (module
    docstring). `annotated` = the rows annotated_folder gave (complete INS / DEL / REP >= 1 kb, bakta proteins); they
    are kept, their proteins replaced by the context genes when the record is shorter than --context-below."""
    from finddel.annotate import load_sv_sequences, _parse_info
    import pyrodigal, pysam
    d = f"{PHAGE}/phage/{gid}"
    vcf = find_vcf(f"{d}/{gid}")
    if not os.path.exists(vcf):
        return annotated, []
    ref_fa = next(csv.DictReader(open(f"{d}/run.tsv"), delimiter="\t"))["ref_fa"]
    ref = pysam.FastaFile(ref_fa)
    finder = pyrodigal.GeneFinder(meta=True)

    def genes_of(seq):
        return [(g.begin, g.end, "+" if g.strand == 1 else "-", "pyrodigal", "", "", g.translate().rstrip("*"))
                for g in finder.find_genes(seq)] if len(seq) >= 20 else []

    def context_genes(contig, pos, end, alt):
        """Whole genes overlapping the record on its haplotype: the record occupies the 0-based reference interval
        [pos, end) (pos = VCF POS, the anchor base's 1-based position); alt = the sequence that replaces it (INS /
        REP side) or None (the reference interval itself)."""
        clen = ref.get_reference_length(contig)
        left = ref.fetch(contig, max(0, pos - a.flank), pos)
        right = ref.fetch(contig, end, min(clen, end + a.flank))
        mid = alt if alt is not None else ref.fetch(contig, pos, end)
        out = []
        for g in finder.find_genes(left + mid + right):
            if g.end > len(left) and g.begin <= len(left) + len(mid):
                out.append((g.begin - len(left), g.end - len(left), "+" if g.strand == 1 else "-",
                            "pyrodigal_context", "", "", g.translate().rstrip("*")))
        return out

    def proteins(contig, pos, end, seq, alt):
        if len(seq) < a.context_below:
            return context_genes(contig, pos, end, seq if alt else None), "pyrodigal_context"
        return genes_of(seq), "pyrodigal"

    rows, skipped = [], []
    for r in annotated:  # complete, >= 1 kb, bakta proteins of the element; short ones take the context genes
        if r["size"] < a.context_below:
            pos = int(r["pos"])
            end = int(r["end"] or pos) if r["svtype"] != "INS" else pos
            r["prots"] = context_genes(r["contig"], pos, end, None if r["svtype"] == "DEL" else r["seq"])
            r["protein_source"] = "pyrodigal_context"
        rows.append(r)
    done = {r["sv_id"] for r in annotated}
    # (1) the records whose sequence the VCF holds: DEL interval, INS / REP ALT
    for s in load_sv_sequences(vcf, ref_fa, min_len=1):
        if s.sv_id in done:
            continue
        end = s.pos if s.svtype == "INS" else s.end
        prots, src = proteins(s.contig, s.pos, end, s.seq, s.svtype != "DEL")
        rows.append(_row("phage", gid, sample, lineage, s.sv_id, s.svtype, s.contig, s.pos, s.end, s.seq, s.info,
                         s.filt, "", prots, src))
    # (2) what load_sv_sequences does not give: the reference side of a REP, the tails of the symbolic
    #     (LOWER_BOUND) INS / REP records from the extension FASTA
    tails = collections.defaultdict(list)   # (start, side) -> [seq]
    whole = {}                               # (start, end, inserted length) -> the closed insert of a symbolic record
    ext = f"{d}/{gid}.extended.fa"
    if os.path.exists(ext):
        for h, q in read_fasta_headers(ext):
            m = re.match(r"\S+:(\d+)-(\d+) ", h)
            if " PARTIAL " not in h + " ":
                n = re.search(r"ins_size=(\d+)", h)
                if m and n and len(q) == int(n.group(1)):
                    whole[(int(m.group(1)), int(m.group(2)), len(q))] = q
                continue
            side = re.search(r"side=([LR])", h)
            if m and side:
                tails[(int(m.group(1)), side.group(1))].append(q)
                tails[(int(m.group(2)), side.group(1))].append(q)
    have = {r["sv_id"] for r in rows}
    for line in open(vcf):
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        contig, pos, sv_id, alt, filt = f[0], int(f[1]), f[2], f[4], f[6]
        info = _parse_info(f[7])
        svtype, end = info.get("SVTYPE", ""), int(info.get("END", pos))
        if svtype == "REP" and end > pos:
            seq = ref.fetch(contig, pos, end)
            prots, src = proteins(contig, pos, end, seq, False)
            rows.append(_row("phage", gid, sample, lineage, sv_id + ".ref", "REP", contig, pos, end, seq, info, filt,
                             "rep_ref_side", prots, src))
        if svtype in ("INS", "REP") and alt.startswith("<") and sv_id not in have:
            inslen = int(info.get("INSLEN", 0) or 0)
            q = whole.get((pos + 1, end, inslen)) or whole.get((pos, end, inslen))
            if q and "LOWER_BOUND" not in filt:   # a complete record written symbolically (ALT too long for the VCF)
                prots, src = proteins(contig, pos, end if svtype == "REP" else pos, q, True)
                rows.append(_row("phage", gid, sample, lineage, sv_id, svtype, contig, pos, end, q, info, filt,
                                 "symbolic_alt_from_extension", prots, src))
                continue
            got = 0
            for side in ("R", "L"):
                want = int(info.get(f"PARTIAL_{side}", 0) or 0)
                cand = [q for k in ((pos, side), (pos + 1, side), (end, side)) for q in tails.get(k, [])]
                cand = [q for q in cand if len(q) == want] or ([] if want else cand)
                if cand:
                    q = cand[0]
                    rows.append(_row("phage", gid, sample, lineage, f"{sv_id}.tail{side}", svtype, contig, pos, end, q,
                                     info, filt, "partial_tail", genes_of(q), "pyrodigal"))
                    got += 1
            if not got:
                skipped.append((gid, sv_id, svtype, pos, end, filt, info.get("SVLEN", ""), info.get("INSLEN", "")))
    return rows, skipped


def read_fasta_headers(path):
    """(full header line, sequence) of every record (read_fasta keeps only the first word)."""
    h, buf = None, []
    for line in open(path):
        if line[0] == ">":
            if h is not None:
                yield h, "".join(buf)
            h, buf = line[1:].rstrip("\n"), []
        else:
            buf.append(line.strip())
    if h is not None:
        yield h, "".join(buf)


# ---------------------------------------------------------------------------------------------------------------
# the sets
# ---------------------------------------------------------------------------------------------------------------
SKIPPED = []


def collect():
    want = None if a.sets == "all" else set(a.sets.split(","))
    recs = []

    def take(name):
        return want is None or name in want

    for cat in ("CPR", "DPANN", "human"):
        if not take(cat):
            continue
        n0 = len(recs)
        for gdir in sorted(glob.glob(f"{BATCH}/{cat}/*/")):
            gid = os.path.basename(gdir.rstrip("/"))
            if gid not in MANIFEST:
                continue
            sample, _, lineage = MANIFEST[gid]
            rows = annotated_folder(cat, f"{gdir}annot", gid, lineage, sample)
            recs += rows
            recs += fresh_records(cat, cat, gid, lineage, sample, {r["sv_id"] for r in rows})
        print(f"{cat}: {len(recs) - n0} elements", file=sys.stderr)
    if take("phage"):
        n0 = len(recs)
        for gdir in sorted(glob.glob(f"{PHAGE}/phage/*/")):
            gid = os.path.basename(gdir.rstrip("/"))
            sample, _, lineage = MANIFEST.get(gid, ("", "", ""))
            lineage = lineage or "phage (MODIFI virus set)"
            rows = annotated_folder("phage", f"{gdir}annot", gid, lineage, sample)
            if a.all_records:
                rows, skipped = phage_all_records(gid, lineage, sample, rows)
                SKIPPED.extend(skipped)
            recs += rows
        print(f"phage: {len(recs) - n0} elements", file=sys.stderr)
        if a.all_records:
            with open(f"{a.out}/skipped_no_sequence.tsv", "w") as fh:
                fh.write("genome_id\tsv_id\tsvtype\tpos\tend\tfilter\tsvlen\tinslen\n")
                for t in SKIPPED:
                    fh.write("\t".join(str(x) for x in t) + "\n")
            print(f"phage: {len(SKIPPED)} symbolic records without any sequence (skipped_no_sequence.tsv)",
                  file=sys.stderr)
    for name, pat, tax in (("susan_nc", f"{R}/results/susan_nc/circular/*/annot", SUSAN_TAX),
                           ("susan2_nc", f"{R}/results/susan2_nc/targets/*/annot", SUSAN2_TAX)):
        if not take(name):
            continue
        n0 = len(recs)
        for ad in sorted(glob.glob(pat)):
            gid = ad.split("/")[-2]
            recs += annotated_folder(name, ad, gid, tax.get(gid, ""), name.split("_")[0])
        print(f"{name}: {len(recs) - n0} elements", file=sys.stderr)
    for name, ad in (("curated_xs", f"{R}/curated_cpr/summary/2026-11-06_50c1fe7/annot_all_xs"),
                     ("curated_own", f"{R}/curated_cpr/summary/2026-11-07_ms1/annot_all_own")):
        if take(name):
            n0 = len(recs)
            recs += annotated_folder(name, ad, "", CURATED_TAX)
            print(f"{name}: {len(recs) - n0} elements", file=sys.stderr)
    if take("run2_legacy"):
        n0 = len(recs)
        recs += annotated_folder("run2_legacy", f"{R}/results/run2/annot_fig_2026-09-25", "", "", flag="legacy_mapping")
        print(f"run2_legacy: {len(recs) - n0} elements", file=sys.stderr)
    return recs


def main():
    recs = collect()
    for i, r in enumerate(recs):
        r["element"] = f"{a.prefix}{i + 1:05d}"
        r["md5"] = hashlib.md5(r["seq"].encode()).hexdigest()[:12]
        r["n_proteins"] = len(r["prots"])
    cols = ["element", "set", "genome_id", "sample", "lineage", "sv_id", "svtype", "contig", "pos", "end", "size", "af",
            "support", "filter", "sv_class", "confidence", "mobility_edge", "mobility_edge_gene", "n_integrase",
            "n_t4ss", "n_relaxase", "n_trna", "rna_products", "gn_flag", "gn_provirus_bp", "n_proteins",
            "protein_source", "flag", "md5", "annot_dir"]
    with open(f"{a.out}/elements.fna", "w") as fna, open(f"{a.out}/proteins.faa", "w") as faa, \
            open(f"{a.out}/proteins.tsv", "w") as pt:
        pt.write("element\tprotein\trank\tstart\tend\tstrand\tsource\tproduct\tpfam\tlength_aa\n")
        for r in recs:
            fna.write(f">{r['element']} {r['set']} {r['genome_id']} {r['sv_id']} {r['svtype']} len={r['size']}\n")
            fna.write("\n".join(r["seq"][i:i + 80] for i in range(0, len(r["seq"]), 80)) + "\n")
            for k, (s, e, st, src, prod, pf, aa) in enumerate(r["prots"]):
                pid = f"{r['element']}_{k + 1:04d}"
                faa.write(f">{pid} {s}-{e}({st}) {prod}\n{aa}\n")
                pt.write(f"{r['element']}\t{pid}\t{k + 1}\t{s}\t{e}\t{st}\t{src}\t{prod}\t{pf}\t{len(aa)}\n")
    # clusters: mmseqs easy-cluster at 95 % identity and 80 % coverage of BOTH sequences
    tmp = f"{a.out}/mmseqs_tmp"
    rep = {}
    if a.all_records:   # tails and sub-kb records: parts of elements, not elements; every row is its own cluster
        pass
    else:
        subprocess.run(f"{MMSEQS} easy-cluster {a.out}/elements.fna {a.out}/clu {tmp} --min-seq-id 0.95 -c 0.8 "
                       f"--cov-mode 0 --threads {a.threads} > {a.out}/mmseqs.log 2>&1", shell=True, check=True)
        for line in open(f"{a.out}/clu_cluster.tsv"):
            c, m = line.split()
            rep[m] = c
    cl_members = collections.defaultdict(list)
    for r in recs:
        r["cluster"] = rep.get(r["element"], r["element"])
        cl_members[r["cluster"]].append(r)
    with open(f"{a.out}/elements.tsv", "w") as fh:
        fh.write("\t".join(cols + ["cluster", "cluster_size", "cluster_carriers"]) + "\n")
        for r in recs:
            mem = cl_members[r["cluster"]]
            carriers = sorted({f"{m['set']}:{m['genome_id'] or m['sample']}" for m in mem})
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + f"\t{r['cluster']}\t{len(mem)}\t{';'.join(carriers)}\n")
    with open(f"{a.out}/clusters.tsv", "w") as fh:
        fh.write("cluster\tn_elements\tn_sets\tn_genomes\tmax_size\tmin_size\tmembers\n")
        for c, mem in sorted(cl_members.items(), key=lambda kv: -len(kv[1])):
            fh.write(f"{c}\t{len(mem)}\t{len({m['set'] for m in mem})}\t{len({m['genome_id'] for m in mem})}\t"
                     f"{max(m['size'] for m in mem)}\t{min(m['size'] for m in mem)}\t"
                     f"{';'.join(m['element'] for m in mem)}\n")
    by_set = collections.Counter(r["set"] for r in recs)
    print(f"{len(recs)} elements, {len(cl_members)} clusters, {sum(r['n_proteins'] for r in recs)} proteins; "
          + ", ".join(f"{k} {v}" for k, v in sorted(by_set.items())))


if __name__ == "__main__":
    main()
