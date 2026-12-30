"""The Sacchari/ hand-off folder of the curated CPR round (shuai 2026-11-07, simplified): one folder per curated genome
with the genome FASTA, the source sample's BAM, a VCF of the InDels (>= MIN_BP, complete INS / DEL / REP) that Finddel
detected on this genome in ANY of the 30 RES samples (cross-sample arm, min support 2) and that the source sample's own
reads support with AT LEAST ONE read, and GFF3 files of GENE annotation only (the round's bakta + geNomad annotation of
the InDel sequences, summary/<tag>/annot_all_xs: genes of deleted segments on genome coordinates in <gid>.genes.gff3,
genes of inserted sequences on the inserts in <gid>.inserts.gff3 + .fa; every gene labelled "[tags] product | Pfam: ...").
Nothing is re-run: the one-read evidence is counted in the source BAM (a read clipped >= CLIP bp within +-JUNC bp of a
breakpoint, a deletion operation covering >= 80 % of a deleted span, or an insertion operation >= 500 bp at an INS
point). A site = records of one element (bench/curated_cpr_elements.py) in one 2 kb bin over all samples; the VCF
record is the representative record's line (most supporting reads) with INFO added: SRC_SAMPLE, SRC_READS,
SRC_SPANNING, N_SAMPLES, SAMPLES, MAX_AF, ELEMENT, SV_CLASS, MOBILITY_EDGE, GENES, MOBILITY_GENES, FOUND_IN. The VCF records are also written as <gid>.<source>.indels.gff3 (Geneious imports a GFF with the folder, a VCF only onto a
selected sequence). Sites the source sample does not support are listed in <gid>.sites_without_source_reads.txt. Coordinates 1-based.
With --single-run <run dir> (--single-label ms1): the single-sample run's full VCF (all records, BND included) of every
genome x source pair is copied in as <gid>.<source>.<label>.finddel.vcf and written as <gid>.<source>.<label>.finddel.gff3
(one feature per record: INS = the base before the insertion, DEL / REP / INV = POS+1..END, BND = 1 bp at the breakpoint;
Name = "<type> <size> kb, support N, AF x, FILTER").
usage: python bench/curated_cpr_handoff.py [--tag 2026-11-06_50c1fe7] [--min-bp 500] [--out $C/Sacchari] [--single-run <dir>]"""
import argparse, collections, csv, os, re, shutil, subprocess
import pysam
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import annotation_prefix, find_vcf

ap = argparse.ArgumentParser()
ap.add_argument("--root", default="/groups/banfield/projects/multienv/findel/curated_cpr")
ap.add_argument("--tag", default="2026-11-06_50c1fe7"); ap.add_argument("--min-bp", type=int, default=500)
ap.add_argument("--clip", type=int, default=200, help="a clipped tail of at least this many bases is a junction read")
ap.add_argument("--junc", type=int, default=30, help="a breakpoint matches within this many bp")
ap.add_argument("--out", default=None)
ap.add_argument("--single-run", default=None, help="a single-sample run folder ($C/runs/<tag>): its VCF of each genome x source pair is copied into Sacchari/<gid>/ as <gid>.<source>.<label>.finddel.vcf and written as a GFF too")
ap.add_argument("--single-label", default="ms1")
a = ap.parse_args(); C = a.root; S = f"{C}/summary/{a.tag}"; A = f"{S}/annot_all_xs"; OUT = a.out or f"{C}/Sacchari"
RUN = f"{C}/runs/{a.tag}_xs"; MOBILITY = {"integrase", "transposase", "t4ss"}

def rd_tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
def esc(s): return re.sub(r"[;=&\t\n%]", lambda m: "%%%02X" % ord(m.group()), str(s))
def vesc(s): return re.sub(r"[;=\s,]", "_", str(s))          # VCF INFO value: no ; = , or whitespace
def read_fasta(p):
    d, k = {}, None
    for l in open(p):
        if l[0] == ">": k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
def gene_name(g):
    tg = g["tags"].replace(";", ",") if g["tags"] else ""
    prod = re.sub(r"^\((?:pseudo|partial|5' truncated|3' truncated)\) ", "", g["product"])
    return (f"[{tg}] " if tg else "") + prod + (f" | Pfam: {g['pfam'].replace(';', ', ')}" if g["pfam"] else "")
def gene_attrs(g, gid_, parent=None):
    at = [("ID", gid_), ("Name", gene_name(g)), ("product", g["product"]), ("pfam", g["pfam"].replace(";", ",")),
          ("tags", g["tags"].replace(";", ",")), ("mobility", "yes" if set(g["tags"].split(";")) & MOBILITY else "no")]
    if parent: at.insert(1, ("Parent", parent))
    if g.get("locus_tag"): at.append(("locus_tag", g["locus_tag"]))
    return ";".join(f"{k}={esc(v)}" for k, v in at if v != "")
def parts(st, en, L):   # bakta can wrap a gene around the end of a sequence (start > end): two parts
    return [(st, en)] if st <= en else [(st, L), (1, en)]

genomes = rd_tsv(f"{C}/genomes.tsv"); events = rd_tsv(f"{S}/events_xs.tsv")
ann = {r["sv_id"]: r for r in rd_tsv(f"{A}/sv_annotation.tsv")}
genes = collections.defaultdict(list)
for g in rd_tsv(f"{A}/sv_genes.tsv"): genes[g["sv_id"]].append(g)
element_of = {m["record"]: m["element"] for m in rd_tsv(f"{A}/members.tsv")}
seqs = read_fasta(f"{A}/work/{annotation_prefix(A + '/work')}.fna")
vcf_lines = {}
def vcf_line(gid, smp, rid):
    key = (gid, smp)
    if key not in vcf_lines:
        vcf_lines[key] = {l.split("\t", 3)[2]: l.rstrip("\n") for l in open(find_vcf(f"{RUN}/{gid}/{smp}/{smp}")) if l[0] != "#"}
    return vcf_lines[key][rid]

def source_support(bam, ctg, typ, pos, end, insert):
    """Source-BAM reads carrying THIS allele's junction, and reads spanning POS on the reference.
    DEL: a deletion operation covering >= 80 % of POS+1..END, or a read clipped at one breakpoint whose supplementary
    alignment (SA) re-enters the reference at the other (a split read over the deletion). INS / REP: a read clipped
    >= CLIP bp at a breakpoint, or carrying an insertion operation >= 500 bp at POS, whose clipped / inserted bases
    align to the inserted sequence (mappy, >= 200 matching bases); a clip alone is not enough because the island
    breakpoints are shared by several alleles."""
    import mappy
    bps = [pos] if typ == "INS" else [pos, end]
    al = mappy.Aligner(seq=insert, preset="map-hifi") if insert and typ in ("INS", "REP") else None
    def fits(piece):
        if al is None or len(piece) < 200: return False
        return any(h.mlen >= 200 for h in al.map(piece))
    def sa_reenters(r, left_clip):
        if not r.has_tag("SA"): return False
        for sa in r.get_tag("SA").rstrip(";").split(";"):
            f = sa.split(","); c, p, strand, cig = f[0], int(f[1]), f[2], f[3]
            if c != ctg or strand != ("-" if r.is_reverse else "+"): continue
            L = sum(int(n) for n, op in re.findall(r"(\d+)([MDN=X])", cig))
            if not left_clip and abs(p - (end + 1)) <= a.junc: return True          # right clip at POS, SA starts after END
            if left_clip and abs(p + L - 1 - pos) <= a.junc: return True            # left clip at END+1, SA ends at POS
        return False
    junction, spanning = set(), 0
    for r in bam.fetch(ctg, max(0, min(bps) - a.junc - 2), max(bps) + a.junc + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or not r.cigartuples: continue
        cig = r.cigartuples; rs, re_ = r.reference_start + 1, r.reference_end; q = r.query_sequence or ""
        hit = False
        if cig[0][0] == 4 and cig[0][1] >= a.clip and any(abs(rs - (b + 1)) <= a.junc for b in bps):
            hit = fits(q[:cig[0][1]]) if typ != "DEL" else sa_reenters(r, True)
        if not hit and cig[-1][0] == 4 and cig[-1][1] >= a.clip and any(abs(re_ - b) <= a.junc for b in bps):
            hit = fits(q[len(q) - cig[-1][1]:]) if typ != "DEL" else sa_reenters(r, False)
        if not hit:
            p, qp = rs, 0
            for op, n in cig:
                if op in (0, 7, 8): p += n; qp += n
                elif op == 2:
                    if typ == "DEL" and abs(p - (pos + 1)) <= a.junc and n >= 0.8 * (end - pos): hit = True
                    p += n
                elif op == 1:
                    if typ in ("INS", "REP") and n >= 500 and abs(p - 1 - pos) <= a.junc and fits(q[qp:qp + n]): hit = True
                    qp += n
                elif op == 4: qp += n
                elif op == 3: p += n
        if hit: junction.add(r.query_name)
        elif rs <= pos - 200 and re_ >= pos + 200: spanning += 1
    return len(junction), spanning

INFO_DEFS = [("SRC_SAMPLE", "String", "the source sample of this genome (its BAM is beside this file)"),
             ("SRC_READS", "Integer", "source-sample reads carrying THIS allele: DEL = a deletion operation over >= 80 %% of the span or a split read (SA) from one breakpoint to the other; INS / REP = a read clipped >= CLIP bp within JUNC bp of a breakpoint, or with an insertion operation >= 500 bp at POS, whose clipped / inserted bases align to the inserted sequence (>= 200 matching bases); every record here has >= 1"),
             ("SRC_SPANNING", "Integer", "source-sample reads spanning POS on the reference (>= 200 bp placed on each side, not a junction read)"),
             ("N_SAMPLES", "Integer", "RES samples (of 30) with a complete record of this site in the cross-sample arm"),
             ("SAMPLES", "String", "those samples with the AF of their record"), ("MAX_AF", "Float", "highest AF over the samples"),
             ("ELEMENT", "String", "element id of summary/<tag>/annot_all_xs/elements.tsv (one sequence across references, samples and record types)"),
             ("SV_CLASS", "String", "finddel annotate class of the element (bakta + geNomad)"), ("MOBILITY_EDGE", "String", "integrase / transposase at an element boundary (start / end / none)"),
             ("N_GENES", "Integer", "genes on the inserted (INS / REP) or deleted (DEL) sequence"), ("GENES", "String", "their bakta products with tags, | separated"),
             ("MOBILITY_GENES", "String", "genes tagged integrase / transposase / t4ss"), ("FOUND_IN", "String", "the sample whose record this line is (most supporting reads)"),
             ("SOURCE_RECORD", "String", "that record's id in the round")]


def vcf_to_gff(vcf, gff, ctg, glen, note):
    """Every record of a Finddel VCF as one GFF3 feature (for Geneious, which imports a GFF with a folder)."""
    n = 0
    with open(gff, "w") as out:
        out.write(f"##gff-version 3\n##sequence-region {ctg} 1 {glen}\n# {note}\n")
        for l in open(vcf):
            if l[0] == "#": continue
            f = l.rstrip("\n").split("\t"); info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
            typ = info.get("SVTYPE", "?"); pos = int(f[1]); end = int(info.get("END", pos))
            size = max(abs(int(info.get("SVLEN", "0") or 0)), int(info.get("INSLEN", "0") or 0))
            if typ == "BND": size = len(f[4]) - 1; fs, fe, kind = pos, pos, "breakend"
            elif typ == "INS": fs, fe, kind = pos, pos, "insertion"
            else: fs, fe, kind = pos + 1, max(end, pos + 1), {"DEL": "deletion", "REP": "substitution", "INV": "inversion", "DUP": "duplication"}.get(typ.split(":")[0], typ.lower())
            name = f"{typ} {size/1000:.1f} kb, support {info.get('SUPPORT', '?')}, AF {info.get('AF', '?')}, {f[6]}"
            keep = [("ID", f[2]), ("Name", name), ("svtype", typ), ("size_bp", size), ("filter", f[6])] + \
                   [(k.lower(), info[k]) for k in ("SVLEN", "INSLEN", "END", "SUPPORT", "SUPPORT_L", "SUPPORT_R", "SPANNING", "AF", "ID_MEDIAN", "ID_MIN", "CROSS_SAMPLE", "CIRC_STATUS") if k in info] + \
                   [("status", info["STATUS"][:300])] * ("STATUS" in info)
            out.write(f"{ctg}\tfinddel\t{kind}\t{fs}\t{fe}\t.\t.\t.\t" + ";".join(f"{k}={esc(v)}" for k, v in keep) + "\n"); n += 1
    return n

os.makedirs(OUT, exist_ok=True); summary = []
for G in genomes:
    gid, ctg, glen, src = G["genome_id"], G["contig"], int(G["length"]), G["source_sample"]
    D = f"{OUT}/{gid}"; os.makedirs(D, exist_ok=True)
    for old in ("indels.gff3", "records.txt", "records.tsv"):   # the first layout
        p = f"{D}/{gid}.{old}"; os.path.exists(p) and os.remove(p)
    fa = f"{D}/{gid}.fa"
    if not os.path.exists(fa): shutil.copy(G["fasta"], fa)   # no .fai either: only files Geneious imports
    bam_path = f"{D}/{gid}.{src}.nc.bam"
    if not os.path.exists(bam_path): shutil.copy(f"{C}/bams/{gid}/{src}/{gid}.nc.bam", bam_path)   # no .bai: Geneious indexes itself (shuai 2026-11-07)
    bam = pysam.AlignmentFile(bam_path, index_filename=f"{C}/bams/{gid}/{src}/{gid}.nc.bam.bai")
    recs = []
    for e in events:
        if e["genome_id"] != gid or e["complete"] not in ("1", "True", "true") or e["type"] not in ("INS", "DEL", "REP"): continue
        if int(e["event_bp"]) < a.min_bp: continue
        sv_id = f"{gid}_{e['sample'].replace('_MG_PACBIO', '')}_{e['id']}"
        e = dict(e); e["sv_id"] = sv_id; e["element"] = element_of.get(sv_id, ""); recs.append(e)
    sites = collections.defaultdict(list)
    for e in recs: sites[(e["element"], e["type"], int(e["pos"]) // 2000)].append(e)
    kept, dropped, gff, ins_fa, ins_gff, indel_gff, n_one = [], [], [], [], [], [], 0
    for key, mem in sites.items():
        rep = max(mem, key=lambda e: (int(e["support"] or 0), float(e["af"] or 0)))
        line = vcf_line(gid, rep["sample"], rep["id"]); f = line.split("\t")
        info = dict(x.split("=", 1) if "=" in x else (x, True) for x in f[7].split(";"))
        pos = int(f[1]); typ = rep["type"]; end = int(info.get("END", pos))
        nj, nsp = source_support(bam, ctg, typ, pos, end, seqs.get(rep["sv_id"], ""))
        r = ann.get(rep["sv_id"], {}); gl = genes.get(rep["sv_id"], [])
        mob = [g for g in gl if set(g["tags"].split(";")) & MOBILITY]
        sid = f"{rep['element'] or 'noel'}_{typ}_{pos}"
        row = dict(id=sid, pos=pos, end=end, typ=typ, size=int(rep["event_bp"]), element=rep["element"], n_samples=len(mem), src_reads=nj, src_span=nsp,
                   max_af=max(float(e["af"] or 0) for e in mem), sv_class=r.get("sv_class", ""), found_in=rep["sample"].replace("_MG_PACBIO", ""))
        if nj == 0: dropped.append(row); continue
        n_one += nj == 1
        samples = sorted(mem, key=lambda e: e["sample"])
        add = [("SRC_SAMPLE", src.replace("_MG_PACBIO", "")), ("SRC_READS", nj), ("SRC_SPANNING", nsp), ("N_SAMPLES", len(mem)),
               ("SAMPLES", ",".join(f"{e['sample'].replace('_MG_PACBIO', '')}:{e['af']}" for e in samples)), ("MAX_AF", row["max_af"]),
               ("ELEMENT", rep["element"] or "."), ("SV_CLASS", r.get("sv_class", ".")), ("MOBILITY_EDGE", r.get("mobility_edge") or "none"),
               ("N_GENES", len(gl)), ("GENES", "|".join(vesc(gene_name(g)) for g in gl) or "."),
               ("MOBILITY_GENES", "|".join(vesc(gene_name(g)) for g in mob) or "."), ("FOUND_IN", row["found_in"]), ("SOURCE_RECORD", rep["sv_id"])]
        f[2] = sid; f[7] = f[7] + ";" + ";".join(f"{k}={v}" for k, v in add)
        kept.append((pos, "\t".join(f[:8])))
        # the same site as a GFF feature (Geneious imports a GFF with a folder, a VCF only onto a selected sequence)
        fs, fe = (pos, pos) if typ == "INS" else (pos + 1, end)
        gat = [("ID", sid), ("Name", f"{rep['element'] or 'noel'} {typ} {int(rep['event_bp'])/1000:.1f} kb, {nj} source read{'s' if nj != 1 else ''}, {len(mem)} sample{'s' if len(mem) != 1 else ''}" + (f", {r.get('sv_class')}" if r.get("sv_class") else "")),
               ("svtype", typ), ("size_bp", rep["event_bp"]), ("ins_bp", info.get("INSLEN", 0) if typ != "DEL" else 0), ("del_bp", (end - pos) if typ != "INS" else 0),
               ("element", rep["element"]), ("sv_class", r.get("sv_class", "")), ("mobility_edge", r.get("mobility_edge") or "none"), ("src_reads", nj), ("src_spanning", nsp),
               ("n_samples", len(mem)), ("samples", " ".join(f"{e['sample'].replace('_MG_PACBIO', '')}:{e['af']}" for e in samples)), ("max_af", row["max_af"]),
               ("filter", f[6]), ("found_in", row["found_in"]), ("mobility_genes", "; ".join(gene_name(g) for g in mob) or "none"), ("genes", "; ".join(gene_name(g) for g in gl)[:1500])]
        indel_gff.append((fs, f"{ctg}\tfinddel\t{'insertion' if typ == 'INS' else 'deletion' if typ == 'DEL' else 'substitution'}\t{fs}\t{fe}\t.\t.\t.\t" + ";".join(f"{k}={esc(v)}" for k, v in gat if v != "")))
        # genes: deleted segment -> genome coordinates; insert -> inserts.fa / inserts.gff3
        if typ == "DEL":
            for k, g in enumerate(gl, 1):
                pp = parts(int(g["start"]), int(g["end"]), end - pos)
                for j, (st, en) in enumerate(pp):
                    gff.append((pos + st, f"{ctg}\tbakta\t{'gene' if g['feature_type'] == 'cds' else g['feature_type']}\t{pos + st}\t{pos + en}\t.\t{g['strand']}\t.\t"
                                + gene_attrs(g, f"{sid}.g{k}" + ("" if len(pp) == 1 else f".{'ab'[j]}")) + f";indel={sid}"))
        elif seqs.get(rep["sv_id"]):
            seq = seqs[rep["sv_id"]]; ins_id = f"{sid}.insert"
            ins_fa.append(f">{ins_id} {rep['element']} {typ} at {pos} {len(seq)} bp\n" + "\n".join(seq[i:i + 100] for i in range(0, len(seq), 100)) + "\n")
            ins_gff.append(f"##sequence-region {ins_id} 1 {len(seq)}\n")
            for k, g in enumerate(gl, 1):
                pp = parts(int(g["start"]), int(g["end"]), len(seq))
                for j, (st, en) in enumerate(pp):
                    ins_gff.append(f"{ins_id}\tbakta\t{'gene' if g['feature_type'] == 'cds' else g['feature_type']}\t{st}\t{en}\t.\t{g['strand']}\t.\t"
                                   + gene_attrs(g, f"{sid}.i{k}" + ("" if len(pp) == 1 else f".{'ab'[j]}")) + f";indel={sid}\n")
    kept.sort(); gff.sort()
    with open(f"{D}/{gid}.{src}.indels.vcf", "w") as out:
        hdr = [l.rstrip("\n") for l in open(find_vcf(f"{RUN}/{gid}/{src}/{src}")) if l.startswith("##") and not l.startswith("##contig")]
        out.write("\n".join(hdr) + f"\n##contig=<ID={ctg},length={glen}>\n")
        for k, t, d in INFO_DEFS: out.write(f'##INFO=<ID={k},Number=1,Type={t},Description="{d.replace("CLIP", str(a.clip)).replace("JUNC", str(a.junc)).replace("%%", "%")}">\n')
        out.write(f"##Sacchari_handoff=population InDel sites >= {a.min_bp} bp of the curated CPR round {a.tag} (30 RES samples, cross-sample arm, min support 2) that the source sample {src} supports with >= 1 read; "
                  f"REF / ALT / INFO before SRC_SAMPLE are the FOUND_IN sample's record\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, l in kept: out.write(l + "\n")
    indel_gff.sort()
    with open(f"{D}/{gid}.{src}.indels.gff3", "w") as out:
        out.write(f"##gff-version 3\n##sequence-region {ctg} 1 {glen}\n# the records of {gid}.{src}.indels.vcf as features (same IDs): insertion = the base before the insertion (VCF POS), deletion / substitution = the removed bases POS+1..END; attributes = the VCF INFO\n")
        for _, l in indel_gff: out.write(l + "\n")
    with open(f"{D}/{gid}.genes.gff3", "w") as out:
        out.write(f"##gff-version 3\n##sequence-region {ctg} 1 {glen}\n# genes of the DELETED segments of {gid}.{src}.indels.vcf on genome coordinates (bakta, the round's annotation; Name = [tags] product | Pfam: domains; indel = the VCF record); genes of inserted sequences: {gid}.inserts.gff3 on {gid}.inserts.fa\n")
        for _, l in gff: out.write(l + "\n")
    with open(f"{D}/{gid}.inserts.fa", "w") as out: out.writelines(ins_fa)
    with open(f"{D}/{gid}.inserts.gff3", "w") as out: out.write("##gff-version 3\n"); out.writelines(ins_gff)
    with open(f"{D}/{gid}.sites_without_source_reads.txt", "w") as out:
        out.write("id\tpos\tend\ttype\tsize_bp\telement\tn_samples\tmax_af\tsv_class\tfound_in\n")
        for r in sorted(dropped, key=lambda r: r["pos"]): out.write("\t".join(str(r[k]) for k in ("id", "pos", "end", "typ", "size", "element", "n_samples", "max_af", "sv_class", "found_in")) + "\n")
    if a.single_run:
        sv = find_vcf(f"{a.single_run}/{gid}/{src}/{src}")
        if os.path.exists(sv):
            dst = f"{D}/{gid}.{src}.{a.single_label}.finddel.vcf"; shutil.copy(sv, dst)
            nr = vcf_to_gff(dst, f"{D}/{gid}.{src}.{a.single_label}.finddel.gff3", ctg, glen,
                            f"every record of {os.path.basename(dst)} ({os.path.basename(a.single_run)}: {gid} x its source sample alone, own pool, min support 1, identity 0.98; BND = one-sided tail at the breakpoint, LOWER_BOUND = the assembled part only)")
            print(f"  {gid}: single-sample VCF {nr} records -> {a.single_label}.finddel.vcf / .gff3")
        else: print(f"  {gid}: no single-sample VCF at {sv}")
    n_src_vcf = len({(e["element"], e["type"], int(e["pos"]) // 2000) for e in recs if e["sample"] == src})
    summary.append((gid, src, len(sites), len(kept), n_one, len(dropped), n_src_vcf, len(gff), len(ins_fa)))
    print(f"{gid}: {len(sites)} population sites -> {len(kept)} with >= 1 source read ({n_one} with exactly 1; {len(dropped)} without; {n_src_vcf} were records of the source sample's own VCF); {len(gff)} deleted-segment genes, {len(ins_fa)} inserts")
with open(f"{OUT}/summary.txt", "w") as fh:
    fh.write("genome_id\tsource_sample\tpopulation_sites\tsites_with_source_reads\tsites_with_one_read\tsites_without\tsites_in_source_vcf\tdeleted_genes\tinserts\n")
    for row in summary: fh.write("\t".join(str(x) for x in row) + "\n")
