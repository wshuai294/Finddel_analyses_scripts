#!/usr/bin/env python
"""Follow the insertion alleles of the parallel-target genes through the samples of every subject, read by read (shuai 2026-11-15).

Loci: every gene of release/infant_active_events_2026-11-15/parallel_targets.tsv in every genome where a same-strain insertion was
found (the discovery genome); window = the gene +- FLANK bp of that genome. Known alleles = the same-strain insertions of
events.tsv (position, inserted sequence).

  prep   <out dir>/windows.fa, loci.tsv, alleles.tsv, samples.tsv (every infant_* / asthma_* sample: subject, visit, fastq)
  (map   scripts/run_infant_allele_tracking_slurm.sh: all reads of one sample against windows.fa, minimap2 map-hifi, no secondary,
         soft clips kept (-Y); <out dir>/bam/<sample>.bam holds the mapped reads only)
  count  per sample, locus and read. An alignment segment is used at identity >= MIN_ID (signals.read_identity rule: I / D >= 50 bp
         left out). At a site p (the base before a known insertion):
           insertion read  an I operation >= MIN_INS bp, or a soft clip >= MIN_INS bp, whose reference position is within TOL bp of p;
                           its inserted / clipped bases are aligned into the known allele (edlib, infix) and the read is given to the
                           allele of the site group (alleles closer than TOL to each other) it matches best, at <= 10 % edits
           reference read  a segment covering p - 100 .. p + 100 with no I / D >= 50 bp and no clip in that span
         A read with a clip >= 100 bp inside the window but outside the target gene is dropped: another copy of a repeated gene.
         AF of an allele = its insertion reads / (reference reads + insertion reads of every allele of the site group).
         other insertions: I operations / clips >= MIN_INS bp inside the target gene and farther than TOL from every known allele,
         grouped by position (+- TOL); reported with their read count (insertions that Finddel did not report as same-strain
         records of this genome, or that exist only in another sample).
         window_insertion_sites.tsv: every I operation / clip >= MIN_INS bp of the window (gene and flanks, every read), the control for a landing
         preference of the element for the neighbourhood.
Output: tracking.tsv (locus x sample x allele), other_insertions.tsv, window_insertion_sites.tsv.
usage: python bench/infant_allele_tracking.py prep  <out dir>
       python bench/infant_allele_tracking.py count <out dir>     (env finddel)
"""
import collections
import csv
import os
import re
import sys

MODE, OUT = sys.argv[1], sys.argv[2]
ROOT = "/groups/banfield/projects/multienv/findel"
REL = f"{ROOT}/release/complete_indels_2026-11-11"
ACT = f"{ROOT}/release/infant_active_events_2026-11-15"
ENR = f"{ROOT}/release/infant_enrichment_2026-11-13"
FLANK, TOL, MIN_INS, MIN_ID = 3000, 20, 300, 0.98
TIPS_EXTRA = {"asthma_6": ("208075159", "1Mo"), "asthma_16": ("210173216", "1Mo"), "asthma_17": ("211245247", "12Mo")}
csv.field_size_limit(10 ** 9)


def tsv(fn):
    return csv.DictReader(open(fn), delimiter="\t")


def fasta(fn):
    name, seq = None, []
    for l in open(fn):
        if l[0] == ">":
            if name is not None:
                yield name, "".join(seq)
            name, seq = l[1:].split()[0], []
        else:
            seq.append(l.strip())
    if name is not None:
        yield name, "".join(seq)


def prep():
    os.makedirs(OUT, exist_ok=True)
    fams = {r["family"]: r for r in tsv(f"{ACT}/parallel_targets.tsv")}
    ev = [r for r in tsv(f"{ACT}/events.tsv") if r["target_family"] in fams]
    fam_of = {r["protein"]: r["family"] for r in tsv(f"{ENR}/work/families.tsv") if r["protein"].split("|")[0] in {e["genome_id"] for e in ev}}
    genes = collections.defaultdict(list)
    for r in tsv(f"{ENR}/work/genome_genes.tsv"):
        if r["protein"] in fam_of:
            genes[r["genome_id"]].append((int(r["start"]), int(r["end"]), r["strand"], fam_of[r["protein"]]))
    gfa = {r["genome_id"]: r["genome_fasta"] for r in tsv(f"{REL}/genomes.tsv")}
    seqs = dict(fasta(f"{REL}/complete_indels_ge500bp.fna"))
    loci, n = {}, 0
    with open(f"{OUT}/windows.fa", "w") as fw, open(f"{OUT}/loci.tsv", "w") as fl, open(f"{OUT}/alleles.tsv", "w") as fa:
        fl.write("locus\tfamily\tdescription\tgenome_id\tsubject\tvisit\tsample\ttax_species\twindow_start\tgene_start\tgene_end\tgene_strand\n")
        fa.write("locus\trecord_uid\tpos\telement_bp\tfindel_af\tfindel_support\ttransposase_pfam\tsequence\n")
        for e in sorted(ev, key=lambda e: (e["target_family"], e["genome_id"], int(e["start"]))):
            g = e["genome_id"]
            pos = int(e["start"]) if e["type"] == "INS" else int(e["start"]) - 1
            s, en, strand, _ = next(x for x in genes[g] if x[3] == e["target_family"] and x[0] <= pos < x[1])
            if (g, s) not in loci:
                G = "".join(x for _, x in fasta(gfa[g])).upper()
                w0 = max(s - FLANK, 1)
                n += 1
                loci[(g, s)] = (f"L{n:02d}", w0)
                fw.write(f">L{n:02d}\n{G[w0 - 1:min(en + FLANK, len(G))]}\n")
                fl.write("\t".join([f"L{n:02d}", e["target_family"], fams[e["target_family"]]["description"], g, e["subject"], e["visit"], e["sample"], e["tax_species"], str(w0),
                                    str(s - w0 + 1), str(en - w0 + 1), strand]) + "\n")
            loc, w0 = loci[(g, s)]
            seq = seqs.get(e["record_uid"]) or seqs[e["record_uid"] + "|inserted"]
            fa.write("\t".join([loc, e["record_uid"], str(pos - w0 + 1), e["element_bp"], e["af"], e["support"], e["transposase_pfam"], seq.upper()]) + "\n")
    with open(f"{OUT}/samples.tsv", "w") as fo:
        fo.write("sample\tcohort\tsubject\tvisit\tfastq\n")
        for r in tsv(f"{ROOT}/public/datasets.tsv"):
            m = re.match(r"NANO_(\d+)_(INF|MAT)(\d+)_(\d+)G1", r["runs"])
            t = re.match(r"TIPS_(\d+)_(\d+Mo)", r["runs"])
            if m:
                fo.write(f"{r['sample']}\tNICU\t{'NICU_' if m.group(2) == 'INF' else 'NICU_mother_'}{m.group(3)}\t{m.group(4)}\t{r['path']}\n")
            elif t or r["sample"] in TIPS_EXTRA:
                c, v = (t.group(1), t.group(2)) if t else TIPS_EXTRA[r["sample"]]
                fo.write(f"{r['sample']}\tTIPS\tTIPS_{c}\t{v}\t{r['path']}\n")
    print("loci", n, "alleles", len(ev))


def count():
    import edlib
    import pysam
    loci = {r["locus"]: r for r in tsv(f"{OUT}/loci.tsv")}
    alleles = collections.defaultdict(list)
    for r in tsv(f"{OUT}/alleles.tsv"):
        alleles[r["locus"]].append(dict(r, pos=int(r["pos"])))
    samples = list(tsv(f"{OUT}/samples.tsv"))

    def ident(aln):
        m = small = big = 0
        for op, n in aln.cigartuples:
            if op in (0, 7, 8):
                m += n
            elif op in (1, 2):
                if n >= 50:
                    big += n
                else:
                    small += n
        cols = m + small
        return (cols - max(aln.get_tag("NM") - small - big, 0) - small) / cols if cols else 0

    def events_of(aln):
        """[(reference position = base before, inserted / clipped bases, kind)] and the list of (ref start, ref end) blocks free of
        I / D >= 50 bp (window coordinates, 1-based)"""
        seq = aln.query_sequence
        out, blocks = [], []
        q, r = 0, aln.reference_start  # r = bases consumed = 1-based position of the last base placed
        b0 = r + 1
        ops = aln.cigartuples
        for i, (op, n) in enumerate(ops):
            if op in (0, 7, 8):
                q += n
                r += n
            elif op == 1:
                if n >= 50:
                    blocks.append((b0, r))
                    b0 = r + 1
                    if n >= MIN_INS:
                        out.append((r, seq[q:q + n], "I"))
                q += n
            elif op == 2:
                if n >= 50:
                    blocks.append((b0, r))
                    b0 = r + n + 1
                r += n
            elif op == 4:
                if n >= MIN_INS:
                    out.append((r, seq[q:q + n], "clipL" if i == 0 else "clipR"))
                q += n
        blocks.append((b0, r))
        return out, blocks

    def match(bases, kind, a):
        """edit share of the read's bases against the allele: an I operation whole against whole, a clip as a prefix (clipR) or a
        suffix (clipL) of the insertion followed / preceded by anything"""
        ins = a["sequence"]
        if kind == "I":
            if abs(len(bases) - len(ins)) > 0.1 * len(ins):
                return 1.0
            return edlib.align(bases, ins, mode="NW", task="distance")["editDistance"] / len(ins)
        n = min(len(bases), len(ins), 600)
        x, y = (bases[:n], ins[:n]) if kind == "clipR" else (bases[-n:], ins[-n:])
        return edlib.align(x, y, mode="NW", task="distance")["editDistance"] / n

    # IS library: the inserted sequences of the same-strain insertions <= 3 kb that carry a transposase, and the known alleles of
    # the loci <= 3 kb; near-identical sequences (<= 5 % edits, either orientation) kept once
    comp = str.maketrans("ACGT", "TGCA")
    lib = []
    cand = [(r["record_uid"], r["sequence"]) for v in alleles.values() for r in v if len(r["sequence"]) <= 3000]
    want = {r["record_uid"] for r in tsv(f"{ACT}/events.tsv") if r["transposase_pfam"] and int(r["element_bp"]) <= 3000 and r["type"] == "INS"}
    cand += [(n, q.upper()) for n, q in fasta(f"{REL}/complete_indels_ge500bp.fna") if n in want]
    def near(q, x):
        if abs(len(q) - len(x)) > 0.05 * len(x):
            return False
        k = int(0.05 * len(x))
        return edlib.align(q, x, mode="NW", task="distance", k=k)["editDistance"] >= 0 or edlib.align(q[::-1].translate(comp), x, mode="NW", task="distance", k=k)["editDistance"] >= 0

    for n, q in sorted(cand, key=lambda x: -len(x[1])):
        if not any(near(q, x) for _, x in lib):
            lib.append((n, q))
    ends = [(n, o[:500], o[-500:], len(q)) for n, q in lib for o in (q, q[::-1].translate(comp))]
    print("IS library", len(lib), "of", len(cand))

    def is_like(bases, kind):
        """does the inserted / clipped sequence start (clipR, I) or end (clipL, I) like an element of the IS library? -> name or ''"""
        if kind in ("I", "clipR"):
            q = bases[15:215]
            for n, head, tail, ln in ends:
                if kind == "I" and abs(len(bases) - ln) > 0.15 * ln:
                    continue
                if edlib.align(q, head, mode="HW", task="distance", k=20)["editDistance"] >= 0:
                    return n
        else:
            q = bases[-215:-15]
            for n, head, tail, ln in ends:
                if edlib.align(q, tail, mode="HW", task="distance", k=20)["editDistance"] >= 0:
                    return n
        return ""

    rows, others, wsites = [], [], []
    for s in samples:
        bam = f"{OUT}/bam/{s['sample']}.bam"
        if not os.path.exists(bam):
            continue
        b = pysam.AlignmentFile(bam)
        for loc, L in loci.items():
            gs, ge = int(L["gene_start"]), int(L["gene_end"])
            reads = collections.defaultdict(lambda: ([], []))
            wlen = b.get_reference_length(loc)
            foreign = set()
            for aln in b.fetch(loc):
                if aln.is_secondary or aln.query_sequence is None or ident(aln) < MIN_ID or aln.reference_length < 500:
                    continue
                # a clip >= 100 bp inside the window and outside the target gene: the read belongs to another copy of a repeated
                # sequence (an IS gene has many copies) or to another arrangement of the flank; it is no evidence at this locus
                for (op, n), p in ((aln.cigartuples[0], aln.reference_start), (aln.cigartuples[-1], aln.reference_end)):
                    if op in (4, 5) and n >= 100 and 50 < p < wlen - 50 and not gs - TOL <= p <= ge + TOL:
                        foreign.add(aln.query_name)
                ev, blocks = events_of(aln)
                reads[aln.query_name][0].extend(ev)
                reads[aln.query_name][1].extend(blocks)
            wi = collections.defaultdict(set)  # control: every I operation / clip >= MIN_INS of the window, before the foreign-read rule
            wis = collections.defaultdict(set)  # ... and the reads among them whose inserted / clipped bases match the IS library
            for name, (ev, blocks) in reads.items():
                for p, bases, k in ev:
                    if 100 < p < wlen - 100:
                        wi[p].add(name)
                        if is_like(bases, k):
                            wis[p].add(name)
            for name in foreign:
                reads.pop(name, None)
            known = sorted(alleles[loc], key=lambda a: a["pos"])
            groups = []  # site groups: alleles closer than TOL
            for a in known:
                if groups and a["pos"] - groups[-1][-1]["pos"] <= TOL:
                    groups[-1].append(a)
                else:
                    groups.append([a])
            for grp in groups:
                lo, hi = grp[0]["pos"], grp[-1]["pos"]
                n_ref, n_ins, n_unassigned = 0, collections.Counter(), 0
                for name, (ev, blocks) in reads.items():
                    near = [(p, bases, k) for p, bases, k in ev if lo - TOL <= p <= hi + TOL]
                    if near:
                        best = min(((match(bases, k, a), abs(p - a["pos"]), a["record_uid"]) for p, bases, k in near for a in grp))
                        if best[0] <= 0.10:
                            n_ins[best[2]] += 1
                        else:
                            n_unassigned += 1
                    elif any(x <= lo - 100 and y >= hi + 100 for x, y in blocks):
                        n_ref += 1
                tot = n_ref + sum(n_ins.values()) + n_unassigned
                for a in grp:
                    rows.append(dict(locus=loc, description=L["description"], tax_species=L["tax_species"], discovery_genome=L["genome_id"], discovery_subject=L["subject"],
                                     discovery_sample=L["sample"], sample=s["sample"], subject=s["subject"], visit=s["visit"], same_subject=int(s["subject"] == L["subject"]),
                                     record_uid=a["record_uid"], pos=a["pos"], findel_af=a["findel_af"], insertion_reads=n_ins[a["record_uid"]], reference_reads=n_ref,
                                     other_insertion_reads_at_site=sum(n_ins.values()) - n_ins[a["record_uid"]] + n_unassigned, reads_at_site=tot,
                                     af=f"{n_ins[a['record_uid']] / tot:.4f}" if tot else ""))
            # control for a local landing preference: the insertion sites of the whole window, in the gene or in its flanks
            cl = []
            for p in sorted(wi):
                if cl and p - cl[-1][0][-1] <= TOL:
                    cl[-1][0].append(p)
                    cl[-1][1].update(wi[p])
                    cl[-1][2].update(wis.get(p, ()))
                else:
                    cl.append(([p], set(wi[p]), set(wis.get(p, ()))))
            for ps, names, isn in cl:
                wsites.append(dict(locus=loc, description=L["description"], tax_species=L["tax_species"], sample=s["sample"], subject=s["subject"], visit=s["visit"],
                                   pos=ps[len(ps) // 2], in_gene=int(gs <= ps[0] < ge), reads=len(names), is_reads=len(isn),
                                   codon=((ps[0] - gs + 1) // 3 if L["gene_strand"] == "+" else (ge - ps[0]) // 3) if gs <= ps[0] < ge else "", gene_bp=ge - gs + 1, flank_bp=wlen - 200 - (ge - gs + 1)))
            # other insertions inside the gene
            oth = collections.defaultdict(set)
            for name, (ev, blocks) in reads.items():
                for p, bases, k in ev:
                    if gs <= p < ge and all(abs(p - a["pos"]) > TOL for a in known):
                        oth[p].add(name)
            pos = sorted(oth)
            merged = []
            for p in pos:
                if merged and p - merged[-1][0][-1] <= TOL:
                    merged[-1][0].append(p)
                    merged[-1][1].update(oth[p])
                else:
                    merged.append(([p], set(oth[p])))
            span = sum(1 for name, (ev, blocks) in reads.items() if any(x <= (gs + ge) // 2 - 100 and y >= (gs + ge) // 2 + 100 for x, y in blocks))
            for ps, names in merged:
                others.append(dict(locus=loc, description=L["description"], tax_species=L["tax_species"], discovery_subject=L["subject"], sample=s["sample"], subject=s["subject"],
                                   visit=s["visit"], pos=ps[len(ps) // 2], codon=(ps[0] - gs + 1) // 3 if L["gene_strand"] == "+" else (ge - ps[0]) // 3, reads=len(names),
                                   reference_reads_gene_middle=span))
    for fn, table in (("tracking.tsv", rows), ("other_insertions.tsv", others), ("window_insertion_sites.tsv", wsites)):
        with open(f"{OUT}/{fn}", "w") as fo:
            if table:
                w = csv.DictWriter(fo, list(table[0]), delimiter="\t")
                w.writeheader()
                w.writerows(table)
    print("rows", len(rows), "other insertion sites", len(others))


if MODE == "prep":
    prep()
elif MODE == "count":
    count()
