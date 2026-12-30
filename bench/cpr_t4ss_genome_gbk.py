#!/usr/bin/env python
"""Whole-genome GenBank files of the CPR genomes that host the LSR elements with T4SS genes (shuai 2026-11-18, for
Guillermo's question about the chromosomal T4SS cluster of those genomes, "from dnaA to virD4": "get the gbk files of
these cpr genomes, in a folder zipped").

Genomes = the genomes of <t4ss dir>/gbk_lsr_t4ss/index.txt (bench/lsr_t4ss_gbk.py; 30 elements, 20 genomes).
Annotation = bakta (complete circular genome) + hmmsearch --cut_ga against the full Pfam 36, both from
scripts/run_curated_genome_annot_slurm.sh with C=<annot dir> (<annot dir>/annot_genomes/<genome>/). Coordinates are
the genome's own (1-based, the contig as assembled, NOT rotated), the same as in the Finddel VCF.
Added to bakta's features:
  CDS    the T4SS role of bench/cpr_t4ss_lsr.py (<t4ss dir>/t4ss_genes.tsv: VirB4, T4CP = VirD4-like, relaxase, MPF),
         matched to the bakta CDS by strand and overlap (>= 0.8 of the shorter); the role becomes the product, bakta's
         product goes to the note. Pfam T4SS_pilin-only genes (pilin_like, six per CPR genome) keep bakta's product.
         LSR genes (<t4ss dir>/lsr_genes.tsv) the same. A role gene without a bakta CDS is added from its pyrodigal
         coordinates (bakta drops a CDS that overlaps a tRNA gene, which removes LSR genes at tRNA sites). Every CDS
         note lists its Pfam 36 families.
  misc_feature  the T4SS loci (<t4ss dir>/t4ss_loci.tsv; MPF locus = holds a virb4) and the Finddel records whose
         element carries T4SS genes, with the element's file name (DEL / REP: the interval removed in the other
         allele; INS: the site, the inserted sequence is not part of this genome sequence). The other complete
         records of the genome (420 in the 20 genomes, 206 of them in susan_3706_C) are counted in the index only; a
         T4SS locus inside any DEL / REP record says so.
An allele file (optional table <annot dir>/alleles/genomes.tsv: genome_id, contig, length, fasta, base_genome,
record_uid, insert_after, insert_bp; annotated by the same wrapper with C=<annot dir>/alleles) is a genome with the
inserted sequence of one INS record placed at its site: the assembled contig of susan_3589_C has neither dnaA nor a
VirB4 locus, both are on the 81.8 kb insertion INS_16_a1 (allele fraction 0.43). Its genes take the roles of the base
genome (coordinates after the site shifted) and, on the inserted segment, the roles of the element's genes
(<t4ss dir>/elements_t4ss.tsv, coordinates of <sides dir>/context_genes.tsv) and the LSR rule of
bench/lsr_t4ss_gbk.py (Resolvase + Recombinase, or a Resolvase protein >= 350 aa).
Writes <out dir>/<genome>.gbk and index.txt (tab-separated; .txt for Geneious): dnaA, oriC, the VirB4 loci with
their distance to dnaA and whether a T4CP is in the locus, the T4CP genes, the records.
usage (env sv_bench): python bench/cpr_t4ss_genome_gbk.py <annot dir> <t4ss dir> <release dir> <out dir> [<sides dir>]
"""
import collections
import csv
import os
import re
import sys

from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature

AD, TD, REL, OUT = sys.argv[1:5]
SD = sys.argv[5] if len(sys.argv) > 5 else None
ROLE = {"virb4": "VirB4 (T4SS ATPase)", "t4cp": "T4CP (type IV coupling protein, VirD4-like)", "relaxase": "relaxase",
        "relaxase_like": "relaxase-like (Replic_Relax)", "mpf": "T4SS mating-pair formation protein", "pilin_like": "T4SS pilin-like"}
csv.field_size_limit(10 ** 9)
os.makedirs(OUT, exist_ok=True)


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def by_genome(rows):
    d = collections.defaultdict(list)
    for r in rows:
        d[r["genome"] if "genome" in r else r["genome_id"]].append(r)
    return d


def span(s, e, n):
    """1-based closed interval -> a location; begin > end = an interval across the contig origin"""
    return FeatureLocation(s - 1, e, 1) if s <= e else CompoundLocation([FeatureLocation(s - 1, n, 1), FeatureLocation(0, e, 1)])


def circ_dist(a, b, n):
    """bp between two intervals on a circle of n bp (0 when they overlap)"""
    (s1, e1), (s2, e2) = a, b
    if s1 <= e2 and s2 <= e1:
        return 0
    d = min(abs(s2 - e1), abs(s1 - e2))
    return min(d, n - max(e1, e2) + min(s1, s2))


def match(cds, cand):
    """the role gene of the same strand that covers >= 0.8 of the shorter of the two; the same stop wins"""
    best = None
    for g in cand:
        s, e = int(g["begin"]), int(g["end"])
        if g["strand"] != cds[2] or e < cds[0] or s > cds[1]:
            continue
        ov = (min(e, cds[1]) - max(s, cds[0]) + 1) / min(e - s + 1, cds[1] - cds[0] + 1)
        same_stop = (e == cds[1]) if cds[2] == "+" else (s == cds[0])
        if ov >= 0.8 and (best is None or (same_stop, ov) > best[0]):
            best = ((same_stop, ov), g)
    return best and best[1]


def t4ss_role(hits):
    """the role cpr_t4ss_lsr.py gave an element protein, read back from its hit string (as in bench/lsr_t4ss_gbk.py)"""
    h = hits.lower()
    if "conjscan:virb4" in h:
        return "virb4"
    if "conjscan:t4cp" in h or "t4ss-dna_transf" in h or "trwb_aad_bind" in h:
        return "t4cp"
    if "conjscan:mob" in h or re.search(r"pfam:(relaxase|moba_mobl|mob_pre|trwc|trai_2|mobl)\(", h):
        return "relaxase"
    if "replic_relax" in h:
        return "relaxase_like"
    if re.fullmatch(r"pfam:t4ss_pilin\(\d+\)", h):
        return "pilin_like"
    return "mpf"


def shifted(rows, keys, after, add):
    """rows of the base genome on an allele with `add` bp placed after base `after`; a row across the site is dropped"""
    out = []
    for r in rows:
        a, b = (int(r[k]) for k in keys)
        if a <= b and not a <= after < b:
            out.append({**r, keys[0]: str(a + add if a > after else a), keys[1]: str(b + add if b > after else b)})
    return out


def write(G, d, t4rows, locirows, lsrrows, recrows, file_of, segment=None):
    """one GenBank file + its index row. segment = (first base, last base, record id, text) of a placed insertion"""
    gid = G["genome_id"]
    sr = SeqIO.read(f"{d}/bakta/{gid}.gbff", "genbank")
    n = len(sr)
    assert n == int(G["length"]) and sr.id == G["contig"], (gid, n, sr.id)
    pf = collections.defaultdict(dict)                                 # bakta locus tag -> family -> best domain score
    for l in open(f"{d}/pfam36.domtbl"):
        if l[0] != "#":
            f = l.split()
            pf[f[0]][f[3]] = max(pf[f[0]].get(f[3], 0.0), float(f[13]))
    locus_of = {(int(g["begin"]), int(g["end"])): g["locus"].split("|")[-1] for g in t4rows}
    used, dnaa, truncated, oric, n_cds, n_lsr = set(), [], set(), [], 0, 0
    for ft in sr.features:
        if ft.type == "oriC":
            oric.append(f"{int(ft.location.start) + 1}-{int(ft.location.end)}")
        if ft.type != "CDS":
            continue
        n_cds += 1
        q = ft.qualifiers
        tag = q.get("locus_tag", [""])[0]
        fam = sorted(pf.get(tag, {}), key=lambda k: -pf[tag][k])
        notes = [f"Pfam 36: {', '.join(fam)}"] if fam else []
        simple = not isinstance(ft.location, CompoundLocation)
        c = (int(ft.location.start) + 1, int(ft.location.end), "+" if ft.location.strand == 1 else "-")
        if q.get("gene", [""])[0] == "dnaA" or "Bac_DnaA" in fam:     # the ATPase domain; without Bac_DnaA_C = a truncated gene
            dnaa.append(c)
            if "Bac_DnaA_C" not in fam:
                truncated.add(c)
                notes.append("dnaA, truncated: Bac_DnaA domain without the C-terminal DNA-binding domain (Bac_DnaA_C)")
                if q.get("product", [""])[0] == "hypothetical protein":
                    q["product"] = ["chromosomal replication initiator protein DnaA, truncated"]
        g = match(c, t4rows) if simple else None
        if g:
            used.add((g["begin"], g["end"]))
            notes.insert(0, f"T4SS role {ROLE[g['role']]} (bench/cpr_t4ss_lsr.py: {g['evidence']}), T4SS locus {g['locus'].split('|')[-1]}")
            if g["role"] != "pilin_like":
                notes.append(f"bakta product: {q.get('product', ['-'])[0]}")
                q["product"] = [ROLE[g["role"]]]
        g = match(c, lsrrows) if simple else None
        on_segment = segment and simple and c[0] <= segment[1] and segment[0] <= c[1]
        if not g and on_segment and "Resolvase" in fam and ("Recombinase" in fam or (c[1] - c[0] + 1) // 3 - 1 >= 350):
            g = dict(kind="LSR")
        if g:
            n_lsr += 1
            used.add((g.get("begin"), g.get("end")))
            notes.append(f"bakta product: {q.get('product', ['-'])[0]}")
            q["product"] = ["large serine recombinase (LSR)" if g["kind"] == "LSR" else "large serine recombinase, fragment (LSR_fragment)"]
        if notes:
            q["note"] = q.get("note", []) + notes
    added = 0
    for g in t4rows + lsrrows:               # a role gene bakta did not call (bakta drops a CDS that overlaps a tRNA: LSR genes at tRNA sites)
        if (g["begin"], g["end"]) in used or g.get("role") == "pilin_like":
            continue
        loc = FeatureLocation(int(g["begin"]) - 1, int(g["end"]), 1 if g["strand"] == "+" else -1)
        if "role" in g:
            q = dict(product=ROLE[g["role"]], note=f"pyrodigal meta gene without a bakta CDS; {g['evidence']}; T4SS locus {g['locus'].split('|')[-1]}")
        else:
            n_lsr += 1
            q = dict(product="large serine recombinase (LSR)" if g["kind"] == "LSR" else "large serine recombinase, fragment (LSR_fragment)",
                     note="pyrodigal meta gene without a bakta CDS (bakta drops a CDS that overlaps a tRNA gene); LSR by its Pfam 36 domains "
                          "(bench/cpr_t4ss_lsr.py)")
        q["translation"] = str(loc.extract(sr.seq).translate(table=11)).rstrip("*")
        sr.features.append(SeqFeature(loc, type="CDS", qualifiers=q))
        added += 1
    virb4_loci = []
    for L in locirows:
        s, e, lid = int(L["begin"]), int(L["end"]), L["locus"].split("|")[-1]
        roles = ", ".join(x.split(":")[1] for x in L["genes"].split(";"))        # gene order along the genome
        inside = [r["record_uid"].split("|")[-1] for r in recrows if r["type"] in ("DEL", "REP") and s <= e
                  and int(r["start"]) <= s and e <= int(r["end"])]
        if segment and s <= e and segment[0] <= s and e <= segment[1]:
            inside.append(segment[2])
        where = f"inside the Finddel record {', '.join(inside)}" if inside else "chromosomal"
        sr.features.append(SeqFeature(span(s, e, n), type="misc_feature", qualifiers=dict(
            note=f"T4SS locus {lid} ({L['kind']}{', conjugative-like' if L['conjugative_like'] == '1' else ''}; genes in order: {roles}); {where}"
                 + (f"; nearest LSR gene {L['nearest_LSR_distance_bp']} bp" if L["nearest_LSR_distance_bp"] else ""))))
        if L["kind"] == "MPF":
            dd = min((circ_dist((s, e) if s <= e else (s, n), (a, b), n) for a, b, _ in dnaa), default="-")
            virb4_loci.append(f"{lid} {s}-{e} (genes in order: {roles}; T4CP in locus {'yes' if int(L['n_t4cp']) else 'no'}; dnaA {dd} bp away; {where})")
    rec_txt = []
    for r in sorted(recrows, key=lambda r: int(r["start"])):
        if r["record_uid"] not in file_of:
            continue
        s, e, rid = int(r["start"]), int(r["end"]), r["record_uid"].split("|")[-1]
        what = {"DEL": f"deletion of {r['removed_bp']} bp (this interval is absent from the other allele)",
                "INS": f"insertion of {r['inserted_bp']} bp after this base (the inserted sequence is not in this genome sequence)",
                "REP": f"replacement: this interval ({r['removed_bp']} bp) is replaced by {r['inserted_bp']} bp in the other allele"}[r["type"]]
        sr.features.append(SeqFeature(FeatureLocation(s - 1, max(e, s), 1), type="misc_feature", qualifiers=dict(
            note=f"Finddel record {rid} ({r['type']}, {r['filter']}): {what}; allele fraction {r['af']}, {r['support']} reads; "
                 f"the element carries T4SS genes, file {file_of[r['record_uid']]}")))
        rec_txt.append(f"{rid} {r['type']} {s}-{e} [{file_of[r['record_uid']]}]")
    assert len(rec_txt) == len(file_of), (gid, "an element record is not in the release table", rec_txt, sorted(file_of))
    if segment:
        sr.features.append(SeqFeature(FeatureLocation(segment[0] - 1, segment[1], 1), type="misc_feature", qualifiers=dict(note=segment[3])))
    sr.features.sort(key=lambda f: (f.type != "source", int(f.location.start), -int(f.location.end)))
    org = f"{G['tax_class']} bacterium {G.get('base_genome') or gid}"
    sr.name, sr.description = gid, f"{org}, complete circular genome ({G['contig']}), {n} bp; {G['habitat']}"
    sr.annotations.update(organism=org, source=org, topology="circular", molecule_type="DNA")
    for ft in sr.features:
        if ft.type == "source":
            ft.qualifiers["organism"] = [org]
    sr.annotations["comment"] = (
        "CPR genome with Finddel long InDels whose LSR element carries T4SS genes. "
        + (f"THIS FILE IS AN ALLELE, not the assembled contig: {segment[3]}. Positions after the site are those of the contig + "
           f"{segment[1] - segment[0] + 1}. " if segment else
           "Coordinates: the contig as assembled (not rotated), 1-based, the same as in the Finddel VCF. ")
        + "Genes: bakta 1.12.1 (db 6.0, --complete). CDS notes: Pfam 36 (hmmsearch --cut_ga). T4SS roles and loci: CONJScan + "
        "Pfam 36 (bench/cpr_t4ss_lsr.py); a T4CP is a VirD4-like coupling protein; the VirB4 (MPF) locus is the T4SS core locus. "
        "misc_feature: T4SS loci and the Finddel records whose element carries T4SS genes.")
    with open(f"{OUT}/{gid}.gbk", "w") as f:
        SeqIO.write(sr, f, "genbank")
    t4cp = [g for g in t4rows if g["role"] == "t4cp"]
    note = [] if dnaa else ["no dnaA gene in this sequence"]
    if not any(L["kind"] == "MPF" for L in locirows):
        note.append("no VirB4 locus in this sequence")
    return dict(file=gid + ".gbk", genome=gid, contig=G["contig"], tax_class=G["tax_class"], habitat=G["habitat"], genome_bp=n, cds=n_cds,
                dnaA="; ".join(f"{a}-{b} ({s}{', truncated' if (a, b, s) in truncated else ''})" for a, b, s in dnaa), oriC_bakta="; ".join(oric),
                n_VirB4_loci=len(virb4_loci), VirB4_loci=" | ".join(virb4_loci), n_T4CP_genes=len(t4cp),
                T4CP_genes="; ".join(f"{g['begin']}-{g['end']} ({g['strand']}, {locus_of[(int(g['begin']), int(g['end']))]})" for g in t4cp),
                n_LSR_genes=n_lsr, n_Finddel_records=len(recrows), records_with_T4SS_element="; ".join(rec_txt),
                role_genes_without_bakta_CDS=added, note="; ".join(note))


genomes = tsv(f"{AD}/genomes.tsv")
els = by_genome(tsv(f"{TD}/gbk_lsr_t4ss/index.txt"))
assert {g["genome_id"] for g in genomes} == set(els), "genome list and element index differ"
t4g, loci, lsr = (by_genome(tsv(f"{TD}/{f}.tsv")) for f in ("t4ss_genes", "t4ss_loci", "lsr_genes"))
recs = by_genome(r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv") if r["genome_id"] in els)
index = [write(G, f"{AD}/annot_genomes/{G['genome_id']}", t4g[G["genome_id"]], loci[G["genome_id"]], lsr[G["genome_id"]],
               recs[G["genome_id"]], {e["record"]: e["file"] for e in els[G["genome_id"]]}) for G in genomes]

# alleles: the base genome with the inserted sequence of one INS record placed at its site
if os.path.exists(f"{AD}/alleles/genomes.tsv"):
    base = {G["genome_id"]: G for G in genomes}
    for A in tsv(f"{AD}/alleles/genomes.tsv"):
        b, after, add = A["base_genome"], int(A["insert_after"]), int(A["insert_bp"])
        rid = A["record_uid"].split("|")[-1]
        rec = next(r for r in recs[b] if r["record_uid"] == A["record_uid"])
        assert rec["type"] == "INS" and int(rec["start"]) == after and int(rec["inserted_bp"]) == add, rec["record_uid"]
        el = next(r for r in tsv(f"{TD}/elements_t4ss.tsv") if r["record_uid"] == A["record_uid"])
        hits = dict(re.findall(r"(\w+)\[([^\]]*)\]", el["t4ss_genes"]))
        eg = [dict(begin=str(after + int(g["start"])), end=str(after + int(g["end"])), strand=g["strand"], aa=g["aa_len"],
                   role=t4ss_role(hits[g["protein"]]), evidence=hits[g["protein"]], locus=rid)
              for g in tsv(f"{SD}/context_genes.tsv") if g["rec"] == el["rec"] and g["protein"] in hits]
        assert len(eg) == len(hits), (rid, "element role genes without coordinates")
        roles = [g["role"] for g in sorted(eg, key=lambda g: int(g["begin"]))]
        eloc = dict(locus=rid, begin=min(g["begin"] for g in eg), end=max(g["end"] for g in eg), genes=";".join(f"0:{r}" for r in roles),
                    kind="MPF" if "virb4" in roles else "T4CP" if "t4cp" in roles else "relaxase" if "relaxase" in roles else "mpf_only",
                    conjugative_like="0", n_t4cp=str(roles.count("t4cp")), nearest_LSR_distance_bp="")
        seg = (after + 1, after + add, rid, f"{b} with the inserted sequence of the Finddel record {rid} ({add} bp, allele fraction {rec['af']}, "
               f"{rec['support']} reads) placed after base {after} of the assembled contig")
        row = write({**base[b], **A}, f"{AD}/alleles/annot_genomes/{A['genome_id']}", shifted(t4g[b], ("begin", "end"), after, add) + eg,
                    shifted(loci[b], ("begin", "end"), after, add) + [eloc], shifted(lsr[b], ("begin", "end"), after, add),
                    shifted([r for r in recs[b] if r["record_uid"] != A["record_uid"]], ("start", "end"), after, add),
                    {e["record"]: e["file"] for e in els[b]}, seg)
        row["note"] = "; ".join(x for x in (f"allele file: {seg[3]}; positions after the site = contig + {add}", row["note"]) if x)
        i = next(k for k, r in enumerate(index) if r["genome"] == b)
        index[i]["note"] = "; ".join(x for x in (index[i]["note"], f"the allele with the record {rid} is in {row['file']}") if x)
        index.insert(i + 1, row)
with open(f"{OUT}/index.txt", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(index[0]), delimiter="\t")
    w.writeheader()
    w.writerows(index)
print(len(index), "files;", sum(i["n_VirB4_loci"] for i in index), "VirB4 loci; notes:", [(i["genome"], i["note"]) for i in index if i["note"]],
      "; role genes added from pyrodigal:", sum(i["role_genes_without_bakta_CDS"] for i in index))
