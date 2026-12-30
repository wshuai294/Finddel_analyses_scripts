#!/usr/bin/env python
"""Source data of bench/plot_scc_gene_maps.py: the gene maps of the three staphylococcal cassette chromosome (SCC)
elements among the InDels of release complete_indels_2026-11-24 (the only records of the release with a ccr gene:
ladder/reports/scc_marker_survey_2026-12-06.md), each with the flanks that show where the element begins and ends.

  element  the release's own annotation of each record (annotation_folder/sv_genes.tsv: CDS and CRISPR arrays; the
           repeat / spacer rows of an array and the ncRNA rows are left out), with a display class, a label and, for an
           operon drawn as one unit (type III-A CRISPR-Cas, type I restriction-modification), a group name. A gene
           that runs over the element's end in the element-carrying haplotype (the side analysis called it on element
           + flanks: part = cross_left / cross_right, class in_element) is given its full length (`crosses_boundary`).
  flanks   the genes of the reference genome within --flank bp of the element (the side analysis,
           release/indel_mobility_gene_2026-11-24_sides/context_genes.tsv; coordinates relative to the first base of
           the event, so a left-flank gene is negative and a right-flank gene is beyond the element length). The side
           analysis kept the proteins of the genes next to the boundary only (flank_edge); those are named by their
           best Pfam 36 domain (hmmsearch --cut_ga), a farther gene stays unnamed. SPOUT_MTase next to the element =
           rlmH (orfX), the SCC attachment-site gene. `FLANK_NAMES` holds the names given by more than Pfam, each
           with its evidence.
  site     per record: the genome interval of the event and the position of rlmH in that genome (mmseqs, the rlmH
           protein next to INS_14 against the genome), so the plot can say how far the element is from the SCC site.
  att      the ends of the element in the element-carrying haplotype (context.fna of the side analysis = flank +
           element + flank): (1) the ccr attachment core (ISS, 18 bp; ISS_RE = the degenerate form of the published
           variants GAAGCATATCATAAATGA / GAAGCGTATCACAAATAA / GAGGCGTATCATAAGTAA) on both strands, in the element
           and --flank bp around it; (2) the direct repeat across each junction (the exact match of the element start
           with the start of the right flank, and of the element end with the end of the left flank); (3) the
           terminal inverted repeat test (best local alignment of the first 300 bp with the reverse complement of
           the last 300 bp; match +1, mismatch -2, gap -3 / -1). -> scc_gene_maps_sites_source_data.csv
Every track is drawn with rlmH to its left, the usual way an SCC is shown (`flip` = 1 when rlmH lies to the right in
the release orientation: the plot shows the reverse complement); the table keeps the coordinates of the release, the
plot applies the flip.

usage (env finddel): python bench/scc_gene_maps_data.py [--out DIR] [--flank 3000]
writes DIR/scc_gene_maps_source_data.csv (one row per gene), DIR/scc_gene_maps_sites_source_data.csv (one row per
att feature); DIR/work holds the hmmsearch / mmseqs files
"""
import argparse
import csv
import os
import re
import subprocess

ISS_RE = "GA[AG]GC[ACGT]TATCA[CT]AA[AG]T[AG][AG]"
COMP = str.maketrans("ACGTRYN[]", "TGCAYRN][")


def revcomp(s):
    return s.translate(COMP)[::-1]


def att_sites(uid, ctx_seq, L, flank):
    """ISS hits, junction direct repeats and the terminal inverted repeat test of one element (element coordinates)."""
    from Bio import Align
    F = (len(ctx_seq) - L) // 2
    el, left, right = ctx_seq[F:F + L], ctx_seq[:F], ctx_seq[F + L:]
    out = []
    for strand, pat in (("+", ISS_RE), ("-", revcomp(ISS_RE))):
        for m in re.finditer(pat, ctx_seq):
            s = m.start() + 1 - F
            if -flank < s <= L + flank:
                out.append([uid, "ISS", s, s + len(m.group()) - 1, strand, m.group(), ""])
    k = 0
    while k < min(L, len(right)) and el[k] == right[k]:
        k += 1
    j = 0
    while j < min(L, len(left)) and el[-1 - j] == left[-1 - j]:
        j += 1
    out.append([uid, "direct_repeat_element_start_vs_right_flank", 1, k, "+", el[:k] if k >= 10 else "", f"{k} bp exact"])
    out.append([uid, "direct_repeat_element_end_vs_left_flank", L - j + 1, L, "+", el[L - j:] if j >= 10 else "",
                f"{j} bp exact"])
    al = Align.PairwiseAligner()
    al.mode, al.match_score, al.mismatch_score, al.open_gap_score, al.extend_gap_score = "local", 1, -2, -3, -1
    x = al.align(el[:300], revcomp(el[-300:]))[0]
    idn = sum(1 for a, b in zip(x[0], x[1]) if a == b and a != "-")
    a0, a1 = x.aligned[0][0][0], x.aligned[0][-1][1]
    out.append([uid, "terminal_inverted_repeat_test", a0 + 1, a1, "", "",
                f"best local match of the two 300 bp ends: {a1 - a0} bp, {idn} identical, score {x.score:.0f}"])
    return out

F = "/groups/banfield/projects/multienv/findel"
REL = f"{F}/release/complete_indels_2026-11-24"
SIDES = f"{F}/release/indel_mobility_gene_2026-11-24_sides"
ENVS = "/home/shuaiw/miniconda3/envs"
HMMSEARCH = f"{ENVS}/bakta_env/bin/hmmsearch"
MMSEQS = f"{ENVS}/eggnog/bin/mmseqs"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
RLMH_SOURCE = "infant_21_8_C|findel_INS_14"         # the record whose flank holds the rlmH used as the query
# (record_uid, short name of the element)
TRACKS = [("infant_21_8_C|findel_INS_14", "SCCmec"),
          ("infant_12_12_C|findel_INS_4", "ccrAB module of an SCCmec"),
          ("infant_1_4_C|findel_REP_6", "SCC with a defense island")]
# names of flank genes that Pfam alone does not give: {side-analysis protein suffix: (label, evidence)}
FLANK_NAMES = {
    ("infant_12_12_C|findel_INS_4", "Transpeptidase"):
        ("mecA", "668 aa, 100 % aa identity to the mecA of infant_21_8_C INS_14 (Bio.Align global, 2026-12-08)"),
}

CLASSES = [
    ("ccr recombinase (LSR)", r"cassette chromosome recombinase"),
    ("methicillin resistance (mec)", r"^mec[A-Z]|MecA|MecR1|MecI"),
    ("transposase / IS", r"transposase"),
    ("SCC replication (cch, ssb, primase, polA)", r"cassette chromosome (replicative helicase|ssDNA)|DNA primase|"
                                                  r"DNA polymerase family A|SF3 helicase"),
    ("defense (CRISPR-Cas, restriction-modification)", r"CRISPR|restriction|site-specific DNA-methyltransferase|"
                                                       r"site-specific deoxyribonuclease"),
    ("unknown", r"^hypothetical protein$|^DUF\d+ domain-containing protein$"),
]
OTHER = "other annotated gene"
FLANK = "flanking gene (reference genome)"
GROUPS = [("type III-A CRISPR-Cas", r"CRISPR"),
          ("type I R-M", r"site-specific DNA-methyltransferase \(adenine|Type I restriction enzyme specificity|"
                         r"type I site-specific deoxyribonuclease")]
LABELS = [(r"IS6 family IS431mec", "IS431mec"), (r"IS1182 family", "IS1182"), (r"^Transposase$", "tnp"),
          (r"cassette chromosome replicative helicase", "cch1"), (r"cassette chromosome ssDNA", "ssb"),
          (r"DNA primase", "primase"), (r"DNA polymerase family A", "polA"), (r"SF3 helicase", "SF3 helicase"),
          (r"5-methylcytosine-specific restriction", "5mC REase"), (r"^Restriction endonuclease$", "REase"),
          (r"HindI endonuclease subunit-like", "hsdR fragment")]


def classify(gene, product):
    text = f"{gene} {product}"
    for name, pat in CLASSES:
        if re.search(pat, product if name == "unknown" else text):
            return name
    return OTHER


def label(gene, product, cls):
    if cls == "ccr recombinase (LSR)":
        return gene
    if cls == "methicillin resistance (mec)":
        return gene + (" (5' truncated)" if "5' truncated" in product else "")
    for pat, lab in LABELS:
        if re.search(pat, product):
            return lab
    return ""


def fasta(fn, wanted):
    out, name = {}, None
    for line in open(fn):
        if line[0] == ">":
            name = line[1:].split()[0]
            name = name if name in wanted else None
            if name:
                out[name] = ""
        elif name:
            out[name] += line.strip().rstrip("*")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=f"{F}/bench/figures/scc_gene_maps")
    ap.add_argument("--flank", type=int, default=3000)
    a = ap.parse_args()
    W = f"{a.out}/work"
    os.makedirs(W, exist_ok=True)
    uids = {t[0] for t in TRACKS}
    recs = {}
    with open(f"{REL}/complete_indels_ge500bp.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["record_uid"] in uids:
                recs[r["record_uid"]] = r
    rec_id = {}
    with open(f"{SIDES}/records.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["record_uid"] in uids and r["side"] == "inserted":
                rec_id[r["record_uid"]] = r["rec"]
    ctx = {u: [] for u in uids}
    back = {v: k for k, v in rec_id.items()}
    with open(f"{SIDES}/context_genes.tsv") as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            if g["rec"] in back:
                ctx[back[g["rec"]]].append(g)

    # names of the flank genes: best Pfam domain of the proteins the side analysis kept
    flank_ids = {g["protein"] for u in uids for g in ctx[u] if g["class"] != "in_element"}
    prot = fasta(f"{SIDES}/context_proteins.faa", flank_ids)
    with open(f"{W}/flank.faa", "w") as fo:
        fo.write("".join(f">{k}\n{v}\n" for k, v in prot.items()))
    subprocess.run([HMMSEARCH, "--cut_ga", "--cpu", "8", "--domtblout", f"{W}/flank_pfam.domtbl", PFAM, f"{W}/flank.faa"],
                   check=True, stdout=subprocess.DEVNULL)
    pfam = {}
    for line in open(f"{W}/flank_pfam.domtbl"):
        if line[0] != "#":
            f = line.split()
            if f[0] not in pfam or float(f[13]) > pfam[f[0]][1]:
                pfam[f[0]] = (f[3], float(f[13]))

    # rlmH of each genome: the SPOUT_MTase gene next to the rlmH-site record, searched in every genome
    q = next(p for p, (d, _s) in pfam.items() if d == "SPOUT_MTase" and p.startswith(rec_id[RLMH_SOURCE]))
    with open(f"{W}/rlmH.faa", "w") as fo:
        fo.write(f">rlmH\n{prot[q]}\n")
    rlmh = {}
    for u in uids:
        out = f"{W}/rlmH_{recs[u]['genome_id']}.m8"
        subprocess.run([MMSEQS, "easy-search", f"{W}/rlmH.faa", recs[u]["genome_fasta"], out, f"{W}/tmp_mm",
                        "--search-type", "2", "-e", "1e-10", "--threads", "4"], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        f = min((line.split("\t") for line in open(out)), key=lambda x: float(x[10]))
        s, e = int(f[8]), int(f[9])                  # tstart > tend = minus strand; the 3' end is tend
        rlmh[u] = (min(s, e), max(s, e), "+" if s < e else "-", e, round(float(f[2]), 3))

    rows = []
    for ti, (uid, what) in enumerate(TRACKS, 1):
        r = recs[uid]
        rid = uid.split("|")[1]
        L = int(r["inserted_bp"])
        gs, ge = int(r["start"]), int(r["end"])
        # distance from the event to the 3' end of rlmH, and the side of the element it lies on (release orientation)
        r3 = rlmh[uid][3]
        dist, side = (gs - r3, "left") if r3 <= gs else (r3 - ge, "right")
        flip = int(side == "right")
        base = [ti, uid, r["tax_species"], what, r["type"], L, r["removed_bp"], r["af"], r["support"], r["closure"],
                flip, gs, ge, rlmh[uid][0], rlmh[uid][1], rlmh[uid][2], rlmh[uid][4], dist, side]
        cross = {}
        for g in ctx[uid]:
            if g["class"] == "in_element" and g["part"]:
                cross[(int(g["start"]), int(g["end"]))] = g
        with open(f"{r['annotation_folder']}/sv_genes.tsv") as fh:
            for g in csv.DictReader(fh, delimiter="\t"):
                if g["sv_id"] != rid or g["feature_type"] not in ("cds", "crispr"):
                    continue
                s, e, crosses = int(g["start"]), int(g["end"]), 0
                for (cs, ce) in cross:
                    if min(e, ce) - max(s, cs) + 1 >= 0.5 * (e - s + 1):
                        s, e, crosses = min(s, cs), max(e, ce), 1
                cls = classify(g["gene"], g["product"])
                grp = next((n for n, pat in GROUPS if re.search(pat, g["product"])), "")
                rows.append(base + ["element", g["gene_index"], s, e, g["strand"], g["feature_type"], g["gene"],
                                    g["product"], cls, "" if grp else label(g["gene"], g["product"], cls), grp,
                                    crosses, ""])
        for g in ctx[uid]:
            if g["class"] == "in_element":
                continue
            s, e = int(g["start"]), int(g["end"])
            where = "flank_left" if e < 1 else "flank_right"
            if (where == "flank_left" and e < -a.flank) or (where == "flank_right" and s > L + a.flank):
                continue
            dom = pfam.get(g["protein"], ("", 0))[0]
            lab, ev = dom, (f"best Pfam 36 domain {dom}" if dom else "")
            if dom == "SPOUT_MTase":
                lab, ev = "rlmH (orfX)", "Pfam SPOUT_MTase next to the element, the SCC attachment-site gene"
            cls = FLANK
            if (uid, dom) in FLANK_NAMES:
                lab, ev = FLANK_NAMES[(uid, dom)]
                cls = classify(lab, "")              # a flank gene named by evidence takes the class of its name
            rows.append(base + [where, g["protein"], s, e, g["strand"], "cds", "", dom, cls, lab, "", 0, ev])
    with open(f"{a.out}/scc_gene_maps_source_data.csv", "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["track", "record_uid", "species", "element", "type", "element_bp", "removed_bp", "af", "support",
                    "closure", "flip", "genome_start", "genome_end", "rlmH_start", "rlmH_end", "rlmH_strand",
                    "rlmH_aa_identity_to_query", "bp_from_rlmH_3prime_end", "rlmH_side", "where", "gene_index",
                    "start", "end", "strand", "feature_type", "gene", "product_or_pfam", "class", "label", "group",
                    "crosses_boundary", "label_evidence"])
        w.writerows(rows)
    print(f"{a.out}/scc_gene_maps_source_data.csv: {len(rows)} genes "
          f"({sum(r[19] == 'element' for r in rows)} element, {sum(r[19] != 'element' for r in rows)} flank)")
    want = set(rec_id.values())
    seqs, name = {}, None
    for line in open(f"{SIDES}/context.fna"):
        if line[0] == ">":
            name = line[1:].split()[0]
            name = name if name in want else None
            if name:
                seqs[name] = []
        elif name:
            seqs[name].append(line.strip().upper())
    sites = []
    for uid, _w in TRACKS:
        sites += att_sites(uid, "".join(seqs[rec_id[uid]]), int(recs[uid]["inserted_bp"]), a.flank)
    with open(f"{a.out}/scc_gene_maps_sites_source_data.csv", "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["record_uid", "feature", "start", "end", "strand", "sequence", "note"])
        w.writerows(sites)
    print(f"{a.out}/scc_gene_maps_sites_source_data.csv: {len(sites)} rows")
    for x in sites:
        print("  ", *x)
    for uid, _w in TRACKS:
        b = next(r for r in rows if r[1] == uid)
        print(f"  {uid}: genome {b[11]}-{b[12]}, rlmH {b[13]}-{b[14]} ({b[15]}), {b[17]} bp from its 3' end ({b[18]})")
        for r in rows:
            if r[1] == uid and r[19] != "element" and r[28]:
                print(f"     {r[19]} {r[21]}..{r[22]} {r[23]} {r[28]}")


if __name__ == "__main__":
    main()
