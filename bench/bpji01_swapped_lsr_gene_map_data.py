#!/usr/bin/env python
"""Data step of the gene map of two BPJI01 (Parcubacteria) genomes of one sample (jphs_nsbr) whose indels hold the same two blocks, each with a
recombinase, in swapped order. Genes: pyrodigal (meta) on the indel +- 20 kb, Pfam 36 (hmmsearch --cut_ga), tRNAscan-SE (-B); shared blocks: mappy
asm20 between the two indel sequences (pieces >= 500 bp). Third track "ins": the insertion findel_INS_5 of the upper genome, called on its
insertion allele (genome up to VCF POS + inserted sequence + genome after it, 20 kb each side); el_* are insertion-relative (1 = first inserted
base), contig coordinates blank; names and classes are those of the homologous genes of the lower indel. bench/plot_bpji01_swapped_lsr_gene_map.py reads only the CSVs written here (drawn = indel
+- 3 kb). All coordinates 1-based closed: contig_start / contig_end on the genome, el_start / el_end relative to the first base of the indel.

usage: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/bpji01_swapped_lsr_gene_map_data.py
"""
import csv
import os
import re
import subprocess
import sys

import mappy
import pyrodigal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpr_gene_map_common as GMC  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
OUT = f"{F}/bench/figures/bpji01_swapped_lsr_gene_map_2026-12-28"
WORK = f"{OUT}/work"
ANNOT = f"{F}/batch/runs/2026-11-20_8b2c83f/hot_spring_japan"
HMMSEARCH = "/shared/software/bin/hmmsearch"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
TRNASCAN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/tRNAscan-SE"
CALL_FLANK, DRAW_FLANK, MIN_PIECE = 20000, 3000, 500
TRACKS = [("upper", "Parcubacteria sp. 1", "jphs_nsbr_135_C", "findel_DEL_6", 478691, 495782, 0.203),
          ("lower", "Parcubacteria sp. 2", "jphs_nsbr_14_C", "findel_DEL_5", 413183, 435377, 0.258)]
INS_ID, INS_POS, INS_AF, INS_SUPPORT = "findel_INS_5", 478688, 0.165, 13       # inserted after base INS_POS of the upper genome (VCF POS)
INS_FNA = f"{F}/release/complete_indels_2026-12-22/complete_indels_ge500bp.fna"
DEF, REP, REG = "defense / restriction-modification", "replication / repair / nucleic-acid enzyme", "regulation"
REC, OTH, UNK, FLANK = "other recombinase / transposase / IS", "other annotated", "unknown", "flanking gene"
# hand table: (track, 3' end relative to the indel) -> (label, class); class "" = from the FALLBACK rules
HAND = {("upper", 1864): ("AAA_25 ATPase", ""), ("upper", 3843): ("HTH", REG), ("upper", 6380): ("HsdS", DEF), ("upper", 7792): ("MTase", DEF),
        ("upper", 12189): ("DUF3987", OTH), ("upper", 13529): ("DUF5659", OTH), ("upper", 14680): ("gp3 packaging", OTH), ("upper", 16680): ("PrsW protease", OTH),
        ("lower", 1616): ("DUF3987", OTH), ("lower", 2935): ("DUF5659", OTH), ("lower", 4083): ("gp3 packaging", OTH), ("lower", 6093): ("DnaJ", OTH),
        ("lower", 7551): ("DUF6804", OTH), ("lower", 9555): ("AAA_25 ATPase", ""), ("lower", 11535): ("HTH", REG), ("lower", 18120): ("helicase", REP),
        ("lower", 21523): ("MTase", DEF), ("lower", 22017): ("AIG2", OTH)}
# tRNAscan-SE reports the upper gene as a 300 bp "Undet": a tRNA-Asn with an intron (its two ends are the 5' and 3' halves of the 71 bp tRNA-Asn(GTT) of the lower genome)
TRNA_NAME = {("upper", "tRNA-Undet"): ("tRNA-Asn", "; named tRNA-Asn by hand: both ends match the tRNA-Asn(GTT) of the lower genome, about 230 bp between them")}


def rows_out(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)


def main():
    os.makedirs(WORK, exist_ok=True)
    seqs, genes, tracks, el = {}, [], [], {}
    for track, name, g, rec, s, e, af in TRACKS:
        fa = f"{F}/batch/hot_spring_japan/genomes/{g}/{g}.fa"
        contigs = {n: q for n, q, _ in mappy.fastx_read(fa)}
        assert g in contigs, list(contigs)
        seq = contigs[g].upper()
        w0, w1 = max(1, s - CALL_FLANK), min(len(seq), e + CALL_FLANK)
        win = seq[w0 - 1:w1]
        el[track] = seq[s - 1:e]
        seqs[track] = (win, w0)
        tracks.append(dict(track=track, name=name, sequence=g, record=f"{g}|{rec}", sv_id=rec, allele_fraction=af, contig_length=len(seq), indel_start=s, indel_end=e,
                           indel_bp=e - s + 1, call_start=w0, call_end=w1, draw_start=max(1, s - DRAW_FLANK), draw_end=min(len(seq), e + DRAW_FLANK)))
        gf = pyrodigal.GeneFinder(meta=True)
        for x in gf.find_genes(win.encode()):
            genes.append(dict(track=track, feature="CDS", contig_start=x.begin + w0 - 1, contig_end=x.end + w0 - 1, strand="+" if x.strand == 1 else "-",
                              prot=x.translate().rstrip("*"), partial=int(bool(x.partial_begin or x.partial_end))))
    ins = next(q for n, q, _ in mappy.fastx_read(INS_FNA) if n == f"jphs_nsbr_135_C|{INS_ID}").upper()
    contig = {n: q for n, q, _ in mappy.fastx_read(f"{F}/batch/hot_spring_japan/genomes/jphs_nsbr_135_C/jphs_nsbr_135_C.fa")}["jphs_nsbr_135_C"].upper()
    allele = contig[INS_POS - CALL_FLANK:INS_POS] + ins + contig[INS_POS:INS_POS + CALL_FLANK]
    seqs["ins"] = (allele, 1)                                 # "contig" coordinates of this track = allele-window coordinates, blanked below
    el["ins"] = ins
    tracks.append(dict(track="ins", name="Parcubacteria sp. 1", sequence="jphs_nsbr_135_C", record=f"jphs_nsbr_135_C|{INS_ID}", sv_id=INS_ID, allele_fraction=INS_AF, support=INS_SUPPORT,
                       insertion_after_base=INS_POS, indel_start=CALL_FLANK + 1, indel_end=CALL_FLANK + len(ins), indel_bp=len(ins), call_start=1, draw_start=CALL_FLANK + 1, draw_end=CALL_FLANK + len(ins)))
    for x in pyrodigal.GeneFinder(meta=True).find_genes(allele.encode()):
        genes.append(dict(track="ins", feature="CDS", contig_start=x.begin, contig_end=x.end, strand="+" if x.strand == 1 else "-",
                          prot=x.translate().rstrip("*"), partial=int(bool(x.partial_begin or x.partial_end))))
    faa = f"{WORK}/proteins.faa"
    with open(faa, "w") as fh:
        for i, g in enumerate(genes):
            fh.write(f">g{i}\n{g['prot']}\n")
    dom = f"{WORK}/pfam.domtbl"
    subprocess.run([HMMSEARCH, "--cut_ga", "--cpu", "8", "--noali", "--domtblout", dom, PFAM, faa], check=True, stdout=subprocess.DEVNULL)
    pf = {}
    for ln in open(dom):
        if not ln.startswith("#"):
            f = ln.split()
            pf.setdefault(f[0], []).append((int(f[17]), f[3]))
    for i, g in enumerate(genes):
        g["pfam"] = ",".join(dict.fromkeys(n for _, n in sorted(pf.get(f"g{i}", []))))
        g["aa"] = len(g.pop("prot"))
    trnas = []
    for track, (win, w0) in seqs.items():
        fa, o = f"{WORK}/{track}_window.fa", f"{WORK}/{track}_trnascan.txt"
        with open(fa, "w") as fh:
            fh.write(f">w\n{win}\n")
        if os.path.exists(o):
            os.remove(o)                                     # tRNAscan-SE hangs on an existing -o file
        subprocess.run([TRNASCAN, "-B", "-q", "-o", o, fa], check=True, stderr=subprocess.DEVNULL)
        for ln in open(o):
            f = ln.split("\t")
            if len(f) > 8 and f[1].strip().isdigit():
                b, e = int(f[2]), int(f[3])
                trnas.append(dict(track=track, feature="tRNA", contig_start=min(b, e) + w0 - 1, contig_end=max(b, e) + w0 - 1, strand="+" if b < e else "-",
                                  partial=0, pfam="", aa="", trna=f"tRNA-{f[4].strip()}", anticodon=f[5].strip(), score=float(f[8])))
    rows = []
    T = {t["track"]: t for t in tracks}
    for g in genes + trnas:
        t = T[g["track"]]
        s, e = t["indel_start"], t["indel_end"]
        length = g["contig_end"] - g["contig_start"] + 1
        ov = max(0, min(g["contig_end"], e) - max(g["contig_start"], s) + 1)
        is_lsr = bool(GMC.LSR_RE.search(g["pfam"]) and GMC.LSR2_RE.search(g["pfam"]))
        inside = ov >= 0.5 * length or (is_lsr and ov > 0)
        r = dict(track=g["track"], sequence=t["sequence"], feature=g["feature"], contig_start=g["contig_start"], contig_end=g["contig_end"], win_start=g["contig_start"] - t["call_start"] + 1,
                 win_end=g["contig_end"] - t["call_start"] + 1, el_start=g["contig_start"] - s + 1, el_end=g["contig_end"] - s + 1, strand=g["strand"], aa=g["aa"],
                 partial_at_window_edge=g["partial"], inside_indel="yes" if inside else "no", bp_inside=ov, pfam=g["pfam"], bakta_product="", **{"class": FLANK}, label="", basis="")
        if g["feature"] == "tRNA":
            lab, why = TRNA_NAME.get((g["track"], g["trna"]), (g["trna"], ""))
            r.update({"class": "tRNA"}, label=lab, basis=f"tRNAscan-SE -B: {g['trna']}, anticodon {g['anticodon']}, score {g['score']}{why}")
        if g["track"] == "ins":
            if ov < 0.5 * length:                          # the third track holds only genes at least half inside the insertion
                continue
            r.update(contig_start="", contig_end="")
        rows.append(r)
    # bakta product: the annotation gene with the same strand and 3' end (element-relative), +- 30 bp
    for t in tracks:
        ann = [a for a in csv.DictReader(open(f"{ANNOT}/{t['sequence']}/annot/sv_genes.tsv"), delimiter="\t") if a["sv_id"] == t["sv_id"]]
        for r in rows:
            if r["track"] != t["track"] or r["feature"] != "CDS":
                continue
            e3 = r["el_end"] if r["strand"] == "+" else r["el_start"]
            hit = [a for a in ann if a["strand"] == r["strand"] and abs(int(a["end"] if a["strand"] == "+" else a["start"]) - e3) <= 30]
            r["bakta_product"] = hit[0]["product"] if hit else ""
    used = set()
    for r in rows:
        if r["feature"] != "CDS":
            continue
        e3 = r["el_end"] if r["strand"] == "+" else r["el_start"]
        key = (r["track"], e3)
        if r["inside_indel"] == "no":
            r["basis"] = "outside the indel"
            continue
        lab, cls = HAND.get(key, ("", ""))
        used.add(key)
        is_lsr = bool(GMC.LSR_RE.search(r["pfam"]) and GMC.LSR2_RE.search(r["pfam"]))
        prod = r["bakta_product"].replace("hypothetical protein", "")
        prod = re.sub(r"\([35]' truncated\)", "", prod).strip()
        if is_lsr:
            cls, lab, basis = GMC.LSR[0], "LSR", "Pfam rule Resolvase + (Recombinase or Zn_ribbon_recom)"
        elif cls:
            basis = "hand table"
        else:
            cls = next((n for n, rx in GMC.FALLBACK if re.search(rx, f"{r['pfam']} {prod}".lower())), "")
            basis = "FALLBACK rule on Pfam / bakta product" if cls else ("annotated" if (r["pfam"] or prod) else "no Pfam hit, no product")
            cls = cls or (OTH if (r["pfam"] or prod) else UNK)
        r.update({"class": cls}, label=lab, basis=basis)
    # the insertion: names and classes of the homologous genes of the lower indel (asm20 offset, same strand, 3' end within 30 bp)
    ih = [h for h in mappy.Aligner(seq=el["lower"], preset="asm20").map(el["ins"]) if h.blen >= MIN_PIECE]
    assert len(ih) == 1 and ih[0].strand == 1, ih
    ih = ih[0]
    off = ih.r_st - ih.q_st
    for r in rows:
        if r["track"] != "ins" or r["feature"] != "CDS":
            continue
        e3 = r["el_end"] if r["strand"] == "+" else r["el_start"]
        hom = [q for q in rows if q["track"] == "lower" and q["feature"] == "CDS" and q["strand"] == r["strand"] and abs((q["el_end"] if q["strand"] == "+" else q["el_start"]) - e3 - off) <= 30]
        assert len(hom) <= 1
        if hom:
            q = hom[0]
            r.update({"class": q["class"]}, label=q["label"], basis=f"homologue of the lower gene at indel position {q['el_start']}-{q['el_end']} (Pfam {'agrees' if q['pfam'] == r['pfam'] else 'DIFFERS: ' + q['pfam']})")
        print("ins homologue", r["el_start"], r["el_end"], r["pfam"], "->", (hom[0]["el_start"], hom[0]["el_end"], hom[0]["pfam"], hom[0]["label"]) if hom else None)
    assert set(HAND) <= used, ("hand table keys without a gene", set(HAND) - used)
    drop = [r for r in rows if r["feature"] == "CDS" and any(q["feature"] == "tRNA" and q["track"] == r["track"] and
            min(q["el_end"], r["el_end"]) - max(q["el_start"], r["el_start"]) + 1 > 0.5 * (r["el_end"] - r["el_start"] + 1) for q in rows)]
    rows = sorted((r for r in rows if r not in drop), key=lambda r: (["upper", "lower", "ins"].index(r["track"]), r["el_start"]))
    for r in rows:
        t = T[r["track"]]
        r["drawn"] = int(r["track"] == "ins" or min(r["contig_end"], t["draw_end"]) >= max(r["contig_start"], t["draw_start"]))
    # shared blocks: asm20, upper indel = reference, lower indel = query
    al = mappy.Aligner(seq=el["upper"], preset="asm20")
    hits = sorted((h for h in al.map(el["lower"]) if h.blen >= MIN_PIECE), key=lambda h: h.r_st)
    pieces = []
    for n, h in enumerate(hits):
        nm = sum(n_ for n_, op in h.cigar if op == 0) - h.mlen       # mismatched columns (M operations)
        gaps = sum(1 for _, op in h.cigar if op in (1, 2))
        pieces.append(dict(identity_gap_compressed=round(h.mlen / (h.mlen + nm + gaps), 5), piece="ABCDEFGH"[n], upper_el_start=h.r_st + 1, upper_el_end=h.r_en, lower_el_start=h.q_st + 1, lower_el_end=h.q_en,
                           upper_contig_start=T["upper"]["indel_start"] + h.r_st, upper_contig_end=T["upper"]["indel_start"] + h.r_en - 1,
                           lower_contig_start=T["lower"]["indel_start"] + h.q_st, lower_contig_end=T["lower"]["indel_start"] + h.q_en - 1,
                           strand="+" if h.strand == 1 else "-", upper_len=h.r_en - h.r_st, lower_len=h.q_en - h.q_st, mlen=h.mlen, blen=h.blen,
                           identity=round(h.mlen / h.blen, 5), mapq=h.mapq, primary=int(h.is_primary)))
    nm = sum(n_ for n_, op in ih.cigar if op == 0) - ih.mlen
    pieces.append(dict(identity_gap_compressed=round(ih.mlen / (ih.mlen + nm + sum(1 for _, op in ih.cigar if op in (1, 2))), 5), piece="INS", ins_start=ih.q_st + 1, ins_end=ih.q_en,
                       lower_el_start=ih.r_st + 1, lower_el_end=ih.r_en, lower_contig_start=T["lower"]["indel_start"] + ih.r_st, lower_contig_end=T["lower"]["indel_start"] + ih.r_en - 1,
                       strand="+", ins_len=ih.q_en - ih.q_st, lower_len=ih.r_en - ih.r_st, mlen=ih.mlen, blen=ih.blen, identity=round(ih.mlen / ih.blen, 5), mapq=ih.mapq, primary=int(ih.is_primary)))
    for r in trnas:
        if r["track"] == "ins" and abs(r["contig_end"] - CALL_FLANK) < 1000:
            print("tRNA on the insertion allele:", r["contig_start"] - CALL_FLANK, r["contig_end"] - CALL_FLANK, r["trna"])
    rows_out(f"{OUT}/tracks.csv", tracks)
    rows_out(f"{OUT}/genes.csv", rows)
    rows_out(f"{OUT}/pieces.csv", pieces)
    for r in rows:
        if r["inside_indel"] == "yes" or r["feature"] == "tRNA":
            e3 = r["el_end"] if r["strand"] == "+" else r["el_start"]
            print(r["track"], r["feature"], r["el_start"], r["el_end"], r["strand"], f"3'={e3}", r["aa"], r["inside_indel"], f"draw={r['drawn']}", r["pfam"] or "-", "|", r["bakta_product"], "|", r["class"], "|", r["label"])
    for p in pieces:
        print(p)
    print("CDS dropped under a tRNA:", [(r["track"], r["contig_start"]) for r in drop])


if __name__ == "__main__":
    main()
