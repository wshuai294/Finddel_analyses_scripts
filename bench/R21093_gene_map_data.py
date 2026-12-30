#!/usr/bin/env python
"""Source data of the R21093 gene map (one 10 kb large serine recombinase (LSR) element, integrated at the 3' end
of a tRNA-Ser gene in a CPR genome (sludge_1_718_C, allele INS_16_a2) and in an Acidimicrobiia contig (bnr_1_2701_L)).
Run once; bench/plot_R21093_gene_map.py reads only the CSVs written here.

Inputs (all from the earlier analysis, ladder/reports/R21093_shared_element_2026-11-24.md):
  D = <data root>/cpr_host_screen/2026-11-24_lsr_elements/R21093 : seq/ (cpr.fa, partner.fa, partner_copy_rc.fa, elem_a1.fa),
      taxo/ (cpr.g11.gff, partner.g11.gff = pyrodigal genome annotations, code 11), tables/ (variant_positions.tsv,
      junction_reads_INS_16_a2.tsv, partner_copy_reads_bnr1.tsv, bnr1_element_reads_classified.tsv,
      site_read_census_tRNA-Ser.tsv)
  the release records sludge_1_718_C|findel_INS_16_a2 and ..._INS_15_a1 (complete_indels_ge500bp.fna).
Tools: pyrodigal (element genes, meta mode), Pfam 36 hmmsearch --cut_ga, tRNAscan-SE -B, blastn -task blastn, mappy (coordinate lift).

Three tracks, all in ELEMENT orientation, window = 8 kb of host flank + element + 8 kb of host flank, x = position in the
element (1 = first element base, the distal end; flank bases <= 0 on the left, > element length on the right):
  partner : bnr_1_2701_L 580345-608367 reverse complemented (copy 590345-600367, minus strand, 3' of tRNA-Ser(GGA))
  cpr_a2  : sludge_1_718_C 455526-463525 + INS_16_a2 consensus + 463526-471525. The assembled genome holds the EMPTY site;
            this element-present allele is BUILT from the flanks and the insert (6 reads carry a2, AF 0.14).
  cpr_a1  : same flanks + INS_15_a1 (6,393 bp, the other allele of the site, 22 reads), flanks as in cpr_a2.
Outputs (--out): R21093_gene_map_genes.csv (one row per gene / tRNA), _ribbons.csv (blastn pieces), _ticks.csv, _identity.csv (release
consensus vs partner copy differences), _tracks.csv (track meta + read counts + table of origin), _trna_ends.csv (tRNA 3' ends),
and work/ (fastas, raw blast, hmmsearch output).
usage: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/R21093_gene_map_data.py --out <dir>
"""
import argparse
import collections
import csv
import os
import re
import subprocess
import sys

import mappy
import pyrodigal

D = "/groups/banfield/projects/multienv/findel/cpr_host_screen/2026-11-24_lsr_elements/R21093"
FNA = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-24/complete_indels_ge500bp.fna"
HMMSEARCH = "/shared/software/bin/hmmsearch"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
TRNASCAN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/tRNAscan-SE"
BLASTN = "/shared/software/bin/blastn"
FLANK = 8000
INS_POS = 463525                      # CPR insertion after this base (VCF POS, 1-based)
PARTNER_COPY = (590345, 600367)       # copy on bnr_1_2701_L (minus strand)
REGION_2READ = 2912                   # consensus errors of the 2-read region: a2 positions 1-2912
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
CODON = {}
for i, aa in enumerate("KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"):
    CODON["".join("ACGT"[k] for k in (i // 16, i // 4 % 4, i % 4))] = aa


def rc(s):
    return s.translate(COMP)[::-1]


def read_fa(path, name=None):
    seqs, cur = {}, None
    for ln in open(path):
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            seqs[cur] = []
        elif cur:
            seqs[cur].append(ln.strip())
    seqs = {k: "".join(v).upper() for k, v in seqs.items()}
    return seqs if name is None else seqs[name]


def release_entry(name):
    cur, out = None, []
    for ln in open(FNA):
        if ln.startswith(">"):
            if cur:
                break
            if ln[1:].split()[0] == name:
                cur = name
        elif cur:
            out.append(ln.strip())
    assert out, name
    return "".join(out).upper()


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def run(cmd, **kw):
    print("+", " ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, check=True, **kw)


def write_fa(path, d):
    with open(path, "w") as f:
        for k, v in d.items():
            f.write(f">{k}\n{v}\n")


def parse_gff(path, seqname_len):
    rows = []
    for ln in open(path):
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.rstrip("\n").split("\t")
        if f[2] == "CDS":
            rows.append((int(f[3]), int(f[4]), f[6]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = a.out
    work = f"{out}/work"
    os.makedirs(work, exist_ok=True)
    P = "R21093_gene_map"

    # ---- sequences ----
    cpr = read_fa(f"{D}/seq/cpr.fa", "sludge_1_718_C")
    par = read_fa(f"{D}/seq/partner.fa", "bnr_1_2701_L")
    a2 = release_entry("sludge_1_718_C|findel_INS_16_a2")
    a1 = release_entry("sludge_1_718_C|findel_INS_15_a1")
    pcopy = rc(par[PARTNER_COPY[0] - 1:PARTNER_COPY[1]])
    assert pcopy == read_fa(f"{D}/seq/partner_copy_rc.fa", "partner_copy_rc"), "partner copy differs from partner_copy_rc.fa"
    assert a1[:6] == a2[:6] == "TGGCGG" and pcopy[:6] == "TGGCGG"
    L = {"partner": len(pcopy), "cpr_a2": len(a2), "cpr_a1": len(a1)}
    cl, cr = cpr[INS_POS - FLANK:INS_POS], cpr[INS_POS:INS_POS + FLANK]
    p_hi = PARTNER_COPY[1] + FLANK
    win = {"partner": rc(par[PARTNER_COPY[0] - 1 - FLANK:p_hi]), "cpr_a2": cl + a2 + cr, "cpr_a1": cl + a1 + cr}
    write_fa(f"{work}/windows.fa", win)
    write_fa(f"{work}/element_partner.fa", {"partner": pcopy})
    write_fa(f"{work}/element_a2.fa", {"cpr_a2": a2})
    write_fa(f"{work}/element_a1.fa", {"cpr_a1": a1})

    # window position (1-based) -> element coordinate (1 = first element base)
    def el(track, w):
        return w - FLANK

    def contig_pos(track, w):
        """(contig, position) of a window base that is host sequence, else None"""
        n = L[track]
        if track == "partner":
            return "bnr_1_2701_L", p_hi - w + 1          # window base 1 = contig p_hi (reverse strand)
        if w <= FLANK:
            return "sludge_1_718_C", INS_POS - FLANK + w
        if w > FLANK + n:
            return "sludge_1_718_C", INS_POS + (w - FLANK - n)
        return None

    # ---- lift: partner element coordinate -> a2 coordinate (mappy, asm5 base-level alignment) ----
    al = mappy.Aligner(seq=a2, preset="asm5")
    hits = [h for h in al.map(pcopy)]
    assert hits, "no alignment partner copy -> a2"
    h = max(hits, key=lambda x: x.mlen)
    p2a = {}
    for q, r in [(None, None)]:
        pass
    qpos, rpos = h.q_st, h.r_st                         # 0-based
    for n, op in h.cigar:
        if op in (0, 7, 8):
            for k in range(n):
                p2a[qpos + k + 1] = rpos + k + 1
            qpos += n
            rpos += n
        elif op == 1:
            qpos += n
        elif op == 2:
            rpos += n

    def lift(p):                                        # partner element pos -> a2 pos (nearest aligned base)
        for d in range(0, 50):
            for q in (p - d, p + d):
                if q in p2a:
                    return p2a[q]
        return None
    a2p = {v: k for k, v in p2a.items()}

    # ---- tRNAs (tRNAscan-SE -B on each window) ----
    trna = {}
    for t in win:
        fa, o = f"{work}/{t}_win.fa", f"{work}/{t}_trnascan.txt"
        write_fa(fa, {t: win[t]})
        if os.path.exists(o):
            os.remove(o)                                 # tRNAscan-SE hangs on an existing -o file
        run([TRNASCAN, "-B", "-q", "-o", o, fa], stderr=subprocess.DEVNULL)
        rows = []
        for ln in open(o):
            f = ln.split("\t")
            if len(f) > 8 and f[1].strip().isdigit():
                b, e = int(f[2]), int(f[3])
                rows.append((min(b, e), max(b, e), "+" if b < e else "-", f[4].strip(), f[5].strip(), float(f[8])))
        trna[t] = rows

    # ---- element genes: pyrodigal (meta) on the element alone, partner copy, a2 consensus (for the a2 lift), a1 ----
    def orfs(seq):
        g = pyrodigal.GeneFinder(meta=True)
        return [(x.begin, x.end, "+" if x.strand == 1 else "-", x.translate().rstrip("*"), bool(x.partial_begin or x.partial_end)) for x in g.find_genes(seq.encode())]
    eg = {"partner": orfs(pcopy), "cpr_a1": orfs(a1)}

    # ---- host genes: genome annotation (pyrodigal single mode, code 11) cut to the windows ----
    def host_genes(track):
        gff, ctg, seq = (("partner.g11.gff", "bnr_1_2701_L", par) if track == "partner" else ("cpr.g11.gff", "sludge_1_718_C", cpr))
        res = []
        for b, e, s in parse_gff(f"{D}/taxo/{gff}", len(seq)):
            if track == "partner":
                if e < p_hi - len(win[track]) + 1 or b > p_hi:
                    continue
                if not (e < PARTNER_COPY[0] or b > PARTNER_COPY[1]):
                    continue                              # called through the element
                w0, w1 = p_hi - e + 1, p_hi - b + 1
                st = "+" if s == "-" else "-"
            else:
                left = (INS_POS - FLANK + 1, INS_POS)
                right = (INS_POS + 1, INS_POS + FLANK)
                if b <= INS_POS < e:
                    continue                              # spans the insertion point
                if left[0] <= e and b <= left[1]:
                    w0, w1 = b - (INS_POS - FLANK), e - (INS_POS - FLANK)
                elif right[0] <= e and b <= right[1]:
                    w0, w1 = b - INS_POS + FLANK + L[track], e - INS_POS + FLANK + L[track]
                else:
                    continue
                st = s
            prot = translate(seq[b - 1:e] if s == "+" else rc(seq[b - 1:e]))
            res.append((max(1, w0), min(len(win[track]), w1), st, prot.rstrip("*"), w0 < 1 or w1 > len(win[track])))
        return res

    # ---- Pfam on every protein ----
    prots = {}
    allg = []                                            # (track, kind, ws, we, strand, prot, partial)
    for t in win:
        if t == "cpr_a2":
            continue
    for t in ("partner", "cpr_a1"):
        for (b, e, s, p, part) in eg[t]:
            allg.append((t, "element", b + FLANK, e + FLANK, s, p, part))
    for t in ("partner", "cpr_a2"):
        for (b, e, s, p, part) in host_genes(t):
            allg.append((t, "host", b, e, s, p, part))
    for t in ("cpr_a1",):
        for (b, e, s, p, part) in host_genes("cpr_a2"):  # the flanks of a1 = those of a2 (same genome window), shifted by the insert length
            sh = L["cpr_a1"] - L["cpr_a2"] if b > FLANK + L["cpr_a2"] else 0
            allg.append((t, "host", b + sh, e + sh, s, p, part))
    ids = {}
    with open(f"{work}/proteins.faa", "w") as f:
        for i, g in enumerate(allg):
            ids[i] = f"g{i}"
            f.write(f">g{i}\n{g[5] or 'M'}\n")
    dom = f"{work}/pfam.domtbl"
    run([HMMSEARCH, "--cut_ga", "--cpu", "4", "--noali", "--domtblout", dom, PFAM, f"{work}/proteins.faa"], stdout=subprocess.DEVNULL)
    pf = {}
    for ln in open(dom):
        if ln.startswith("#"):
            continue
        f = ln.split()
        pf.setdefault(f[0], []).append((int(f[17]), f[3], float(f[13])))
    pfam = {k: [n for _, n, _ in sorted(v)] for k, v in pf.items()}

    # ---- function class ----
    def classify(doms, aa, t, ws, we, strand, pr):
        d = ",".join(doms)
        if re.search(r"Resolvase|Recombinase|Zn_ribbon_recom", d):
            return "LSR", "LSR"
        if re.search(r"Methylase_S|MTase|Mtase|N6_N4|Eco57I|HSDR_N|ResIII|SNF2|DEAD|HsdM|TaqI|Type_ISP|Helicase_C", d) and aa >= 300:
            if "HSDR_N" in d or "ResIII" in d:
                return "R-M", "HsdR"
            return "R-M", "HsdS / HsdM"
        if re.search(r"DNA_methylase", d):
            return "R-M", "DNA MTase"
        if re.search(r"DUF262|DUF1524|GmrSD|HNH", d):
            return "type IV", "GmrSD-like"
        if re.search(r"HTH_3|HTH_|XRE|Cro", d):
            return "regulator", "XRE regulator"
        if re.search(r"RadC", d):
            return "other", "RadC-like"
        return "", ""

    # manual annotation of element ORFs without a decisive Pfam hit; basis stays in the table (report D1, 2026-11-24)
    MANUAL = [(399, 1307, "-", "R-M", "restriction endonuclease", "report D1: restriction endonuclease, no Pfam hit"),
              (2887, 3192, "-", "hypothetical", "", "report D1: no Pfam hit"),
              (1, 372, "-", "hypothetical", "", "report D1: no Pfam hit"),
              (7769, 8539, "+", "hypothetical", "", "report D1: no Pfam hit")]
    rows = []
    for i, (t, kind, ws, we, strand, prot, partial) in enumerate(allg):
        doms = pfam.get(f"g{i}", [])
        es, ee = el(t, ws), el(t, we)
        cls, lab, basis = "", "", "Pfam 36 --cut_ga" if doms else "no Pfam hit"
        if kind == "element":
            cls, lab = classify(doms, len(prot), t, ws, we, strand, prot)
            if not cls and t == "partner":
                for b, e, s, c, lb, bs in MANUAL:
                    if abs(es - b) <= 8 and abs(ee - e) <= 8 and strand == s:
                        cls, lab, basis = c, lb, bs
            if not cls:
                cls, lab = "hypothetical", ""
            elif kind == "element" and lab == "":
                lab = ",".join(doms[:1])
        else:
            cls, lab = "host", doms[0] if doms else ""
        rows.append(dict(track=t, feature="CDS", kind=kind, win_start=ws, win_end=we, el_start=es, el_end=ee, strand=strand, **{"class": cls},
                         label=lab, pfam=",".join(doms), aa=len(prot), partial=int(partial), basis=basis))
    # the partner element genes lifted to a2 (a2 gene models would carry homopolymer frameshifts)
    for r in list(rows):
        if r["track"] == "partner" and r["kind"] == "element":
            s2, e2 = lift(r["el_start"]), lift(r["el_end"])
            rows.append(dict(r, track="cpr_a2", win_start=s2 + FLANK, win_end=e2 + FLANK, el_start=s2, el_end=e2,
                             basis=r["basis"] + "; coordinates lifted from the partner copy (mappy asm5 alignment)"))
    for t, tr in trna.items():
        for (b, e, s, aa, ac, sc) in tr:
            rows.append(dict(track=t, feature="tRNA", kind="host", win_start=b, win_end=e, el_start=el(t, b), el_end=el(t, e), strand=s, **{"class": "tRNA"},
                             label=f"tRNA-{aa}({ac})", pfam="", aa="", partial=0, basis=f"tRNAscan-SE -B score {sc}"))
    # contig coordinates of host features
    for r in rows:
        r["contig"] = r["contig_start"] = r["contig_end"] = ""
        if r["kind"] == "host":
            c1, p1 = contig_pos(r["track"], r["win_start"])
            c2, p2 = contig_pos(r["track"], r["win_end"])
            r["contig"], r["contig_start"], r["contig_end"] = c1, min(p1, p2), max(p1, p2)
    rows = [r for r in rows if not (r["kind"] == "host" and r["feature"] == "CDS" and any(
        t["track"] == r["track"] and t["feature"] == "tRNA" and min(t["win_end"], r["win_end"]) - max(t["win_start"], r["win_start"]) > 20 for t in rows))]
    # elements of a2: gene calls on a2 itself are not used; flag the a2 track rows
    order = {"partner": 0, "cpr_a2": 1, "cpr_a1": 2}
    rows.sort(key=lambda r: (order[r["track"]], r["win_start"]))
    cols = ["track", "feature", "kind", "contig", "contig_start", "contig_end", "win_start", "win_end", "el_start", "el_end", "strand", "class", "label", "pfam", "aa", "partial", "basis"]
    with open(f"{out}/{P}_genes.csv", "w", newline="") as f:
        w = csv.DictWriter(f, cols)
        w.writeheader()
        w.writerows(rows)

    # ---- ribbons (blastn, pieces of 500 query bases coloured by identity in the plot) ----
    def blast(qn, sn, qfa, sfa, tag, ident):
        o = f"{work}/blast_{tag}.tsv"
        run([BLASTN, "-task", "blastn", "-query", qfa, "-subject", sfa, "-evalue", "1e-5", "-dust", "no", "-perc_identity", str(ident), "-outfmt",
             "6 qstart qend sstart send pident length qseq sseq", "-out", o])
        res = []
        for ln in open(o):
            qs, qe, ss, se, pid, ln_, qseq, sseq = ln.rstrip("\n").split("\t")
            qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
            if se < ss:
                continue                                  # both tracks share the element orientation
            qp, sp, piece = qs, ss, []
            for cq, cs in zip(qseq, sseq):
                piece.append((cq, cs))
                dq, ds = cq != "-", cs != "-"
                if len(piece) >= 500:
                    res.append((qp, qp + sum(c != "-" for c, _ in piece) - 1, sp, sp + sum(c != "-" for _, c in piece) - 1, 100.0 * sum(c == d and c != "-" for c, d in piece) / len(piece), len(piece)))
                    qp += sum(c != "-" for c, _ in piece)
                    sp += sum(c != "-" for _, c in piece)
                    piece = []
            if len(piece) >= 50:
                res.append((qp, qp + sum(c != "-" for c, _ in piece) - 1, sp, sp + sum(c != "-" for _, c in piece) - 1, 100.0 * sum(c == d and c != "-" for c, d in piece) / len(piece), len(piece)))
        return res
    rib = []
    for (ta, tb, qfa, sfa, ident, pair) in (("partner", "cpr_a2", f"{work}/windows_partner.fa", f"{work}/windows_cpr_a2.fa", 70, "partner~cpr_a2"),
                                           ("cpr_a2", "cpr_a1", f"{work}/element_a2.fa", f"{work}/element_a1.fa", 70, "cpr_a2~cpr_a1")):
        if pair == "partner~cpr_a2":
            write_fa(qfa, {"q": win["partner"]})
            write_fa(sfa, {"s": win["cpr_a2"]})
            off_a = off_b = 0
        else:
            off_a = off_b = FLANK                          # element-only blast, window coordinates = element + FLANK
        for (qs, qe, ss, se, pid, n) in blast(ta, tb, qfa, sfa, pair.replace("~", "_"), ident):
            rib.append(dict(pair=pair, track_a=ta, track_b=tb, a_win_start=qs + off_a, a_win_end=qe + off_a, a_el_start=qs + off_a - FLANK, a_el_end=qe + off_a - FLANK,
                            b_win_start=ss + off_b, b_win_end=se + off_b, b_el_start=ss + off_b - FLANK, b_el_end=se + off_b - FLANK, identity_pct=round(pid, 3), aln_cols=n))
    with open(f"{out}/{P}_ribbons.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(rib[0]))
        w.writeheader()
        w.writerows(rib)

    # ---- ticks: consensus (a2) vs partner copy ----
    # read_class of a difference, from the read states of tables/variant_positions.tsv (columns CPRread_* / BNRread_*:
    # a2 = the read has the consensus base, P = the partner copy's base, other = neither, na = not covered):
    #   fixed            every covering CPR read has the consensus base and every covering partner read the partner base
    #   one_cpr_read     the consensus base is in ONE CPR read only and the other covering CPR read(s) do not have it
    #   cpr_reads_split  several CPR reads have the consensus base, at least one has the partner base
    #   partner_reads_split  the partner's own reads hold both states
    def read_class(r):
        c = [v for k, v in r.items() if k.startswith("CPRread") and v != "na"]
        b = [v for k, v in r.items() if k.startswith("BNRread") and v != "na"]
        if c and b and all(v == "a2" for v in c) and all(v == "P" for v in b):
            return "fixed"
        if c.count("a2") == 1 and len(c) > 1:
            return "one_cpr_read"
        if "a2" in b and "P" in b:
            return "partner_reads_split"
        return "cpr_reads_split"

    ticks = []
    for r in csv.DictReader(open(f"{D}/tables/variant_positions.tsv"), delimiter="\t"):
        p = int(r["a2_pos"])
        ticks.append(dict(a2_pos=p, partner_copy_pos=a2p.get(p, ""), a2_base=r["a2"], partner_base=r["partner"], kind=r["kind"], homopolymer_run_a2=r["homopolymer_run_a2"],
                          gene=r["gene"], effect=r["effect_if_partner_state"], in_2read_region=int(p <= REGION_2READ),
                          read_class=read_class(r),
                          reads_agreeing_partner="/".join(k.split("_")[0][:3] + k.split("_")[1] + "=" + v for k, v in r.items() if k.startswith(("CPRread", "BNRread")) and v == "P") or ""))
    with open(f"{out}/{P}_ticks.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(ticks[0]))
        w.writeheader()
        w.writerows(ticks)

    # ---- identity of the two copies: the base-level alignment used for the lift (mappy asm5, partner copy on a2) ----
    cls = collections.Counter(t["read_class"] for t in ticks)
    kinds = collections.Counter("SNV" if t["kind"] == "snv" else "1 bp indel" for t in ticks)
    assert h.NM == len(ticks), (h.NM, len(ticks))        # the difference table and this alignment agree
    with open(f"{out}/{P}_identity.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value", "basis"])
        w.writerow(["aligned_columns", h.blen, "mappy asm5, partner copy (bnr_1_2701_L:590345-600367 rc) on the release consensus sludge_1_718_C|findel_INS_16_a2"])
        w.writerow(["matches", h.mlen, "same alignment"])
        w.writerow(["differences", h.NM, "same alignment (NM) = rows of the ticks table"])
        w.writerow(["identity_pct", round(100 * h.mlen / h.blen, 3), "matches / aligned columns"])
        w.writerow(["snv", kinds["SNV"], "ticks table"])
        w.writerow(["single_base_indels", kinds["1 bp indel"], "ticks table"])
        for k in ("one_cpr_read", "cpr_reads_split", "partner_reads_split", "fixed"):
            w.writerow([f"differences_{k}", cls[k], "ticks table, read_class (read states of tables/variant_positions.tsv)"])

    # ---- read counts ----
    jr = list(csv.DictReader(open(f"{D}/tables/junction_reads_INS_16_a2.tsv"), delimiter="\t"))
    cen = list(csv.DictReader(open(f"{D}/tables/site_read_census_tRNA-Ser.tsv"), delimiter="\t"))
    n_a2 = len(jr)
    # a read carries INS_15_a1 when it holds >= 200 bp of it at >= 0.99 identity. Not `best_element`: read 1374927 has
    # 1,030 bp of a1 at 1.000 next to a longer 0.80 hit to the BND_14 element, which best_element (most aligned bp) picks
    def carries(r, el, min_id=0.99, min_bp=200):
        return any(float(m.group(1)) >= min_id and int(m.group(2)) >= min_bp
                   for m in re.finditer(el + r":\d+-\d+@([0-9.]+)\((\d+)bp\)", r["element_hits"]))
    n_a1 = sum(1 for r in cen if r["class"] in ("clip_L", "clip_R", "cigar_ins") and carries(r, "elem_a1"))
    n_empty = sum(1 for r in cen if r["class"] == "span_empty")
    pr = list(csv.DictReader(open(f"{D}/tables/partner_copy_reads_bnr1.tsv"), delimiter="\t"))
    ident = lambda r: float(r["identity"])
    empty_ids = [r for r in pr if r["big_dels"] and int(r["big_dels"].split(";")[0] or 0) >= 10000]
    j1 = [r for r in pr if r["spans_J1_2kb"] == "1" and ident(r) >= 0.99]
    j2 = [r for r in pr if r["spans_J2_2kb"] == "1" and ident(r) >= 0.99]
    cls = list(csv.DictReader(open(f"{D}/tables/bnr1_element_reads_classified.tsv"), delimiter="\t"))
    through = [r for r in cls if int(r["elem_bp"]) >= L["partner"] - 5 and r["L_class"] == "partner_flank" and r["R_class"] == "partner_flank"]
    tr_by = {t: {(x[3], x[4]): x for x in trna[t]} for t in trna}
    meta = []

    # organism of the CPR tracks: the ggKbase group first (the CPR lineage name of the paper since 2026-12-18, bench/cpr_names.py), then the GTDB
    # names. Changed in the text only: this script was run once (2026-11-24) and its tables were NOT regenerated, R21093_gene_map_tracks.csv and the
    # copies of it still hold "Patescibacteriota, Minisyncoccia, family GWA2-44-9" in this column; the figure's track name is drawn from cpr_names.
    def tm(track, organism, lineage, genome, sample, coords, **kv):
        meta.append(dict(track=track, organism=organism, gtdb_lineage=lineage, genome=genome, sample=sample, window=coords, element_length=L[track], flank_bp=FLANK, **kv))
    tm("partner", "Acidimicrobiia (Actinomycetota), genus JAGPDB01", "d__Bacteria;p__Actinomycetota;c__Acidimicrobiia;o__IMCC26256;f__JAGPDB01;g__JAGPDB01;s__", "bnr_1_2701_L", "bnr_1",
       f"bnr_1_2701_L:{PARTNER_COPY[0] - FLANK}-{p_hi} (reverse complement; copy {PARTNER_COPY[0]}-{PARTNER_COPY[1]}, minus strand)",
       reads_junction_J1=len(j1), reads_junction_J2=len(j2), reads_through_copy=len(through), reads_empty_site=len(empty_ids), reads_with_element=len({r["read"] for r in j1 + j2 + through}),
       read_ids="J1:" + ",".join(r["read"].split(".")[-1] for r in j1) + ";J2:" + ",".join(r["read"].split(".")[-1] for r in j2) + ";through:" + ",".join(r["read"].split(".")[-1] for r in through) + ";empty:" + ",".join(r["read"].split(".")[-1] for r in empty_ids),
       counts_from="tables/partner_copy_reads_bnr1.tsv (spans_J1_2kb / spans_J2_2kb at identity >= 0.99, big_dels >= 10 kb = empty site); tables/bnr1_element_reads_classified.tsv (whole copy with flank on both sides)",
       note="element in the contig assembly (hifiasm); tRNA-Ser(GGA) on the + strand of the contig")
    tm("cpr_a2", "Yanofskybacteria (CPR; GTDB Patescibacteriota, Minisyncoccia, family GWA2-44-9)", "d__Bacteria;p__Patescibacteriota;c__Minisyncoccia;f__GWA2-44-9", "sludge_1_718_C", "sludge_1",
       f"sludge_1_718_C:{INS_POS - FLANK + 1}-{INS_POS} + INS_16_a2 consensus + {INS_POS + 1}-{INS_POS + FLANK}",
       reads_with_element=n_a2, reads_other_allele=n_a1, reads_empty_site=n_empty, counts_from="tables/junction_reads_INS_16_a2.tsv (a2 reads); tables/site_read_census_tRNA-Ser.tsv (clip / cigar_ins reads holding >= 200 bp of elem_a1 at >= 0.99; class span_empty)",
       note="ELEMENT-PRESENT ALLELE BUILT FROM THE FLANKS AND THE INSERT; the genome assembly holds the EMPTY site (AF 0.14, record sludge_1_718_C|findel_INS_16_a2, insertion 463525|463526); element consensus has homopolymer errors in positions 1-2912 (13 of 15 differences to the partner copy)")
    tm("cpr_a1", "Yanofskybacteria (CPR; GTDB Patescibacteriota, Minisyncoccia, family GWA2-44-9)", "d__Bacteria;p__Patescibacteriota;c__Minisyncoccia;f__GWA2-44-9", "sludge_1_718_C", "sludge_1",
       f"same flanks + INS_15_a1 ({L['cpr_a1']} bp)", reads_with_element=n_a1, reads_other_allele=n_a2, reads_empty_site=n_empty, counts_from="tables/site_read_census_tRNA-Ser.tsv",
       note="second allele of the same site (release record findel_INS_15_a1); LSR 76.6 % aa identical to a2; flank genes as in cpr_a2")
    with open(f"{out}/{P}_tracks.csv", "w", newline="") as f:
        w = csv.DictWriter(f, sorted({k for m in meta for k in m}, key=lambda k: list(meta[0]).index(k) if k in meta[0] else 99 + len(k)))
        w.writeheader()
        w.writerows(meta)

    # ---- tRNA 3' ends (tRNA sense, last 20 nt + 6 nt downstream = the first element-side bases are NOT part of the tRNA) ----
    te = []
    for t in ("partner", "cpr_a2", "cpr_a1"):
        n = L[t]
        for (b, e, s, aa, ac, sc) in trna[t]:
            if b > FLANK + n + 3 or b < FLANK + n - 3:
                continue                                   # only the tRNA abutting the element
            seg = win[t][b - 1:e]
            seq = rc(seg) if s == "-" else seg
            te.append(dict(track=t, trna=f"tRNA-{aa}({ac})", strand_in_element_orientation=s, tRNA_length=e - b + 1, trna_3prime_20nt=seq[-20:], acceptor_end=seq[-6:],
                           element_last_14nt_before_tRNA=win[t][FLANK + n - 14:FLANK + n],
                           note="tRNA 3' end in tRNA sense (5'->3'); the element is inserted immediately 3' of the acceptor end CCGCCA; element sequence in element orientation"))
    te.append(dict(track="element_distal_end", trna="element bases 1-20 (reverse complement = tRNA-like 3' end)", strand_in_element_orientation="", tRNA_length="",
                   trna_3prime_20nt=rc(a2[:20]), acceptor_end=rc(a2[:6]), element_last_14nt_before_tRNA="", note="rc of element 1-20 in a2: ends in CCGCCA"))
    with open(f"{out}/{P}_trna_ends.csv", "w", newline="") as f:
        w = csv.DictWriter(f, list(te[0]))
        w.writeheader()
        w.writerows(te)
    print("done", out, "a2", L["cpr_a2"], "partner", L["partner"], "a1", L["cpr_a1"], "n_genes", len(rows), "ribbons", len(rib), file=sys.stderr)


if __name__ == "__main__":
    main()
