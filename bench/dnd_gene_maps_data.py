#!/usr/bin/env python
"""Source data of bench/plot_dnd_gene_maps.py: the gene maps of three InDel records of release complete_indels_2026-11-24
that carry the DNA phosphorothioation cluster DndABCDE (screen: F/dnd_screen/2026-12-12).

  a  madison_200702a_39_C findel_INS_5   50,227 bp, an integrative conjugative element (ICE), drawn REVERSE-COMPLEMENTED
  b  madison_200702b_595_C findel_DEL_13 50,228 bp, the same ICE in the other sample (opposite orientation)
  c  madison_210120a_177_C findel_DEL_40 90,623 bp, the element of pair L7 of Figure 5d (large serine recombinase)

  genes   THE gene set = context_genes.tsv of the side analysis (release/indel_mobility_gene_2026-11-24_sides; coordinates
          relative to the first base of the element, a flank gene is <= 0 or > element length); the element genes and the
          flank genes that overlap a --flank bp window on each side. Names come from the record's own annotation table
          (annot/sv_genes.tsv, joined by >= 50 % overlap on the same strand); a flank gene has no annotation (grey, no
          name). Dnd genes = dnd_gene_hits.tsv (score >= 100 or gene in DndB..DndE), other defense systems =
          DefenseFinder / MacSyFinder best_solution.tsv (joined by protein id). Class and label rules: classify().
          draw_start / draw_end / draw_strand = the coordinates as drawn (track a is reverse-complemented:
          x' = L + 1 - x, strands flipped).
  sites   the single-base differences between the two ICE copies: minimap2 -x asm5 -c --cs of record a against record b
          (sequences: complete_indels_ge500bp.fna), every 1-bp indel of the cs tag; coordinates in the frame of each
          record (1-based; INS = the base before) and as drawn.

usage (env sv_bench / finddel with samtools + minimap2 in PATH): python bench/dnd_gene_maps_data.py [--out DIR] [--flank 3000]
writes DIR/dnd_gene_maps_source_data.csv (one row per drawn gene), DIR/dnd_gene_maps_sites_source_data.csv
"""
import argparse
import csv
import os
import re
import subprocess

F = "/groups/banfield/projects/multienv/findel"
REL = f"{F}/release/complete_indels_2026-11-24"
SIDES = f"{F}/release/indel_mobility_gene_2026-11-24_sides"
SCREEN = f"{F}/dnd_screen/2026-12-12"
BIN = "/home/shuaiw/miniconda3/envs/finddel/bin"
ANNOT = f"{F}/batch/runs/2026-11-13_3323e5a/sludge_madison"

# (panel, rec, record_uid, drawn reverse-complemented)
TRACKS = [("a", "R21800", "madison_200702a_39_C|findel_INS_5", 1),
          ("b", "R22228", "madison_200702b_595_C|findel_DEL_13", 0),
          ("c", "R22332", "madison_210120a_177_C|findel_DEL_40", 0)]

# bench/plot_fig5_lsr_host.py HAND (Pfam -> short name) for the non-Dnd, non-defense entries used on this element
HAND = {"Radical_SAM": "radical SAM", "Fer4_12": "radical SAM", "tRNA-synt_2d": "tRNA synth.", "Endonuclease_NS": "endonuclease",
        "Response_reg": "resp. reg.", "TPR_16": "TPR", "Patatin": "patatin", "FAD_binding_4": "FAD-binding",
        "Sigma54_activat": "sigma-54", "UvrD-helicase": "UvrD helicase", "TetR_N": "TetR", "MarR_2": "MarR"}
# a / b: product -> short name (only informative genes; DUF-only genes are never labelled)
PRODUCT_LABELS = [(r"^Putative helicase", "helicase"), (r"^DNA 3'-5' helicase", "helicase"), (r"^ATP-binding protein$", "ATPase 1,466 aa", 1000),
                  (r"^Calcineurin-like phosphoesterase", "phosphoesterase"), (r"^Transcriptional regulator, TetR", "TetR"),
                  (r"lysR-type", "LysR"), (r"^Type VI secretion protein", "T6SS protein"),
                  (r"^Endonuclease/exonuclease/phosphatase", "endonuclease"), (r"^Patatin$", "patatin"),
                  (r"^Sigma-54-dependent", "sigma-54"), (r"^Cysteine desulfurase", "DndA")]
GENE_LABELS = {"radC": "RadC"}
DEFENSE_LABEL = {"AbiEii": "AbiEii", "AbiEi_3": "AbiEi", "Cyclase_II": "CD-NTase", "bacHORMA_1": "HORMA", "TRIP13": "TRIP13",
                 "Sensing_SAVED": "SAVED"}
GROUP = {"AbiEii": "AbiE", "AbiEi_3": "AbiE", "Cyclase_II": "CBASS type III", "bacHORMA_1": "CBASS type III",
         "TRIP13": "CBASS type III", "Sensing_SAVED": "CBASS type III"}
CLASSES = ["DNA phosphorothioation (Dnd)", "other defense system", "recombinase", "transposase", "conjugation (T4SS, T4CP)",
           "replication / partition", "other annotated gene", "unknown", "flanking gene (genome)"]


def tsv(fn):
    with open(fn) as fh:
        lines = [x for x in fh if not x.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def classify(g, an, dnd, defense):
    """(class, label, italic, group) of one element gene; an = its annotation row (dict) or None."""
    prod, gene, pf = (an["product"], an["gene"], an["pfam"]) if an else ("", "", "")
    cons = an["annotation_conjscan"] if an else ""
    pfs = [p for p in pf.split(";") if p]
    if g["protein"] in dnd:
        n = dnd[g["protein"]]
        return CLASSES[0], n, 0, ""
    if "phosphorothioation-associated" in prod:
        return CLASSES[0], "PT MTase", 0, ""
    if g["protein"] in defense:
        n = defense[g["protein"]]
        return CLASSES[1], DEFENSE_LABEL.get(n, n), 0, GROUP.get(n, "")
    if prod == "Integrase":
        return CLASSES[2], "Int (YR)", 0, ""
    if "Phage_int_SAM_1" in pfs:
        return CLASSES[2], "YR", 0, ""
    if "Resolvase" in pfs and "Recombinase" in pfs:
        return CLASSES[2], "LSR", 0, ""
    if "ransposase" in prod:
        return CLASSES[3], "Tnp", 0, ""
    if cons or re.match(r"trb|traG|virB4|eexN", gene):
        if "conjugative DNA transfer" in prod:
            return CLASSES[4], "T4CP", 0, ""
        return CLASSES[4], gene, 1, ""
    if "conjugative DNA transfer" in prod:
        return CLASSES[4], "T4CP", 0, ""
    if gene == "repA":
        return CLASSES[5], "RepA", 0, ""
    if "Chromosome-partitioning ATPase Soj" in prod:
        return CLASSES[5], "ParA", 0, ""
    if gene == "parB":
        return CLASSES[5], "ParB", 0, ""
    if prod.startswith("ParB/Sulfiredoxin"):
        return CLASSES[5], "ParB-like", 0, ""
    if prod and prod != "hypothetical protein" and not prod.startswith("(5' truncated) hypo"):
        pass
    elif not pfs:
        return CLASSES[7], "", 0, ""
    lab = GENE_LABELS.get(gene) or next((x[1] for x in PRODUCT_LABELS if re.search(x[0], prod)
                                        and (len(x) < 3 or int(g["aa_len"]) >= x[2])), "")
    if not lab:
        lab = next((HAND[p] for p in pfs if p in HAND), "")
    return CLASSES[6], lab, 0, ""


def cs_indels(paf_lines):
    """1-bp indels of the cs tags: [(tpos_1based, qpos_fwd_1based, kind, base, strand)]; a '+' event: the base before it."""
    out = []
    for ln in paf_lines:
        f = ln.split("\t")
        strand, qlen, qs, qe, ts = f[4], int(f[1]), int(f[2]), int(f[3]), int(f[7])
        cs = next(x for x in f[12:] if x.startswith("cs:Z:"))[5:]
        t, q = ts, 0                                  # 0-based offsets into target / along the aligned query strand
        for op, seq in re.findall(r"([:*+\-~])([A-Za-z0-9]+)", cs):
            if op == ":":
                n = int(seq); t += n; q += n
            elif op == "*":
                t += 1; q += 1
            elif op == "+":                           # bases only in the query
                qf = qs + q if strand == "+" else qe - q    # fwd 1-based query position of the first inserted base
                if len(seq) == 1:
                    out.append((t, qf, "INS_in_a", seq.upper(), strand))
                q += len(seq)
            elif op == "-":                           # bases only in the target
                if len(seq) == 1:
                    qf = qs + q if strand == "+" else qe - q + 1      # the query base before the gap (fwd frame)
                    out.append((t + 1, qf, "DEL_in_a", seq.upper(), strand))
                t += len(seq)
            else:
                raise SystemExit(f"cs op {op} not handled")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=f"{F}/bench/figures/dnd_gene_maps")
    ap.add_argument("--flank", type=int, default=3000)
    a = ap.parse_args()
    os.makedirs(f"{a.out}/work", exist_ok=True)
    recs = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv")
            if r["record_uid"] in {t[2] for t in TRACKS}}
    ctx = {}
    for g in tsv(f"{SIDES}/context_genes.tsv"):
        if g["rec"] in {t[1] for t in TRACKS}:
            ctx.setdefault(g["rec"], []).append(g)
    dnd = {h["protein"]: h["gene"] for h in tsv(f"{SCREEN}/dnd_gene_hits.tsv")
           if h["rec"] in ctx and (float(h["score"]) >= 100 or h["gene"] in ("DndB", "DndC", "DndD", "DndE"))}
    defense = {}
    for h in tsv(f"{SCREEN}/three_elements/defensefinder_all_models/best_solution.tsv"):
        n = h["gene_name"].split("__")[-1]
        if not h["gene_name"].startswith("Dnd__"):
            defense[h["hit_id"]] = n
    rows = []
    for panel, rec, uid, flip in TRACKS:
        r = recs[uid]
        L = int(r["inserted_bp"] if r["type"] == "INS" else r["removed_bp"])
        genome = r["genome_id"]
        ann = [x for x in tsv(f"{ANNOT}/{genome}/annot/sv_genes.tsv") if x["sv_id"] == r["record_id"]]
        gl = sorted(ctx[rec], key=lambda g: int(g["start"]))
        for g in gl:
            s, e = int(g["start"]), int(g["end"])
            if e < -a.flank or s > L + a.flank:
                continue
            an = None
            if g["class"] == "in_element":
                best = 0
                for x in ann:
                    ov = min(e, int(x["end"])) - max(s, int(x["start"])) + 1
                    if x["strand"] == g["strand"] and ov >= 0.5 * (e - s + 1) and ov > best:
                        an, best = x, ov
            if g["class"] == "in_element":
                cls, lab, ital, grp = classify(g, an, dnd, defense)
            else:
                cls, lab, ital, grp = CLASSES[8], "", 0, ""
            if g["protein"] in ("R22228_016", "R22228_017"):
                grp = "DndD (split)"
            ds, de = (L + 1 - e, L + 1 - s) if flip else (s, e)
            dstr = ({"+": "-", "-": "+"}[g["strand"]]) if flip else g["strand"]
            rows.append([panel, rec, uid, genome, r["type"], L, r["start"], r["end"], r["af"], r["support"], flip,
                         g["protein"], g["class"], g["part"], s, e, g["strand"], ds, de, dstr, g["aa_len"],
                         an["product"] if an else "", an["gene"] if an else "", an["pfam"] if an else "",
                         an["annotation_conjscan"] if an else "", cls, lab, ital, grp])
    hdr = ["panel", "rec", "record_uid", "genome", "type", "element_bp", "genome_start", "genome_end", "af", "support",
           "drawn_reverse_complemented", "protein", "context_class", "part", "start", "end", "strand", "draw_start",
           "draw_end", "draw_strand", "aa_len", "product", "gene", "pfam", "conjscan", "class", "label", "label_italic",
           "group"]
    with open(f"{a.out}/dnd_gene_maps_source_data.csv", "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(hdr)
        w.writerows(rows)
    print(f"{a.out}/dnd_gene_maps_source_data.csv: {len(rows)} genes")
    for panel, *_ in TRACKS:
        c = {}
        for x in rows:
            if x[0] == panel:
                c[x[25]] = c.get(x[25], 0) + 1
        print("  ", panel, c)

    # the single-base differences between the ICE copies (a vs b)
    ua, ub = TRACKS[0][2], TRACKS[1][2]
    W = f"{a.out}/work"
    for u, fn in ((ua, "a.fa"), (ub, "b.fa")):
        with open(f"{W}/{fn}", "w") as fo:
            fo.write(subprocess.run([f"{BIN}/samtools", "faidx", f"{REL}/complete_indels_ge500bp.fna", u], check=True,
                                    capture_output=True, text=True).stdout)
    paf = subprocess.run([f"{BIN}/minimap2", "-x", "asm5", "-c", "--cs", f"{W}/b.fa", f"{W}/a.fa"], check=True,
                         capture_output=True, text=True).stdout.strip().split("\n")
    open(f"{W}/a_vs_b.paf", "w").write("\n".join(paf) + "\n")
    ev = cs_indels(paf)
    La, Lb = int(recs[ua]["inserted_bp"]), int(recs[ub]["removed_bp"])
    sites = []
    for tpos, qpos, kind, base, strand in sorted(ev):
        sites.append([ub, "single_base_difference", tpos, tpos, 0, tpos, kind, base, f"a vs b, alignment strand {strand}"])
        sites.append([ua, "single_base_difference", qpos, qpos, 1, La + 1 - qpos, kind, base, f"a vs b, alignment strand {strand}"])
    with open(f"{a.out}/dnd_gene_maps_sites_source_data.csv", "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["record_uid", "feature", "start", "end", "drawn_reverse_complemented", "draw_pos", "kind_relative_to_a",
                    "base", "note"])
        w.writerows(sites)
    print(f"{a.out}/dnd_gene_maps_sites_source_data.csv: {len(sites)} rows ({len(ev)} differences; b frame: "
          f"{[e[0] for e in sorted(ev)]}); L_a {La}, L_b {Lb}")


if __name__ == "__main__":
    main()
