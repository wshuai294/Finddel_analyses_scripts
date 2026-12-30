#!/usr/bin/env python
"""Source data of bench/plot_dnd_fgh_gene_maps.py: one chromosomal locus of two circular Methanocatella smithii genomes of one
human gut sample (humangut_1), which carry two alternative gene cassettes there:

  upper  humangut_1_367_C   2,152 bp cassette (RM type II), genome 1,621,803-1,623,954 (record side R32255)
  lower  humangut_1_430_C   12,982 bp cassette (DndFGH, RM type IV), genome 1,335,969-1,348,950 (record side R32343), drawn
         REVERSE-COMPLEMENTED (x' = L + 1 - x within the cassette frame, strands flipped): same gene order as the upper track.

Each track is the genome's OWN sequence (the removed side of its release record humangut_1_367_C|findel_REP_73 /
humangut_1_430_C|findel_REP_42 of complete_indels_2026-11-24). The two records are one difference between the two strains: every
junction-spanning read carries either the 367 flanks with the 2,152 bp cassette or the 430 flanks with the 12,982 bp cassette
(dnd_screen/2026-12-12/fgh_elements/README.txt), so no allele frequency is given.

  genes     THE gene set = context_genes.tsv of the side analysis (release/indel_mobility_gene_2026-11-24_sides; coordinates relative
            to the first base of the cassette, a flank gene is <= 0 or > cassette length; 5 kb of flank each side).
  Dnd names   the restriction genes are LABELLED DndF, DndG, DndH (the name of the current literature); the DefenseFinder profiles
            that call them are named DptF, DptG, DptH (the dpt names of Xu et al. 2010, Salmonella enterica Cerro 87), and the
            column dnd_gene keeps that profile name verbatim (DND_LABEL maps it to the label).
  names     Dnd genes = dnd_screen/2026-12-12/dnd_gene_hits.tsv; other defense systems = fgh_elements/df/best_solution.tsv
            (DefenseFinder 2.0.2 models, MacSyFinder); Pfam 36 (hmmscan --cut_ga --domtblout) = fgh_elements/fgh.pfam.domtbl
            (cassette and flank_edge proteins) and fgh_elements/flank.pfam.domtbl (every flank gene of the two drawn sides,
            translated from context.fna at the context_genes.tsv coordinates).
  RM type IV  the two last genes of the 12,982 bp cassette. The 594 aa gene is DefenseFinder's own call (RM_Type_IV__Type_IV_21,
            score 420; label McrB-like). The 614 aa gene after it is assigned BY HAND (column note): Pfam DUF2357 + PDDEXK_7, its
            only DefenseFinder profile hits are CnuC (the McrC homologue of CoCoNuT systems; best 68.2, below the GA of 200), so
            the pair has the McrB + McrC layout; label McrC-like, same class and bracket.
  RM type II  the MTase label carries its modification and recognition sequence, "MTase (m6A, GATC)": assigned by homology
            (DEF_NOTE, column note; REBASE + Pfam, fgh_questions/q3), not measured.
  labels    only the informative genes; flank genes are named from Pfam (FLANK_LABEL; a gene with no Pfam or only a DUF has no
            name) and labelled on the upper track only (the same genes are on both tracks, joined by the bands of the figure).
            SRP54_N + SRP54 GTPase at the C-terminus without the M domain = FtsY.
  ANI       skani dist of the two genome FASTAs (column genome_fasta of the release table), column ani_percent of every row.
  flanks    nucleotide identity of the 5 kb on each side of the cassette between the two genomes: minimap2 -x asm20 -c --cs of the
            lower genome's context (cassette + 5 kb flanks, context.fna) on the upper genome's; one alignment per flank;
            identity = matches / (matches + mismatches) of the aligned columns, the indels are listed apart (positions relative to
            the cassette of the upper genome: <= 0 = left flank, counted from the last flank base = 0; right flank from 1).

  blocks    the same alignments cut at every indel of >= BLOCK_GAP bp: one row per aligned block with its interval in each genome
            (relative to that genome's cassette, in the drawn orientation). The figure draws one band per block, so a segment
            that only one genome has (here 472 bp of the left flank of the upper genome = one gene, a paralogue of its
            neighbour) shows as a gap between two bands.

usage (samtools + minimap2 of env finddel): python bench/dnd_fgh_gene_maps_data.py [--out DIR]
writes DIR/dnd_fgh_gene_maps_source_data.csv (one row per drawn gene), DIR/dnd_fgh_gene_maps_flank_identity_source_data.csv
(one row per flank), DIR/dnd_fgh_gene_maps_flank_blocks_source_data.csv (one row per aligned block)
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
EL = f"{SCREEN}/fgh_elements"
SKANI = "/shared/software/bin/skani"
BIN = "/home/shuaiw/miniconda3/envs/finddel/bin"
FLANK = 5000
BLOCK_GAP = 50

# (track, rec, record_uid, side, drawn reverse-complemented)
TRACKS = [("upper", "R32255", "humangut_1_367_C|findel_REP_73", "removed", 0),
          ("lower", "R32343", "humangut_1_430_C|findel_REP_42", "removed", 1)]
CLASSES = ["DNA phosphorothioation (Dnd)", "methylation-based defense system", "other annotated gene", "flanking gene (genome)"]
DEF_LABEL = {"Type_IV_21": "McrB-like", "Type_II_MTases_FAM_4": "MTase (m6A, GATC)", "Type_II_REase32": "REase"}
DEF_GROUP = {"Type_IV_21": "RM type IV", "Type_II_MTases_FAM_4": "RM type II", "Type_II_REase32": "RM type II"}
# flank genes: Pfam -> name (first match)
FLANK_LABEL = [("NUDIX", "NUDIX"), ("RE_NgoFVII", "nuclease-helicase"), ("SRP54", "FtsY"), ("PGA_cap", "CapA-like"),
               ("SNF", "Na+ symporter"), ("Tautomerase", "tautomerase"), ("dUTPase", "dUTPase-like"),
               ("TPP_enzyme_N", "TPP enzyme")]
# modification and recognition sequence of the RM type II pair: BY HOMOLOGY, not measured (the sample has no kinetics). Evidence:
# dnd_screen/2026-12-12/fgh_questions/q3/q_vs_all.m8 (diamond blastp against the REBASE protein sets of 2026-12-12) and Pfam 36.
DEF_NOTE = {
    "Type_II_MTases_FAM_4": ("m6A at GATC by homology: Pfam MethyltransfD12 (Dam class, N6-adenine; DPPY motif); 99.7 % aa to the "
                             "putative MTases of M. smithii DSM 2374 and GRAZ-2 (REBASE M.Msm2374ORF2344P, M.MsmGRAZ2ORFAP); "
                             "characterized REBASE relatives all recognise GATC (M.TspX514I 54.2 %, M.MjaIII 50.5 %, M1.MboI 44.6 %)"),
    "Type_II_REase32": ("GATC by homology: Pfam DpnII; characterized REBASE relatives MjaIII 36.7 %, DpnII 34.9 %, MboI 33.6 % aa "
                        "(all cut unmethylated GATC)"),
}
# DefenseFinder profile name -> label of the figure (same genes; see "Dnd names" above)
DND_LABEL = {"DptF": "DndF", "DptG": "DndG", "DptH": "DndH"}
MCRC_NOTE = ("assigned by hand: DUF2357 + PDDEXK_7, best DefenseFinder profile CnuC (McrC homologue) 68.2 < GA 200, "
             "next to the RM_Type_IV__Type_IV_21 gene")


def tsv(fn):
    with open(fn) as fh:
        lines = [x.rstrip("\r\n") + "\n" for x in fh if not x.startswith("#") and x.strip()]
    return list(csv.DictReader(lines, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=f"{F}/bench/figures/dnd_fgh_gene_maps")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    recs = {}
    for r in tsv(f"{REL}/complete_indels_ge500bp.tsv"):
        r = {k.strip(): v.strip() for k, v in r.items()}
        if r["record_uid"] in {t[2] for t in TRACKS}:
            recs[r["record_uid"]] = r
    ctx = {}
    for g in tsv(f"{SIDES}/context_genes.tsv"):
        if g["rec"] in {t[1] for t in TRACKS}:
            ctx.setdefault(g["rec"], []).append(g)
    dpt = {h["protein"]: h["gene"] for h in tsv(f"{SCREEN}/dnd_gene_hits.tsv") if h["rec"] in ctx}
    defense = {h["hit_id"]: h["gene_name"].split("__")[-1] for h in tsv(f"{EL}/df/best_solution.tsv")}
    pfam = {}
    for fn in ("fgh.pfam.domtbl", "flank.pfam.domtbl"):
        for ln in open(f"{EL}/{fn}"):
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.split()
            pfam.setdefault(f[3], [])
            if f[0] not in pfam[f[3]]:
                pfam[f[3]].append(f[0])
    fa = [recs[t[2]]["genome_fasta"] for t in TRACKS]
    out = subprocess.run([SKANI, "dist", fa[0], fa[1]], check=True, capture_output=True, text=True).stdout.strip().split("\n")
    ani = dict(zip(out[0].split("\t"), out[1].split("\t")))["ANI"]
    rows = []
    for track, rec, uid, side, rc in TRACKS:
        r = recs[uid]
        L = int(r["inserted_bp"] if side == "inserted" else r["removed_bp"])
        for g in sorted(ctx[rec], key=lambda g: int(g["start"])):
            s, e = int(g["start"]), int(g["end"])
            pf = sorted(pfam.get(g["protein"], []))
            cls, lab, grp, dnd, dfg, note = CLASSES[3], "", "", "", "", ""
            if g["protein"] in dpt:
                cls, dnd = CLASSES[0], dpt[g["protein"]]
                lab = DND_LABEL.get(dnd, dnd)
            elif g["protein"] in defense:
                cls, dfg = CLASSES[1], defense[g["protein"]]
                lab, grp = DEF_LABEL[dfg.split("__")[-1]], DEF_GROUP.get(dfg.split("__")[-1], "")
                note = DEF_NOTE.get(dfg.split("__")[-1], "")
            elif g["class"] == "in_element" and "PDDEXK_7" in pf and "DUF2357" in pf:
                cls, lab, grp, note = CLASSES[1], "McrC-like", "RM type IV", MCRC_NOTE
            elif g["class"] == "in_element":
                cls = CLASSES[2]
            elif track == "upper":              # flank genes: labelled once, on the upper track
                lab = next((n for p, n in FLANK_LABEL if p in pf), "")
            if dnd == "DptH":
                grp = "DndH (two ORFs)"
            ds, de = (L + 1 - e, L + 1 - s) if rc else (s, e)
            dstr = {"+": "-", "-": "+"}[g["strand"]] if rc else g["strand"]
            rows.append([track, rec, uid, r["genome_id"], r["tax_species"], ani, L, r["start"], r["end"], rc,
                         g["protein"], g["class"], s, e, g["strand"], ds, de, dstr, g["aa_len"], ";".join(pf), dfg, dnd, cls, lab,
                         0, grp, note])
    hdr = ["track", "rec", "record_uid", "genome", "species", "ani_percent", "cassette_bp", "genome_start", "genome_end",
           "drawn_reverse_complemented", "protein", "context_class", "start", "end", "strand", "draw_start", "draw_end",
           "draw_strand", "aa_len", "pfam", "defensefinder_gene", "dnd_gene", "class", "label", "label_italic", "group", "note"]
    fn = f"{a.out}/dnd_fgh_gene_maps_source_data.csv"
    with open(fn, "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(hdr)
        w.writerows(rows)
    print(f"{fn}: {len(rows)} genes")
    for track, rec, *_ in TRACKS:
        c = {}
        for x in rows:
            if x[1] == rec:
                c[x[22]] = c.get(x[22], 0) + 1
        print("  ", track, rec, c)
    print("  ANI", ani)

    # identity of the two flanks between the genomes (frame of the upper track)
    W = f"{a.out}/work"
    os.makedirs(W, exist_ok=True)
    (tu, ru, uu, _, _), (tl, rl, ul, _, _) = TRACKS
    for rec in (ru, rl):
        with open(f"{W}/{rec}.ctx.fa", "w") as fo:
            fo.write(subprocess.run([f"{BIN}/samtools", "faidx", f"{SIDES}/context.fna", rec], check=True, capture_output=True,
                                    text=True).stdout)
    paf = subprocess.run([f"{BIN}/minimap2", "-x", "asm20", "-c", "--cs", f"{W}/{ru}.ctx.fa", f"{W}/{rl}.ctx.fa"], check=True,
                         capture_output=True, text=True).stdout.strip().split("\n")
    open(f"{W}/flanks.paf", "w").write("\n".join(paf) + "\n")
    Lu, Ll = int(recs[uu]["removed_bp"]), int(recs[ul]["removed_bp"])
    rcl = TRACKS[1][4] != TRACKS[0][4]                         # the lower track is drawn in the other orientation
    out, blocks = {}, []
    for ln in paf:
        f = ln.split("\t")
        ts, te = int(f[7]), int(f[8])
        side = "left" if te <= FLANK else "right" if ts >= FLANK + Lu else None
        if side is None or side in out:
            raise SystemExit(f"unexpected flank alignment: {f[:11]}")
        off = FLANK if side == "left" else FLANK + Lu          # 0-based target offset -> position relative to the cassette
        if (f[4] == "-") != rcl:
            raise SystemExit(f"alignment strand {f[4]} does not fit the drawn orientation of the lower track")
        cs = next(x for x in f[12:] if x.startswith("cs:Z:"))[5:]
        t, m, mm, ind = ts, 0, 0, []
        q = int(f[1]) - int(f[3]) if rcl else int(f[2])        # 0-based offset in the lower context as drawn
        qoff = FLANK if side == "left" else FLANK + Ll
        b0 = (t, q)

        def close(t1, q1):
            blocks.append([side, len([b for b in blocks if b[0] == side]) + 1, recs[uu]["genome_id"], b0[0] + 1 - off, t1 - off,
                           recs[ul]["genome_id"], b0[1] + 1 - qoff, q1 - qoff])
        for op, v in re.findall(r"([:*+\-])([A-Za-z0-9]+)", cs):
            if op == ":":
                m += int(v); t += int(v); q += int(v)
            elif op == "*":
                mm += 1; t += 1; q += 1
            else:
                if len(v) >= BLOCK_GAP:
                    close(t, q)
                if op == "+":                                   # bases only in the lower genome, after position t - off
                    ind.append(f"only_in_{recs[ul]['genome_id']}:{len(v)}bp@{t - off}")
                    q += len(v)
                else:                                           # bases only in the upper genome
                    ind.append(f"only_in_{recs[uu]['genome_id']}:{len(v)}bp@{t + 1 - off}..{t + len(v) - off}")
                    t += len(v)
                if len(v) >= BLOCK_GAP:
                    b0 = (t, q)
        close(t, q)
        out[side] = [side, recs[uu]["genome_id"], recs[ul]["genome_id"], FLANK, ts + 1 - off, te - off, m, mm,
                     f"{100 * m / (m + mm):.2f}", len(ind), ";".join(ind), "minimap2 -x asm20 -c --cs"]
    fn2 = f"{a.out}/dnd_fgh_gene_maps_flank_identity_source_data.csv"
    with open(fn2, "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["flank", "genome_upper", "genome_lower", "flank_bp", "aligned_start", "aligned_end", "matches", "mismatches",
                    "identity_percent", "n_indels", "indels", "method"])
        w.writerows([out["left"], out["right"]])
    print(fn2)
    fn3 = f"{a.out}/dnd_fgh_gene_maps_flank_blocks_source_data.csv"
    blocks.sort(key=lambda b: (b[0] != "left", b[3]))
    for i, b in enumerate(blocks):
        b[1] = 1 + sum(1 for x in blocks[:i] if x[0] == b[0])
    with open(fn3, "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["flank", "block", "genome_upper", "upper_start", "upper_end", "genome_lower", "lower_start", "lower_end"])
        w.writerows(blocks)
    print(fn3)
    for b in blocks:
        print("  ", b)
    for k in ("left", "right"):
        print("  ", out[k])

if __name__ == "__main__":
    main()
