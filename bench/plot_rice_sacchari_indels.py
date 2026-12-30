#!/usr/bin/env python
"""Genome maps of the rice-field (RES) Saccharibacteria genomes with the Finddel records of each genome's own sample.

Two steps, one script:
  --build   read release genomes.tsv + the per-genome release VCFs, write the source data CSV (one row per VCF record)
  (plot)    read ONLY the source data CSV and draw one linear track per genome

Each genome is drawn in the coordinates of its own contig (1-based, as in the VCF); the genomes are rotated /
reverse-complemented against each other, so the same x on two tracks is not a homologous position.

With --run-dir the VCFs come from another run of the same genomes (<run-dir>/rice/<genome_id>/<genome_id>.findel.vcf,
for example the min-support-1 run batch/runs/2026-11-20_f87bb97_ms1) and every record is compared with the release
VCF (column in_release). --tag names the outputs. A positions table for manual review is written beside the figure.

Usage:
  python bench/plot_rice_sacchari_indels.py --build            # five JAGXIT01 (PB-type) genomes, release VCFs
  python bench/plot_rice_sacchari_indels.py --build --with-b   # plus the B-type genome (DAIESS01)
  python bench/plot_rice_sacchari_indels.py --build --with-b --tag ms1 \
      --run-dir /groups/banfield/projects/multienv/findel/batch/runs/2026-11-20_f87bb97_ms1
  python bench/plot_rice_sacchari_indels.py --build --with-b --tag population30 \
      --population /groups/banfield/projects/multienv/findel/curated_cpr/Sacchari
  python bench/plot_rice_sacchari_indels.py --build --with-b --tag curated_ms1 \
      --curated-single /groups/banfield/projects/multienv/findel/curated_cpr/Sacchari
  python bench/plot_rice_sacchari_indels.py --with-b --tag population30 --paper \
      --paper-copy bench/figures/paper_final/fig2_indel_landscape        # Figure 2 - supplement 10
  python bench/plot_rice_sacchari_indels.py --with-b --tag curated_ms1 --own-paper \
      --paper-copy bench/figures/paper_final_v2/fig2_indel_landscape --paper-name Fig2_supp_sacchari_own_sample_maps

The curated genomes are the reference of every map since shuai 2026-11-27 ("一切都以curated的版本为准"): --curated-single
(each genome with its source sample alone, min support 1) and --population (the 30 samples) both use the curated
coordinates; the builds without them (release VCFs / --run-dir, on the hifiasm contigs, which are rotated or
reverse-complemented against the curated genomes) are superseded and kept only for the record.

--population reads the hand-off folder of the curated CPR round (bench/curated_cpr_handoff.py): the population sites
(complete INS / DEL / REP >= 500 bp found in ANY of the 30 RES samples, cross-sample arm, min support 2 per sample,
identity 0.98) on the six CURATED genomes (their coordinates, not the hifiasm contigs'); label = length (n samples),
open symbol = the genome's source sample does not show the site: Finddel has no record of it there (column src_called)
and no read of that sample supports it in the hand-off's recount (src_reads). A Finddel record in the source sample
counts as support and n_samples counts samples, not records (shuai 2026-11-27; Sacchari_8 E024: was open, "(3)").

--own-paper (shuai 2026-12-11) is the supplementary figure of the six genomes, each in its own sample, drawn from the
--curated-single source data in the paper text style (bench/paper_fonts.py: Arial, 7 pt). It differs from the working
figure in three things: (1) only long indels, a complete INS / DEL / REP under MIN_LONG_BP (500 bp) is neither drawn
nor counted; (2) an open shape means ONE thing, an insertion that was not closed (FILTER LOWER_BOUND, length with
">"), the only drawn INS / DEL / REP that is not in the indel length; the working figure draws every non-PASS INS / REP
open (LOW_IDENTITY too, which is counted) under a legend that names WEAK_CLOSURE; (3) no VCF terms in the legend. The
records it draws go to <stem>_drawn_records.csv with their class and whether they are counted.
"""
import argparse
import csv
import glob
import os
import shutil
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf, vcf_globs

RELEASE = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-16"
CURATED = "/groups/banfield/projects/multienv/findel/curated_cpr/genomes.tsv"
OUT_REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures", "paper_final_v2", "fig2_indel_landscape", "rice_sacchari_indels")   # in the paper folder since 2026-12-04 (bench/figures holds paper_final_v2 only)
OUT_DATA = "/groups/banfield/projects/multienv/findel/bench/figures/rice_sacchari_indels"
MIN_DRAW_BP = 1500          # INS / DEL / REP are drawn to scale; shapes narrower than this are widened to it
MIN_LABEL_BP = 500          # records below this are drawn as a small tick on the genome line
MIN_LONG_BP = 500           # --own-paper: a complete INS / DEL / REP shorter than this is not a long indel (left out)
ORDER = ["Sacchari_1", "Sacchari_2", "Sacchari_3", "Sacchari_4", "Sacchari_8", "Sacchari_B"]
COL = {"DEL": "#D55E00", "INS": "#0072B2", "REP": "#CC79A7", "BND": "#777777"}   # Okabe-Ito


def read_vcf(path, base, extra=()):
    out = []
    with open(path) as vf:
        for line in vf:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
            typ, pos = info["SVTYPE"], int(f[1])
            end = int(info.get("END", pos))
            ins = int(info.get("INSLEN", 0))
            removed = end - pos if typ in ("DEL", "REP") else 0
            one_sided = info.get("ONE_SIDED", "")
            out.append(dict(base, record_id=f[2], type=typ, pos=pos, end=end, removed_bp=removed, inserted_bp=ins,
                            event_bp=max(removed, ins), filter=f[6], support=info.get("SUPPORT", ""),
                            support_left=info.get("SUPPORT_L", ""), support_right=info.get("SUPPORT_R", ""),
                            spanning=info.get("SPANNING", ""), af=info.get("AF", ""),
                            read_identity_median=info.get("ID_MEDIAN", ""),
                            read_identity_min=info.get("ID_MIN", ""), one_sided=one_sided,
                            one_sided_tail_bp=info.get("PARTIAL_" + one_sided, "") if one_sided else "",
                            status=info.get("STATUS", "").split("_(")[0].replace("_", " "),
                            **{k.lower(): info.get(k, "") for k in extra}))
    return out


def write_rows(rows, csv_path):
    rows.sort(key=lambda r: (ORDER.index(r["genome_name"]) if r["genome_name"] in ORDER else 99,
                             int(r["pos"] or 0)))
    fields = []
    for r in rows:
        fields += [k for k in r if k not in fields]
    os.makedirs(os.path.dirname(csv_path), exist_ok=True)
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, restval="")
        w.writeheader()
        w.writerows(rows)
    return csv_path


def build_population(csv_path, folder):
    """Population sites of the curated CPR round: <folder>/<gid>/<gid>.<source>.indels.vcf (sites that >= 1 read of
    the source sample supports) + <gid>.sites_without_source_reads.txt (the others)."""
    genus, events = {}, {}
    with open(os.path.join(RELEASE, "genomes.tsv")) as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            genus[g["genome_id"]] = g["tax_genus"]
    tag = os.path.join(os.path.dirname(folder.rstrip("/")), "summary", "2026-11-06_50c1fe7", "events_xs.tsv")
    # the member records of every site, formed as bench/curated_cpr_handoff.py forms them: the complete INS / DEL / REP
    # records >= 500 bp of one element and one type in one 2 kb bin of the genome, over all samples
    element_of = {}
    with open(os.path.join(os.path.dirname(tag), "annot_all_xs", "members.tsv")) as fh:
        for m in csv.DictReader(fh, delimiter="\t"):
            element_of[m["record"]] = m["element"]
    members = {}
    with open(tag) as fh:       # the inserted length of the REP sites that are not in a VCF
        for e in csv.DictReader(fh, delimiter="\t"):
            short = e["sample"].replace("_MG_PACBIO", "")
            events[(e["genome_id"], short, e["type"], e["pos"])] = e["ins_size"]
            if e["complete"] in ("1", "True", "true") and e["type"] in ("INS", "DEL", "REP") and int(e["event_bp"]) >= 500:
                el = element_of.get(f"{e['genome_id']}_{short}_{e['id']}", "")
                members.setdefault((e["genome_id"], el, e["type"], int(e["pos"]) // 2000), set()).add(short)

    def site_samples(gid, r):
        """Samples with a Finddel record of the site (the hand-off id is <element or noel>_<type>_<pos>)."""
        el = "" if r["record_id"].startswith("noel_") else r["record_id"].split("_")[0]
        return members.get((gid, el, r["type"], int(r["pos"]) // 2000), set())
    rows = []
    with open(CURATED) as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            gid = g["genome_id"]
            src = g["source_sample"].replace("_MG_PACBIO", "")
            base = dict(genome_name=gid, genome_id=gid, contig=g["contig"], sample=g["source_sample"],
                        genus=genus.get(g["source_scaffold"], ""), genome_length=g["length"],
                        depth=g["depth_in_source"],
                        track_note="curated (" + g["source_scaffold"].replace(g["source_sample"] + "_", "") + ")")
            vcf = glob.glob(os.path.join(folder, gid, gid + ".*.indels.vcf"))[0]
            recs = read_vcf(vcf, base, extra=("N_SAMPLES", "SAMPLES", "SRC_READS", "MAX_AF", "ELEMENT", "SV_CLASS",
                                              "FOUND_IN"))
            for r in recs:
                r["support"] = ""           # the representative sample's support, not the site's: not shown
                # N_SAMPLES of the hand-off VCF counts member records (two alleles of one sample = 2): count samples
                called = {x.split(":")[0] for x in r.pop("samples").split(",") if x}
                r["n_samples"] = len(called)
                assert called == site_samples(gid, r), (gid, r["record_id"], called, site_samples(gid, r))
                r["src_called"] = int(src in called)    # Finddel has a record of the site in the genome's source sample
            with open(os.path.join(folder, gid, gid + ".sites_without_source_reads.txt")) as wf:
                for w in csv.DictReader(wf, delimiter="\t"):
                    pos, end, size = int(w["pos"]), int(w["end"]), int(w["size_bp"])
                    removed = end - pos if w["type"] in ("DEL", "REP") else 0
                    ins = size if w["type"] == "INS" else 0
                    if w["type"] == "REP":
                        ins = int(events.get((gid, w["found_in"], "REP", w["pos"]), 0) or 0)
                    # n_samples of the hand-off table counts member RECORDS (two alleles of one sample = 2): count
                    # samples. src_reads = the hand-off's read recount for the representative record (0 here);
                    # src_called = Finddel itself has a complete record of the site in the source sample, which
                    # counts as support (shuai 2026-11-27: "Finddel检出就算支持")
                    rec = dict(base, record_id=w["id"], type=w["type"], pos=pos, end=end, removed_bp=removed,
                               inserted_bp=ins, event_bp=size, filter="", support="", src_reads="0",
                               max_af=w["max_af"], element=w["element"], sv_class=w["sv_class"],
                               found_in=w["found_in"])
                    called = site_samples(gid, rec)
                    assert called and len(called) <= int(w["n_samples"]), (gid, w["id"], called)
                    rec["n_samples"], rec["src_called"] = len(called), int(src in called)
                    if rec["src_called"] or len(called) != int(w["n_samples"]):
                        print(f"site without source reads in the hand-off: {gid} {w['id']} n_samples "
                              f"{w['n_samples']} -> {len(called)} samples, Finddel record in the source sample: "
                              f"{'yes' if rec['src_called'] else 'no'}")
                    recs.append(rec)
            rows += recs
    return write_rows(rows, csv_path)


def build_curated_single(csv_path, folder, derep_table=None):
    """Each curated genome with its source sample alone (shuai 2026-11-27: the curated genome is the reference of every
    map): <folder>/<gid>/<gid>.<source>.ms1.findel.vcf of the curated CPR hand-off folder = the single-sample run
    curated_cpr/runs/2026-11-07_ms1 (the source sample's reads and its own read pool, min support 1, identity 0.98),
    every record of the VCF, on the coordinates of the curated genome (the coordinates of the population sites).
    derep_table (bench/sacchari_unclosed_derep.py): adds the columns contained_in (record id of the representative of
    an unclosed insertion whose known sequence is contained in it; plot() does not draw such a record) and n_contained
    (how many records a representative stands for, 0 otherwise). Without it the rows are exactly as before."""
    derep = {}
    if derep_table:
        with open(derep_table) as fh:
            for d in csv.DictReader(fh):
                derep[(d["genome"], d["record_id"])] = d["contained_in"]
    genus = {}
    with open(os.path.join(RELEASE, "genomes.tsv")) as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            genus[g["genome_id"]] = g["tax_genus"]
    rows = []
    with open(CURATED) as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            gid = g["genome_id"]
            base = dict(genome_name=gid, genome_id=gid, contig=g["contig"], sample=g["source_sample"],
                        genus=genus.get(g["source_scaffold"], ""), genome_length=g["length"],
                        depth=g["depth_in_source"],
                        track_note="curated (" + g["source_scaffold"].replace(g["source_sample"] + "_", "") + ")")
            vcfs = [v for p in vcf_globs(os.path.join(folder, gid, gid + ".*.ms1")) for v in glob.glob(p)]
            assert len(vcfs) == 1, (gid, vcfs)
            recs = read_vcf(vcfs[0], base)
            for r in recs:
                r["in_release"] = ""        # no release on the curated genomes to compare with
                if derep_table:
                    r["contained_in"] = derep.get((gid, r["record_id"]), "")
            if derep_table:
                for r in recs:
                    r["n_contained"] = sum(1 for (g2, _), c in derep.items() if g2 == gid and c == r["record_id"])
            rows += recs or [dict(base, record_id="", type="", pos="", end="")]
    return write_rows(rows, csv_path)


def build(csv_path, run_dir):
    names = {}
    with open(CURATED) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            names[r["source_scaffold"]] = r["genome_id"]
    rows = []
    with open(os.path.join(RELEASE, "genomes.tsv")) as fh:
        for g in csv.DictReader(fh, delimiter="\t"):
            if g["dataset"] != "rice" or g["tax_class"] != "Saccharimonadia":
                continue
            base = dict(genome_name=names.get(g["genome_id"], g["genome_id"]), genome_id=g["genome_id"],
                        sample=g["sample"], genus=g["tax_genus"], genome_length=g["genome_length"],
                        depth=g["depth_used"])
            rel = read_vcf(os.path.join(RELEASE, g["vcf"]), base)
            recs = rel
            if run_dir:
                recs = read_vcf(find_vcf(os.path.join(run_dir, "rice", g["genome_id"], g["genome_id"])), base)
            # in_release: the same type at the same place (10 bp) in the release (min support 2) VCF, one to one,
            # the closest pair first (so a single-read neighbour of a release record is not "in the release")
            pairs = sorted((abs(q["pos"] - r["pos"]) + abs(q["end"] - r["end"]),
                            abs(int(q["support"] or 0) - int(r["support"] or 0)), i, j)
                           for i, r in enumerate(recs) for j, q in enumerate(rel)
                           if q["type"] == r["type"] and q["one_sided"] == r["one_sided"] and abs(q["pos"] - r["pos"]) <= 10
                           and abs(q["end"] - r["end"]) <= 10)
            used_r, used_q = set(), set()
            for _, _, i, j in pairs:
                if i not in used_r and j not in used_q:
                    used_r.add(i)
                    used_q.add(j)
            for i, r in enumerate(recs):
                r["in_release"] = "yes" if i in used_r else "no"
            for j, q in enumerate(rel):
                if run_dir and j not in used_q:
                    print(f"release record without the same record in {os.path.basename(run_dir)}: "
                          f"{base['genome_name']} {q['record_id']} {q['type']} {q['pos']}-{q['end']} "
                          f"support {q['support']} {q['filter']}")
            if not recs:        # a genome without records still gets its track
                recs = [dict(base, record_id="", type="", pos="", end="")]
            rows += recs
    return write_rows(rows, csv_path)


def positions_table(csv_path, out_path, flank=5000):
    """The manual-review table: one row per record, its place and a region with flanks to paste into a viewer."""
    with open(csv_path) as fh:
        rows = [r for r in csv.DictReader(fh) if r["type"]]
    cols = ["genome", "contig", "record_id", "type", "start", "end", "removed_bp", "inserted_bp", "support",
            "support_L", "support_R", "spanning", "AF", "filter", "identity_median", "one_sided", "tail_bp",
            "in_release_ms2", "view_region", "status"]
    pop = any(r.get("n_samples") for r in rows)
    if pop:
        cols = ["genome", "contig", "site_id", "type", "start", "end", "removed_bp", "inserted_bp", "n_samples",
                "max_AF", "source_sample_reads", "element", "sv_class", "found_in", "view_region"]
    with open(out_path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            L = int(r["genome_length"])
            ctg = r.get("contig") or r["genome_id"]
            region = f"{ctg}:{max(1, int(r['pos']) - flank)}-{min(L, int(r['end']) + flank)}"
            if pop:
                fh.write("\t".join(str(x) for x in [
                    r["genome_name"], ctg, r["record_id"], r["type"], r["pos"], r["end"], r["removed_bp"],
                    r["inserted_bp"], r["n_samples"], r["max_af"], r["src_reads"], r["element"], r["sv_class"],
                    r["found_in"], region]) + "\n")
                continue
            fh.write("\t".join(str(x) for x in [
                r["genome_name"], r["genome_id"], r["record_id"], r["type"], r["pos"], r["end"], r["removed_bp"],
                r["inserted_bp"], r["support"], r["support_left"], r["support_right"], r["spanning"], r["af"],
                r["filter"], r["read_identity_median"], r["one_sided"], r["one_sided_tail_bp"], r["in_release"],
                region, r["status"]]) + "\n")
    return out_path


def size(bp):
    return f"{bp} bp" if bp < 1000 else f"{bp / 1000:.1f} kb"


def paper_name(name):
    """The name of a genome in every figure of the paper style (shuai 2026-12-11; --own-paper, --paper and the
    embedded maps of plot_indel_landscape.py): the Saccharibacteria-A genomes Sacchari_1 .. Sacchari_8 are
    Sacchari A1 .. Sacchari A8, Sacchari_B stays Sacchari B. The ids of the data (genome_name, genome_id) keep their
    spelling; the tables of the own-sample figure carry the drawn name in genome_label. The working figures draw the ids."""
    stem, _, k = name.partition("_")
    return f"{stem} A{k}" if k.isdigit() else name.replace("_", " ")


def label(r, short=False, single_mark=True):
    """The text beside a record: type and length (REP: -removed / +inserted), "(n)" = samples of a population site,
    "[1]" = one supporting read (not with single_mark=False, the own-sample paper figure: shuai 2026-12-11, the mark
    is not needed there; the support of every record is in its table). short (paper style) leaves the type to the
    shape and its colour."""
    lower = ">" if r["filter"] == "LOWER_BOUND" else ""
    if r["type"] == "INS":
        t = "INS " + lower + size(r["inserted_bp"])
    elif r["type"] == "DEL":
        t = "DEL " + size(r["removed_bp"])
    else:
        ins = size(r["inserted_bp"]) if r["inserted_bp"] or not r.get("n_samples") else "?"
        t = f"REP -{size(r['removed_bp'])} / +{ins}"
    if short:
        t = t[4:].replace("-", "\u2212")
    if r.get("n_samples"):
        t += f" ({r['n_samples']})"
    return t + " [1]" if r["support"] == "1" and single_mark else t


def indel_fraction(recs):
    """bp of indel sequence of one genome, every record counted on its own (shuai 2026-11-20: no union of overlapping
    deleted spans, no choice among the alleles of one insertion place): deleted = the removed bp of every DEL and
    REP added up, inserted = the inserted bp of every INS and REP added up. Records without a length (BND) or with
    a lower bound only (LOWER_BOUND) are left out. Returns (deleted_bp, inserted_bp, n_records)."""
    recs = [r for r in recs if r["type"] in ("INS", "DEL", "REP") and r["filter"] != "LOWER_BOUND"]
    return sum(r["removed_bp"] for r in recs), sum(r["inserted_bp"] for r in recs), len(recs)


def levels(spans):
    """Greedy label lanes: the lowest lane whose last label ends left of this label's start."""
    last, out = [], []
    for lo, hi in spans:
        for i, lx in enumerate(last):
            if lo >= lx:
                last[i] = hi
                out.append(i)
                break
        else:
            last.append(hi)
            out.append(len(last) - 1)
    return out


def plot(csv_path, with_b, stem, paper=False, embed=None, own=False):
    """embed (bench/plot_indel_landscape.py --layout showcase): dict(genomes=[names to draw], make_ax=f(height in
    inches of the tracks) -> axes 0.125-0.99 of a 7.2 in wide figure, letter=panel letter). The tracks are drawn into
    that axes without the indel fraction under the names, nothing is written, and (indel fraction rows, source rows of the
    drawn genomes) is returned. embed["compact"] (plot_indel_landscape.py --compact-a, shuai 2026-11-27): lane pitch 0.12
    instead of 0.14, a track only as high as its lanes, no heading line over a track (the genus goes under the name).
    embed["fs"] (shuai 2026-12-08: "注释文字大小不统一，统一起来。尽量大一些"): ONE font size in points for every text of
    the panel (record labels, genome name, length, genus, axis, legend); the lanes are laid out for that size and the
    three lines left of a track get its line pitch. Without it every size is as before.
    own (--own-paper, implies paper): the supplementary figure of the own-sample records, see the module docstring."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Polygon, Rectangle

    from matplotlib.path import Path
    family = "DejaVu Sans"
    if paper:       # Arial where the system has it (matplotlib does not always index it), else Liberation Sans
        import matplotlib.font_manager as fm
        arial = [f for f in glob.glob("/usr/share/fonts/truetype/msttcorefonts/Arial*.ttf")]
        for f in arial:
            fm.fontManager.addfont(f)
        family = "Arial" if arial else "Liberation Sans"
    plt.rcParams.update({"font.size": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": family})
    if own:
        import paper_fonts as PF
        PF.use_paper_font()
    with open(csv_path) as fh:
        rows = list(csv.DictReader(fh))
    fields = list(rows[0].keys())
    derep = "contained_in" in fields        # source data built with --derep-table
    if derep:       # an unclosed insertion contained in another record of its breakpoint is drawn once (the other one)
        rows = [r for r in rows if not r["contained_in"]]
    if own:         # long indels only: a complete record under MIN_LONG_BP is neither drawn nor counted
        rows = [r for r in rows if not (r["type"] in ("INS", "DEL", "REP") and r["filter"] != "LOWER_BOUND"
                                        and int(r["event_bp"]) < MIN_LONG_BP)]
    genomes = []
    for r in rows:
        if embed and r["genome_name"] not in embed["genomes"]:
            continue
        if r["genome_name"] == "Sacchari_B" and not with_b:
            continue
        if r["genome_name"] not in [g["genome_name"] for g in genomes]:
            genomes.append(r)
    xmax = max(int(g["genome_length"]) for g in genomes)
    pop = any(r.get("n_samples") for r in rows)
    assert not (own and (pop or embed)), "--own-paper draws the --curated-single source data, as a figure of its own"

    def no_source(r):
        """A population site the genome's source sample does not show: no Finddel record there (src_called) and no
        supporting read in the hand-off's recount (src_reads). A table without src_called has the read count only."""
        return r["src_reads"] == "0" and r.get("src_called", "0") != "1"

    FS, W, UNIT, LANE = 6, 7.2, 0.95, 0.14          # font, figure width (in), inches per y unit, lane pitch (units)
    efs = PF.TEXT_PT if own else (embed or {}).get("fs")    # the embedded panel / the own-sample figure at one font size
    if efs:
        FS = efs
    # compact (shuai 2026-11-27): tighter lanes and a track only as high as its lanes. Always in the working figure
    # (not paper), on request in the embedded panel; the paper supplement (paper, not embed) keeps its layout
    compact = bool(embed and embed.get("compact")) or not paper or own
    LABEL_PITCH, LABEL_LINES = 0.104, 5             # working figure: the text block left of a track (units per line)
    if own:
        LABEL_PITCH = 0.12                          # 8.2 pt per line for 7 pt text, the pitch of the showcase panel
    if compact:
        LANE = 0.12
    LEFT, RIGHT = (0.125, 0.99) if paper else (0.13, 0.985)   # working figure: 0.21 until the short labels of 2026-11-27
    char_bp = (0.5 if paper else 0.56) * FS / 72 / (W * (RIGHT - LEFT)) * xmax * 1.01   # one label character in bp
    pad = 0.004 * xmax
    LABEL_BOX = dict(fc="white", ec="none", pad=0.6)        # the leaders of other lanes pass behind a label
    # pass 1: the shape, the label and the lane of every record. Overlapping records (the versions of one variable
    # place) get a lane each, and every label sits beside its own shape, so that nesting can be read
    tracks, counts = [], {}
    for g in genomes:
        recs = [r for r in rows if r["genome_id"] == g["genome_id"] and r["type"]]
        for r in recs:
            for k in ("pos", "end", "removed_bp", "inserted_bp", "event_bp"):
                r[k] = int(r[k])
        ev = [r for r in recs if r["type"] != "BND"]
        bnd = [r for r in recs if r["type"] == "BND"]
        for r in ev:
            r["label"] = label(r, short=paper, single_mark=not own)
            mid = r["pos"] if r["type"] == "INS" else (r["pos"] + r["end"]) / 2
            if r["type"] == "DEL":          # a bar over the deleted span
                half = max(r["end"] - r["pos"], MIN_DRAW_BP) / 2
                r["b0"], r["b1"] = mid - half, mid + half
                r["lo"], r["hi"] = r["b0"], r["b1"]
            else:                           # bottom edge = removed span (a point for INS), top edge = inserted bp
                half = max(r["inserted_bp"], MIN_DRAW_BP) / 2
                r["b0"], r["b1"] = (r["pos"], r["end"]) if r["type"] == "REP" else (r["pos"], r["pos"])
                r["t0"], r["t1"] = mid - half, mid + half
                r["lo"], r["hi"] = min(r["b0"], r["t0"]), max(r["b1"], r["t1"])
            width = (len(r["label"]) + 1) * char_bp
            if r["hi"] + pad + width <= xmax * 1.01:        # the label to the right of its shape, else to the left
                r["tx"], r["ha"], r["span"] = r["hi"] + pad, "left", (r["lo"], r["hi"] + pad + width + 2 * pad)
            else:
                r["tx"], r["ha"], r["span"] = r["lo"] - pad, "right", (r["lo"] - pad - width, r["hi"] + 2 * pad)
        up = sorted([r for r in ev if r["type"] in ("INS", "REP")], key=lambda r: r["span"][0])
        dn = sorted([r for r in ev if r["type"] == "DEL"], key=lambda r: r["span"][0])
        for side in (up, dn):
            for r, lv in zip(side, levels([r["span"] for r in side])):
                r["lane"] = lv
        top = max(0.42, 0.22 + LANE * (1 + max([r["lane"] for r in up], default=-1)))
        bot = max(0.52, 0.18 + LANE * (1 + max([r["lane"] for r in dn], default=-1)))
        if compact:     # a track is as high as its lanes: first lane + pitch x further lanes + a small margin
            top = max(0.26, 0.235 + LANE * max([r["lane"] for r in up], default=-1))
            bot = max(0.14, 0.215 + LANE * max([r["lane"] for r in dn], default=-1))
            if not paper or own:    # never lower than the text block left of the track; the slack goes under the track
                bot += max(0.0, LABEL_PITCH * LABEL_LINES + 0.06 - top - bot)
        elif paper:
            bot = max(0.36, bot - 0.08)
            if not tracks or g["genome_name"] == "Sacchari_B":
                top += 0.26                 # room for the panel letter and its heading
        tracks.append((g, up, dn, bnd, top, bot, indel_fraction(recs)))
        counts[g["genome_name"]] = (len(ev), len([r for r in ev if r["support"] == "1"]), len(bnd),
                                    len([r for r in bnd if r["support"] == "1"]))
    total = sum(t[4] + t[5] for t in tracks)
    HEAD, FOOT = (0.06, 0.95) if paper else (0.08, 1.12)     # inches above / below the tracks
    fig_h = total * UNIT + HEAD + FOOT
    if embed:
        ax = embed["make_ax"](total * UNIT)
        fig = ax.figure
    else:
        fig, ax = plt.subplots(figsize=(W, fig_h))
    ticks = [i * 1e5 for i in range(int(xmax // 1e5) + 1)]
    if paper:
        for t in ticks:                     # faint guides: the genomes of one species are close to collinear
            ax.axvline(t, color="#EFEFEF", lw=0.5, zorder=0)
    ytop = total
    frac_rows = []
    for g, up, dn, bnd, top, bot, (del_bp, ins_bp, n_frac) in tracks:
        y = ytop - top
        ytop -= top + bot
        L = int(g["genome_length"])
        if paper:
            ax.add_patch(Rectangle((1, y - 0.035), L, 0.07, fc="#8C8C8C", ec="none", zorder=1))
            first = g is tracks[0][0]
            if compact:             # the panel letter only; the genus is written under the genome name
                if first and not own:       # the own-sample figure is one panel: no letter
                    ax.text(-0.135, y + top - 0.03, embed.get("letter", "a"), transform=ax.get_yaxis_transform(),
                            fontsize=9, fontweight="bold", va="top", ha="left")
            elif first or g["genome_name"] == "Sacchari_B":
                n_same = sum(1 for t in tracks if t[0]["genus"] == g["genus"])
                head = (f"Genus {g['genus']}: {n_same} curated genomes of one species" if n_same > 1
                        else f"Genus {g['genus']}: one curated genome")
                if embed:               # one panel: one letter, and the genus alone over each track
                    head = f"Genus {g['genus']}"
                if first or not embed:
                    ax.text(-0.135, y + top - 0.03, (embed or {}).get("letter", "a") if first else "b",
                            transform=ax.get_yaxis_transform(), fontsize=9, fontweight="bold", va="top", ha="left")
                ax.text(-0.11, y + top - 0.045, head, transform=ax.get_yaxis_transform(), fontsize=6.5, va="top",
                        ha="left")
        else:
            ax.add_patch(Rectangle((1, y - 0.035), L, 0.07, fc="#D9D9D9", ec="#555555", lw=0.4, zorder=1))
        for r in bnd:       # one-sided breakends: a grey flag pointing to the side the novel sequence leaves
            d = 1 if r["one_sided"] == "R" else -1
            c = "#BBBBBB" if r["support"] == "1" else COL["BND"]
            ax.plot([r["pos"], r["pos"]], [y - 0.035, y + 0.075], color=c, lw=0.6, zorder=2)
            ax.plot([r["pos"], r["pos"] + d * 0.006 * xmax], [y + 0.075, y + 0.075], color=c, lw=0.6, zorder=2)
        for r in up:
            # own: open = an insertion that was not closed, the only drawn INS / REP outside the indel length
            # population sites in the paper style: no open shape (shuai 2026-12-11: every site of the 30 samples is drawn
            # alike, whether the genome's own sample shows it or not; src_called / src_reads stay in the table)
            hollow = (no_source(r) and not paper) if pop else r["filter"] == "LOWER_BOUND" if own else r["filter"] != "PASS"
            c = COL[r["type"]]
            yb = y + 0.10 + LANE * r["lane"]
            for x in {r["b0"], r["b1"]}:        # where on the genome the record sits
                ax.plot([x, x], [y + 0.035, yb], color=c, lw=0.4, alpha=0.55, zorder=2)
            ax.add_patch(Polygon([(r["b0"], yb), (r["b1"], yb), (r["t1"], yb + 0.085), (r["t0"], yb + 0.085)],
                                 closed=True, fc="white" if hollow else c, ec=c, lw=0.7, zorder=4))
            ax.text(r["tx"], yb + 0.04, r["label"], ha=r["ha"], va="center", color=c, fontsize=FS, zorder=5,
                    bbox=LABEL_BOX)
        for r in dn:
            c = COL["DEL"]
            yt = y - 0.09 - LANE * r["lane"]
            for x in (r["b0"], r["b1"]):
                ax.plot([x, x], [y - 0.035, yt], color=c, lw=0.4, alpha=0.55, zorder=2)
            ax.add_patch(Rectangle((r["b0"], yt - 0.075), r["b1"] - r["b0"], 0.075,
                                   fc="white" if pop and not paper and no_source(r) else c, ec=c, lw=0.7, zorder=3))
            ax.text(r["tx"], yt - 0.04, r["label"], ha=r["ha"], va="center", color=c, fontsize=FS, zorder=5,
                    bbox=LABEL_BOX)
        samp = g["sample"].replace("_MG_PACBIO", "")
        contig = g["genome_id"].replace(g["sample"] + "_", "")
        note = g.get("track_note") or f"contig {contig}"
        pct = 100 * (del_bp + ins_bp) / L
        if paper and not own:       # name, size, indel fraction; sample and depth are in the source data
            x0 = -0.012 * xmax
            ny = (0.15, 0.03, -0.09) if efs else (0.13, 0.025, -0.07)       # name, length, genus: one line every 8.2 pt at efs
            ax.text(x0, y + ny[0], paper_name(g["genome_name"]), ha="right", va="center", fontsize=efs or 7,
                    fontweight="bold")
            ax.text(x0, y + ny[1], f"{L / 1e6:.2f} Mb", ha="right", va="center", fontsize=efs or 5.8, color="#555555")
            if compact:
                ax.text(x0, y + ny[2], f"genus {g['genus']}", ha="right", va="center", fontsize=efs or 5.8, color="#555555")
            if not embed:       # the showcase panel carries no indel fraction (shuai 2026-11-25)
                ax.text(x0, y - 0.085, f"indels {pct:.1f}%", ha="right", va="center", fontsize=6.3, fontweight="bold")
                ax.text(x0, y - 0.185, f"\u2212{100 * del_bp / L:.1f}%  +{100 * ins_bp / L:.1f}%", ha="right",
                        va="center", fontsize=5.8, color="#555555")
        else:
            # one text block of LABEL_LINES lines, as close to the genome line as the height of the track allows
            # as in the main figure (shuai 2026-11-27: "简洁点，和主图对齐"): name, size, genus; plus the accumulated indel
            # length. Sample, contig, depth and the del / ins parts are in the source data and <stem>_indel_fraction.csv
            lines = [(paper_name(g["genome_name"]) if own else g["genome_name"].replace("_", " "), 7, "bold", "black"),
                     (f"{L / 1e6:.2f} Mb", 5.8, "normal", "#555555"),
                     (f"genus {g['genus']}", 5.8, "normal", "#555555"),
                     (f"indels {(del_bp + ins_bp) / 1000:.1f} kb", 6.3, "bold", "black"),
                     (f"{pct:.1f}% of genome", 5.8, "normal", "#555555")]      # the percentage is back (shuai 2026-11-27)
            if own:     # one text size
                lines = [(txt, efs, weight, colour) for txt, _, weight, colour in lines]
            assert len(lines) == LABEL_LINES
            half = LABEL_PITCH * LABEL_LINES / 2
            yc = min(max(y - 0.09, y - bot + half + 0.02), y + top - half - 0.02)
            for i, (txt, fs, weight, colour) in enumerate(lines):
                ax.text(-0.012 * xmax, yc + half - (i + 0.5) * LABEL_PITCH, txt, ha="right", va="center",
                        fontsize=fs, fontweight=weight, color=colour)
        frac_rows.append(dict(genome_name=g["genome_name"], **({"genome_label": paper_name(g["genome_name"])} if own else {}),
                              genome_id=g["genome_id"], genome_length=L,
                              records_counted=n_frac, deleted_bp=del_bp, inserted_bp=ins_bp,
                              indel_bp=del_bp + ins_bp, indel_percent_of_genome=round(pct, 2),
                              deleted_percent=round(100 * del_bp / L, 2),
                              inserted_percent=round(100 * ins_bp / L, 2)))
    ax.set_xlim(0, xmax * 1.01)
    ax.set_ylim(0, total)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t / 1e6:.1f}" for t in ticks])
    curated = any((r.get("track_note") or "").startswith("curated") for r in rows)
    ax.set_xlabel("Position on the curated genome (Mb)" if curated else "Position on the genome's own contig (Mb)")
    single = any(r["support"] == "1" for r in rows)
    handles = [
        Line2D([], [], marker="v", ls="", ms=5, mfc=COL["INS"], mec=COL["INS"], label="insertion (INS): top edge = inserted length"),
        Patch(fc=COL["DEL"], ec=COL["DEL"], label="deletion (DEL): bar = deleted span"),
        # the drawn shape of a replacement is a trapezoid (bottom edge = removed span, top edge = inserted length); the
        # legend showed a diamond until 2026-11-27, a shape that is nowhere in the figure
        Line2D([], [], marker=Path([(-1, -0.55), (1, -0.55), (0.5, 0.55), (-0.5, 0.55), (-1, -0.55)]), ls="", ms=7,
               mfc=COL["REP"], mec=COL["REP"],
               label="replacement (REP): bottom edge = removed span, top edge = inserted length"),
        Line2D([], [], marker="v", ls="", ms=5, mfc="white", mec="#333333",
               label="open shape: WEAK_CLOSURE / LOWER_BOUND"),
        Line2D([], [], ls="", label=f"one lane per overlapping record; minimum drawn width "
                                    f"{MIN_DRAW_BP / 1000:g} kb"),
        Line2D([], [], marker="$\\Gamma$", ls="", ms=5, color=COL["BND"],
               label="one-sided breakend (BND, length unknown)"),
    ]
    if single:
        handles += [Line2D([], [], marker="$[1]$", ls="", ms=7, color="#333333", label="one supporting read"),
                    Line2D([], [], marker="$\\Gamma$", ls="", ms=5, color="#BBBBBB",
                           label="one-sided breakend, one read")]
    if pop:
        handles = handles[:3] + [
            Line2D([], [], marker="v", ls="", ms=5, mfc="white", mec="#333333",
                   label="open: not detected in the genome's source sample"), handles[4]]
    if paper:
        trap = Path([(-1, -0.55), (1, -0.55), (0.5, 0.55), (-0.5, 0.55), (-1, -0.55)])
        handles = [
            Line2D([], [], marker="v", ls="", ms=5.5, mfc=COL["INS"], mec=COL["INS"],
                   label="Insertion (width = inserted length)"),
            Patch(fc=COL["DEL"], ec=COL["DEL"], label="Deletion (deleted span)"),
            Line2D([], [], marker=trap, ls="", ms=7, mfc=COL["REP"], mec=COL["REP"],
                   label="Replacement (removed span below, inserted length above)"),
            Line2D([], [], marker="v", ls="", ms=5.5, mfc="white", mec="#444444", label="Open: weak closure or lower bound")]
        if pop:         # no open shape among the population sites: the key of (n) takes its place
            handles[3] = Line2D([], [], marker="$(n)$", ls="", ms=8, color="#444444",
                                label="Samples with the variant (of 30)")
        else:
            handles.append(Line2D([], [], marker="$\\Gamma$", ls="", ms=5, color=COL["BND"],
                                  label="One-sided breakend"))
            if single:
                handles.append(Line2D([], [], marker="$[1]$", ls="", ms=7, color="#444444",
                                      label="One supporting read"))
        if own:
            handles = handles[:3] + [
                Line2D([], [], marker="v", ls="", ms=5.5, mfc="white", mec=COL["INS"],
                       label="Unclosed insertion (length is a lower bound)"),
                Line2D([], [], marker="$\\Gamma$", ls="", ms=5, color=COL["BND"],
                       label="One-sided breakend (length unknown)")]
            if single:      # no "[1]" on the records of this figure, so no key for it
                handles.append(Line2D([], [], marker="$\\Gamma$", ls="", ms=5, color="#BBBBBB",
                                      label="One-sided breakend, one read"))
        ax.set_xlabel("Genome position (Mb)", fontsize=efs or 6.5)
        ax.tick_params(axis="x", labelsize=efs or 6, width=0.6, length=2.5)
        ax.spines["bottom"].set_linewidth(0.6)
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.11, -(0.40 if efs else 0.36) / (total * UNIT)), ncol=3,
                  frameon=False, fontsize=efs or 6, handletextpad=0.5, columnspacing=1.0 if efs else 1.6, labelspacing=0.5)
        caption = (
            "Indel sites of the curated Saccharibacteria genomes across the 30 RES metagenomes. " if pop else
            "Indels of the rice-field Saccharibacteria genomes, each in its own sample. ") + (
            "Each track is one genome; shapes are drawn to scale on the genome axis (shapes narrower than "
            f"{MIN_DRAW_BP / 1000:g} kb are widened to it). Insertion: a wedge whose tip marks the insertion point and "
            "whose top edge is as long as the inserted sequence. Deletion: a bar over the deleted span. Replacement: "
            "a trapezoid from the removed span (bottom) to the inserted length (top). Overlapping records, the "
            "versions of one variable place, are stacked in lanes, each with its length beside it"
            + (" and, in parentheses, the number of samples in which it was detected (complete records of at least "
               "500 bp, minimum support 2 reads per sample, read identity at least 0.98). " if pop else ". ")
            + "Indels %: removed bp of every deletion and replacement plus inserted bp of every insertion and "
            "replacement, each record counted on its own, over the genome length (below the name: removed and "
            "inserted fraction).")
        if own:
            n_genus = {}
            for g in genomes:
                n_genus[g["genus"]] = n_genus.get(g["genus"], 0) + 1
            assert n_genus == {"JAGXIT01": 5, "DAIESS01": 1}, n_genus      # the caption names the genomes
            caption = (
                "**Supplementary Figure SX | Long indels of six Saccharibacteria populations, each analyzed in the "
                "metagenome from which its genome was assembled.** Each track is one curated genome (Sacchari A1 to "
                "A4 and A8, Saccharibacteria-A, genus JAGXIT01; Sacchari B, Saccharibacteria-B, genus DAIESS01) with "
                "the indels of at "
                f"least {MIN_LONG_BP} bp that Finddel detected in its own sample" + (" (minimum support, one read)"
                                                                                    if single else "")
                + ", at their genome positions. Insertions "
                "(blue; triangle width, inserted length) and replacements (pink; removed span below, inserted length "
                "above) are drawn above the genome, deletions (orange; deleted span) below it; shapes narrower than "
                f"{MIN_DRAW_BP / 1000:g} kb are widened to {MIN_DRAW_BP / 1000:g} kb. Overlapping records, the "
                "alternative alleles of one variable site, are stacked, each labelled with its length. Open triangles, "
                "insertions that could not be closed: only a lower bound of the length is known (\">\"). Grey flags, "
                "one-sided breakends of unknown length" + (" (light grey, supported by one read). " if single else ". ")
                + "Under each genome name, the cumulative length of its complete indels (the removed bases of every "
                "deletion and replacement plus the inserted bases of every insertion and replacement, each record "
                "counted separately) and that length as a percentage of the genome. "
                + ("Complete indels supported by a single read are counted; unclosed insertions " if single else
                   "Unclosed insertions ") + "and one-sided breakends are shown but not counted.")
        for d in () if embed else (OUT_REPO, OUT_DATA):
            with open(os.path.join(d, stem + "_caption.txt"), "w") as fh:
                fh.write(caption + "\n")
            print("caption:", os.path.join(d, stem + "_caption.txt"))
    else:
        caption = (
            ("Indel sites (complete, >= 500 bp) on the curated Saccharibacteria genomes over the 30 RES samples; "
             "(n) = number of samples. " if pop else
             "Finddel records " + ("on the curated" if curated else "in the") + " rice-field Saccharibacteria genomes, "
             "each in its own sample (label = length" + (", minimum support 1" if single else "") + "). ")
            + "indels = accumulated indel length: removed bp of every DEL and REP plus inserted bp of every INS and REP, "
            "each record counted on its own; % of genome = that length / genome length; records without a full length "
            "(BND, LOWER_BOUND) are left out."
            + (" Unclosed insertions (LOWER_BOUND) at one breakpoint whose known sequence is contained in another "
               "record are drawn once (the record with the most known sequence)." if derep else ""))
        for d in () if embed else (OUT_REPO, OUT_DATA):
            with open(os.path.join(d, stem + "_caption.txt"), "w") as fh:
                fh.write(caption + "\n")
            print("caption:", os.path.join(d, stem + "_caption.txt"))
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-(LEFT - 0.0085) / (RIGHT - LEFT), -0.42 / (total * UNIT)), ncol=2,
                  frameon=False, fontsize=6, handletextpad=0.4, columnspacing=1.2)
    if embed:
        drawn = {g["genome_id"] for g in genomes}
        return frac_rows, [{k: r[k] for k in fields} for r in rows if r["genome_id"] in drawn and r["type"]]
    fig.subplots_adjust(left=LEFT, right=RIGHT, top=1 - HEAD / fig_h, bottom=FOOT / fig_h)
    outs = []
    if own:
        print("text sizes (pt: texts):", PF.assert_text_sizes(fig))
        # the records of the figure: every drawn record, its class and whether it is in the indel length
        for d in (OUT_REPO, OUT_DATA):
            with open(os.path.join(d, stem + "_drawn_records.csv"), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=["genome_label"] + fields + ["record_class", "counted_in_indel_length"])
                w.writeheader()
                for r in rows:
                    if r["type"] and r["genome_id"] in {g["genome_id"] for g in genomes}:
                        cls = ("one-sided breakend" if r["type"] == "BND" else
                               "unclosed insertion" if r["filter"] == "LOWER_BOUND" else "complete")
                        w.writerow(dict({k: r[k] for k in fields}, genome_label=paper_name(r["genome_name"]),
                                        record_class=cls,
                                        counted_in_indel_length=int(cls == "complete")))
        print("drawn records:", os.path.join(OUT_REPO, stem + "_drawn_records.csv"))
    for d in (OUT_REPO, OUT_DATA):
        os.makedirs(d, exist_ok=True)
        for ext in ("pdf", "png"):
            p = os.path.join(d, f"{stem}.{ext}")
            fig.savefig(p, dpi=300)
            outs.append(p)
    frac_csv = os.path.join(OUT_REPO, stem + "_indel_fraction.csv")      # one table per drawn figure
    for d in (OUT_REPO, OUT_DATA):
        with open(os.path.join(d, os.path.basename(frac_csv)), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(frac_rows[0].keys()))
            w.writeheader()
            w.writerows(frac_rows)
    print("indel fraction (every record counted on its own; BND and LOWER_BOUND left out):", frac_csv)
    for r in frac_rows:
        print(f"  {r['genome_name']}\t{r['indel_percent_of_genome']}%\tdel {r['deleted_bp']}\tins {r['inserted_bp']}"
              f"\tgenome {r['genome_length']}\trecords {r['records_counted']}")
    for p in outs:
        print("figure:", p)
    print("source data:", csv_path)
    print("genome\tINS/DEL/REP\tof these 1 read\tBND\tof these 1 read")
    for k, v in counts.items():
        print(k, *v, sep="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="rebuild the source data CSV from the VCFs")
    ap.add_argument("--with-b", action="store_true", help="also draw the B-type genome (Sacchari_B, g__DAIESS01)")
    ap.add_argument("--run-dir", help="read the VCFs of this run (<run-dir>/rice/<genome_id>/) instead of the release")
    ap.add_argument("--population", help="the curated CPR hand-off folder (curated_cpr/Sacchari): the 30-sample sites")
    ap.add_argument("--curated-single", help="the curated CPR hand-off folder (curated_cpr/Sacchari): each curated genome "
                    "with its source sample alone (<gid>.<source>.ms1.findel.vcf, min support 1), on curated coordinates")
    ap.add_argument("--derep-table", help="with --curated-single: the table of bench/sacchari_unclosed_derep.py; adds "
                    "contained_in / n_contained to the source data, plot() skips the contained records")
    ap.add_argument("--paper", action="store_true", help="main-figure style: Arial, short labels, panel letters, "
                    "no title; the legend text goes to <stem>_main_caption.txt")
    ap.add_argument("--own-paper", action="store_true", help="the supplementary figure of the own-sample records "
                    "(--curated-single source data): paper text style (Arial, 7 pt), complete records of >= 500 bp, open "
                    "shape = unclosed insertion only; outputs <stem>_paper.*, the drawn records in <stem>_paper_drawn_records.csv")
    ap.add_argument("--paper-copy", default="", help="also copy the figure (as --paper-name) and its source data "
                    "(source_data/<name in lower case>*.csv) into this paper folder")
    ap.add_argument("--paper-name", default="Fig2_supp10_sacchari_indel_map")
    ap.add_argument("--tag", default="", help="suffix of the output names (for example ms1)")
    a = ap.parse_args()
    stem = "rice_sacchari_indels" + ("_" + a.tag if a.tag else "")
    csv_path = os.path.join(OUT_REPO, stem + "_source_data.csv")
    table = os.path.join(OUT_REPO, stem + "_positions.txt")
    if a.build:
        if a.population:
            build_population(csv_path, a.population)
        elif a.curated_single:
            build_curated_single(csv_path, a.curated_single, a.derep_table)
        else:
            build(csv_path, a.run_dir)
        positions_table(csv_path, table)
        os.makedirs(OUT_DATA, exist_ok=True)
        for p in (csv_path, table):
            with open(p) as s, open(os.path.join(OUT_DATA, os.path.basename(p)), "w") as d:
                d.write(s.read())
        print("positions table:", table)
    fig_stem = stem + ("_with_B" if a.with_b else "") + ("_paper" if a.own_paper else "_main" if a.paper else "")
    plot(csv_path, a.with_b, fig_stem, paper=a.paper or a.own_paper, own=a.own_paper)
    if a.paper_copy:
        os.makedirs(os.path.join(a.paper_copy, "source_data"), exist_ok=True)
        for ext in ("pdf", "png"):
            shutil.copyfile(os.path.join(OUT_REPO, f"{fig_stem}.{ext}"),
                            os.path.join(a.paper_copy, f"{a.paper_name}.{ext}"))
        low = a.paper_name.lower()
        shutil.copyfile(os.path.join(OUT_REPO, fig_stem + "_drawn_records.csv") if a.own_paper else csv_path,
                        os.path.join(a.paper_copy, "source_data", low + ".csv"))
        shutil.copyfile(os.path.join(OUT_REPO, fig_stem + "_indel_fraction.csv"),
                        os.path.join(a.paper_copy, "source_data", low + "_indel_fraction.csv"))
        print("paper copy:", os.path.join(a.paper_copy, a.paper_name + ".pdf"))


if __name__ == "__main__":
    main()
