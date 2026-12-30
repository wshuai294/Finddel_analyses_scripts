"""Gene maps of two showcase elements of the run2 batch, every gene labelled (shuai, 2026-09-23: "为了展示，对这两个元件画出图，
标注每个基因").

  12_C INS: cow_bioreactor_1 findel_INS_40, 83,738 bp inserted into a Prevotella sp902775075 chromosome
  5_C / 47_C DEL: cow_bioreactor_1 findel_DEL_12 and cow_bioreactor_2 findel_DEL_13, the same 87,586 bp segment deleted
      from Bifidobacterium thermacidophilum in two samples (byte-identical)

Two steps, so the figure is drawn from its source data only (figure skill):
  --build   genes.tsv of `finddel annotate` + the VCF records -> element_maps_source_data.csv (one row per gene)
            and element_maps_elements.csv (one row per element: the values in the panel titles)
  (plot)    the two CSVs -> element_map_<element>.pdf / .png, one figure per element
--showcase T draws the picked rows of bench/showcase_run2.py's showcase_table.tsv (one figure per annotation class).
Environment: sv_bench (matplotlib). usage: plot_element_maps.py [--build] [--showcase T] [--annot-dir D] [--out-dir D]
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

ANNOT = "/groups/banfield/projects/multienv/findel/results/run2/partial/annot_long3"
RUN2 = "/groups/banfield/projects/multienv/findel/results/run2"
OUT = "/groups/banfield/projects/multienv/findel/bench/figures/run2_elements"

# element key, genes.tsv prefix, (sample, contig, record id) of every VCF record of the element, host, event, class text
ELEMENTS = [
    dict(key="12_C_INS", genes="cow_bioreactor_1.12_C",
         records=[("cow_bioreactor_1", "12_C", "findel_INS_40")],
         host="Prevotella sp902775075", event="insertion",
         kind="Bacteroidales conjugative transposon"),
    dict(key="Bifido_DEL", genes="cow_bioreactor_2.47_C",
         records=[("cow_bioreactor_1", "5_C", "findel_DEL_12"), ("cow_bioreactor_2", "47_C", "findel_DEL_13")],
         host="Bifidobacterium thermacidophilum", event="deletion",
         kind="integrative conjugative element (MobF)"),
]

# category, colour (Okabe-Ito), regex over "gene product pfam" in lower case; first match wins
CATEGORIES = [
    # antibiotic resistance (2026-09-25, the infant_3 12_C E. faecalis island): named resistance genes and families
    ("antibiotic resistance", "#000000",
     r"\bant\(|\baph\(|\baac\(|\blnu\(|\blsa\(|\bspw\b|\btet\(|\berm\(|\bvat\(|\bcat[a-z]?\b|aminoglycoside|"
     r"lincosamide|streptogramin|ribosomal protection|tetracycline resistance|beta-lactamase|chloramphenicol|vancomycin"),
    ("integration / excision", "#D55E00",
     r"integrase|recombinase|excisionase|\bxis\b|transposase|resolvase|invertase"),
    ("conjugation / mobilisation", "#0072B2",
     r"\btra[a-z]?\b|conjugat|relaxase|\bmob[a-z]?\b|mobilization|virb|virD|trb|type iv secretion|plasmid transfer|t4cp|pilus"),
    ("defense / anti-defense", "#CC79A7",
     r"restriction|methyltransferase|methylase|antitoxin|toxin|abi[a-z]*|antirestriction|\bard[a-z]\b|crispr|\bcas\d|socA|panacea"),
    ("regulation", "#E69F00",
     r"regulator|repressor|\bxre\b|lysr|helix-turn-helix|\bhth\b|sigma factor|polymerase sigma|anti-sigma"),
    # phage genes (2026-09-25, the 96plex 7_C prophage): the virion genes of finddel.annotate's PHAGE_STRUCT_RE in
    # words, and the lysis module; a bare "Phage protein" stays "other annotated"
    ("virion (head / packaging / tail)", "#882255",
     r"terminase|portal|capsid|prohead|head[- ]tail|head morphogenesis|head decoration|neck|tail|baseplate|"
     r"tape[- ]measure|hk97 gp10|phage_connect|phage_h_t_join"),
    ("lysis", "#F0E442", r"holin|endolysin|lysozyme|amidase|spanin|peptidase m15|lysis"),
    ("replication / DNA maintenance", "#009E73",
     r"primase|replication|single-strand|ssb|topoisomerase|polymerase|helicase|partition|\bpar[ab]\b|repair|recombination protein|rad50|sbcc"),
    ("other annotated", "#56B4E9", r"."),
]
HYPO = ("hypothetical", "#BBBBBB")
ABBREV = [("family protein", ""), ("domain-containing protein", ""), (" protein", ""), ("Conjugative transposon", "CTn"),
          ("conjugative transposon", "CTn"), ("transcriptional regulator", "regulator"),
          ("Transcriptional regulator", "regulator"), ("site-specific", "ss"), ("DNA-methyltransferase", "MTase"),
          ("methyltransferase", "MTase"), ("Methyltransferase", "MTase"), ("Restriction endonuclease", "REase"),
          ("restriction endonuclease", "REase"), ("(pseudo) ", "psi-"), ("Cytosine-specific", "C5"),
          ("autoproteolytic subunit", ""), ("intramembrane metalloprotease", "protease"),
          ("Single-stranded DNA-binding", "SSB"), ("plasmid conjugal transfer", ""), (" family", ""),
          ("  ", " ")]


def category(gene: str, product: str, pfam: str) -> tuple[str, str]:
    p = product.strip().lower().replace("(pseudo) ", "")
    if not p or p.startswith("hypothetical") or p in ("unknown", "uncharacterized protein") or p.startswith("duf"):
        return HYPO
    text = " ".join([gene, product, pfam]).lower()
    # housekeeping methyltransferases (rRNA / tRNA / quinone biosynthesis) are not R-M genes, and a bare
    # "Polymerase nucleotidyl transferase domain" protein (Pfam NTP_transf) is not a replication gene
    if re.search(r"\b(rlm|rsm|trm|ubi|men)[a-z]\b|rrna|trna|nucleotidyl ?transferase domain", gene.lower() + " " + product.lower()):
        return CATEGORIES[-1][:2]
    for name, col, rx in CATEGORIES:
        if re.search(rx, text):
            return name, col
    return CATEGORIES[-1][:2]


def short_label(gene: str, product: str, cat: str) -> str:
    if cat == HYPO[0]:
        return "hyp."
    if cat == "antibiotic resistance" and gene:               # the resistance gene's own name says the most
        return gene
    s = product.strip()
    for a, b in ABBREV:
        s = s.replace(a, b)
    s = s.strip(" ,;")
    if gene and gene.lower() not in s.lower():
        s = f"{gene} {s}" if len(s) + len(gene) < 22 else gene
    return s if len(s) <= 22 else s[:21].rstrip() + "."


def vcf_record(sample: str, contig: str, rid: str) -> dict:
    path = find_vcf(os.path.join(RUN2, sample, "phylum", contig, contig))
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if not line.startswith("#") and len(f) > 7 and f[2] == rid:
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
            return dict(sample=sample, contig=contig, id=rid, pos=int(f[1]), filter=f[6], **info)
    raise SystemExit(f"{rid} not in {path}")


EVENT = {"INS": "insertion", "DEL": "deletion", "REP": "replacement (inserted sequence)"}
CLASS_TEXT = {"ICE_conjugative": "integrative conjugative element", "integrative_element": "integrative element",
              "IS_transposon": "IS / transposon", "defense_island": "defense island", "prophage": "prophage",
              "phage_satellite": "phage satellite",
              "plasmid": "plasmid-like element", "other_accessory": "other accessory element"}


def host_name(sample: str, contig: str) -> str:
    """Lowest GTDB rank of the contig: 'Genus species', or 'Genus sp.', from results/run2/<sample>/contigs_meta.tsv."""
    for r in csv.DictReader(open(os.path.join(RUN2, sample, "contigs_meta.tsv")), delimiter="\t"):
        if r["short"] == contig:
            ranks = dict(x.split("__", 1) for x in r["classification"].split(";") if "__" in x)
            if ranks.get("s"):
                return ranks["s"]
            for k in ("g", "f", "o", "c", "p"):
                if ranks.get(k):
                    return f"{ranks[k]} sp." if k == "g" else f"{ranks[k]} ({ {'f': 'family', 'o': 'order', 'c': 'class', 'p': 'phylum'}[k]})"
    return "unclassified"


def showcase_elements(table: str) -> list[dict]:
    """The picked rows of bench/showcase_run2.py's showcase_table.tsv as ELEMENTS entries."""
    out = []
    for r in csv.DictReader(open(table), delimiter="\t"):
        if r.get("pick") != "yes":
            continue
        d = os.path.join(os.path.dirname(table), r["sample"], "annot")
        out.append(dict(key=r["sv_class"], genes_path=os.path.join(d, "sv_genes.tsv"), sv_id=r["uid"],
                        annot_path=os.path.join(d, "sv_annotation.tsv"),
                        records=[(r["sample"], r["contig"], r["id"])], host=host_name(r["sample"], r["contig"]),
                        event=(f"insertion replacing {int(r['size']) / 1000:.1f} kb of host" if r["svtype"] == "REP"
                               else EVENT.get(r["svtype"], r["svtype"])),
                        kind=CLASS_TEXT.get(r["sv_class"], r["sv_class"]) + f", audit {r['verdict']}"))
    return out


def build(annot: str, out: str, elements: list[dict] | None = None):
    genes_rows, el_rows = [], []
    for el in elements or ELEMENTS:
        recs = [vcf_record(*r) for r in el["records"]]
        gpath = el.get("genes_path") or os.path.join(annot, el["genes"] + ".genes.tsv")
        rows = list(csv.DictReader(open(gpath), delimiter="\t"))
        rows = [r for r in rows if r["feature_type"] == "cds" and (not el.get("sv_id") or r["sv_id"] == el["sv_id"])]
        rows.sort(key=lambda r: int(r["start"]))
        for i, r in enumerate(rows, 1):
            cat, _ = category(r["gene"], r["product"], r["pfam"])
            genes_rows.append(dict(element=el["key"], gene_no=i, start=int(r["start"]), end=int(r["end"]),
                                   strand=r["strand"], length_bp=int(r["end"]) - int(r["start"]) + 1,
                                   gene=r["gene"], product=r["product"], pfam=r["pfam"], category=cat,
                                   label=short_label(r["gene"], r["product"], cat)))
        size = abs(int(recs[0]["SVLEN"]))
        if el.get("annot_path"):                               # the annotated sequence: insert, deleted segment, REP insert
            for a in csv.DictReader(open(el["annot_path"]), delimiter="\t"):
                if a["sv_id"] == el["sv_id"] and a.get("seq_len"):
                    size = int(float(a["seq_len"]))
        el_rows.append(dict(element=el["key"], host=el["host"], event=el["event"], kind=el["kind"], length_bp=size,
                            n_cds=len(rows), n_hypothetical=sum(1 for g in genes_rows if g["element"] == el["key"]
                                                               and g["category"] == HYPO[0]),
                            samples=";".join(r["sample"] for r in recs), contigs=";".join(r["contig"] for r in recs),
                            ids=";".join(r["id"] for r in recs), pos=";".join(str(r["pos"]) for r in recs),
                            support=";".join(r["SUPPORT"] for r in recs), af=";".join(r["AF"] for r in recs),
                            homlen=";".join(r.get("HOMLEN", "") for r in recs),
                            closure=";".join(r.get("CLOSURE", "") for r in recs),
                            filter=";".join(r["filter"] for r in recs)))
    os.makedirs(out, exist_ok=True)
    for name, rows in (("element_maps_source_data.csv", genes_rows), ("element_maps_elements.csv", el_rows)):
        with open(os.path.join(out, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
    print(f"wrote {len(genes_rows)} gene rows and {len(el_rows)} elements to {out}")


def spread(xs: list[float], gap: float, lo: float, hi: float) -> list[float]:
    """Positions >= gap apart, as close as possible to xs (sorted input), inside [lo, hi]."""
    pos = list(xs)
    for _ in range(5000):
        moved = False
        for i in range(1, len(pos)):
            d = pos[i] - pos[i - 1]
            if d < gap:
                shift = (gap - d) / 2
                pos[i - 1] -= shift; pos[i] += shift; moved = True
        pos = [min(max(p, lo), hi) for p in pos]
        if not moved:
            break
    return pos


def plot(out: str):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrow, Patch

    plt.rcParams.update({"font.size": 6, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    genes = list(csv.DictReader(open(os.path.join(out, "element_maps_source_data.csv"))))
    els = list(csv.DictReader(open(os.path.join(out, "element_maps_elements.csv"))))
    colours = {n: c for n, c, _ in CATEGORIES} | {HYPO[0]: HYPO[1]}
    mm = 1 / 25.4
    order = ["antibiotic resistance", "integration / excision", "conjugation / mobilisation", "virion (head / packaging / tail)", "lysis",
             "replication / DNA maintenance", "defense / anti-defense", "regulation", "other annotated"]
    for k, el in enumerate(els):                              # one figure per element (shuai, 2026-09-23: "画成两个图")
        L = int(el["length_bp"])
        eg = [g for g in genes if g["element"] == el["element"]]
        used = {g["category"] for g in eg}                    # only the categories this element's genes use
        handles = ([Patch(color=colours[n], label=n) for n in order if n in used]
                   + ([Patch(color=HYPO[1], label=HYPO[0])] if HYPO[0] in used else []))
        if L > 30000:                                          # two tracks of ~L/2, split between genes near the middle
            cut = min(eg, key=lambda g: abs(int(g["start"]) - L / 2))
            split = int(cut["start"]) - 1
            spans = [(0, split), (split, L)]
            half = max(b - a for a, b in spans) + 500
        else:                                                  # a short element: one track at its own scale
            spans = [(0, L)]
            half = max(L, 12000) + 500
        gap = half / 170 * 3.0                                 # ~3 mm between neighbouring labels on one side
        fig, axes = plt.subplots(len(spans), 1, figsize=(183 * mm, (135 if len(spans) == 2 else 75) * mm), squeeze=False,
                                 gridspec_kw=dict(hspace=0.05, left=0.035, right=0.985,
                                                  top=0.92 if len(spans) == 2 else 0.86,
                                                  bottom=0.09 if len(spans) == 2 else 0.16))
        axes = axes[:, 0]
        for t, (a, b) in enumerate(spans):
            ax = axes[t]
            ax.set_xlim(-600, half + 1600); ax.set_ylim(-1.0, 1.0); ax.axis("off")
            x0 = 0                                             # each track starts at its own 0
            ax.plot([x0, b - a], [0, 0], color="#555555", lw=0.6, zorder=1)
            if t == 0:
                ax.plot([-500, 0], [0, 0], color="#000000", lw=1.6, zorder=1)
                ax.text(-550, 0.06, "host", ha="right", va="bottom", fontsize=5, color="#000000")
            if t == len(spans) - 1:
                ax.plot([b - a, b - a + 500], [0, 0], color="#000000", lw=1.6, zorder=1)
                ax.text(b - a + 550, 0.06, "host", ha="left", va="bottom", fontsize=5, color="#000000")
            tg = [g for g in eg if a <= int(g["start"]) - 1 < b]
            for g in tg:
                s, e = int(g["start"]) - 1 - a, int(g["end"]) - a
                d = 1 if g["strand"] == "+" else -1
                xs = (s, e) if d == 1 else (e, s)
                ax.add_patch(FancyArrow(xs[0], 0, xs[1] - xs[0], 0, width=0.13, head_width=0.20,
                                        head_length=min(350, abs(e - s) * 0.4), length_includes_head=True,
                                        color=colours[g["category"]], lw=0.2, ec="#333333", zorder=3))
            for side, sgn in ((0, 1), (1, -1)):
                sg = [g for i, g in enumerate(tg) if i % 2 == side]
                mids = [(int(g["start"]) + int(g["end"])) / 2 - a for g in sg]
                lx = spread(mids, gap, 0, b - a)
                for g, m, x in zip(sg, mids, lx):
                    y0, y1 = sgn * 0.12, sgn * 0.26
                    ax.plot([m, m, x], [y0, y1 - sgn * 0.06, y1], color="#999999", lw=0.3, zorder=2)
                    ax.text(x, y1 + sgn * 0.01, f"{g['gene_no']} {g['label']}", rotation=55 * sgn,
                            rotation_mode="anchor", ha="left", va="center", fontsize=4.6,
                            fontstyle="normal", color="#111111")
            # scale: tick every 5 kb in element coordinates
            for kb in range(0, L // 1000 + 1, 5):
                x = kb * 1000 - a
                if 0 <= x <= b - a:
                    ax.plot([x, x], [-0.05, 0.05], color="#555555", lw=0.4, zorder=2)
                    ax.text(x, -0.07, f"{kb} kb", ha="center", va="top", fontsize=3.8, color="#555555")
            if t == 0:
                name, suffix = el["host"], ""                 # italic taxon name, rank qualifier upright
                for q in (" sp.", " (family)", " (order)", " (class)", " (phylum)"):
                    if name.endswith(q):
                        name, suffix = name[: -len(q)], q
                w = name.split(" ")
                if len(w) == 2 and w[1][:2] == "sp" and w[1][2:].isdigit():   # GTDB placeholder epithet stays upright
                    name, suffix = w[0], " " + w[1] + suffix
                host = r"$\mathit{" + name.replace(" ", r"\ ").replace("-", "\u2010") + "}$" + suffix
                reads = " + ".join(el["support"].split(";")); afs = " / ".join(el["af"].split(";"))
                n_s = len(el["samples"].split(";"))
                where = f"{el['contigs'].replace(';', ' / ')}" + (f", identical in {n_s} samples" if n_s > 1 else "")
                title = (f"{host} {where}: {int(el['length_bp']) / 1000:.1f} kb {el['event']}, {el['kind']}\n"
                         f"     {reads} reads, AF {afs}; {el['n_cds']} CDS, {el['n_hypothetical']} hypothetical")
                ax.set_title(title, loc="left", fontsize=6.5, pad=2, linespacing=1.3)
            if t > 0:
                ax.text(-550, -0.9, f"(continued, from {a / 1000:.1f} kb)", fontsize=4.6, color="#555555", ha="left")
        fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=5.5, handlelength=1.2,
                   bbox_to_anchor=(0.5, 0.005))
        name = f"element_map_{el['element']}"
        for ext, kw in (("pdf", {}), ("png", {"dpi": 300})):
            fig.savefig(os.path.join(out, f"{name}.{ext}"), **kw)
        plt.close(fig)
        print(f"figure {os.path.join(out, name + '.pdf')} and .png")
    for el in els:
        eg = [g for g in genes if g["element"] == el["element"]]
        counts = {}
        for g in eg:
            counts[g["category"]] = counts.get(g["category"], 0) + 1
        print(el["element"], el["length_bp"], "bp,", len(eg), "CDS:", counts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build", action="store_true", help="write the source data from the annotation first")
    ap.add_argument("--annot-dir", default=ANNOT)
    ap.add_argument("--out-dir", default=OUT)
    ap.add_argument("--showcase", help="showcase_table.tsv of bench/showcase_run2.py: draw its picked rows instead")
    a = ap.parse_args()
    if a.build:
        build(a.annot_dir, a.out_dir, showcase_elements(a.showcase) if a.showcase else None)
    plot(a.out_dir)


if __name__ == "__main__":
    main()
