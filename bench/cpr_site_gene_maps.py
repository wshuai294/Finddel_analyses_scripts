"""Gene maps of the element alleles of the Sacchari-3 site matrix (bench/plot_cpr_site_matrix.py), with the host genes and
tRNAs on both sides of every integration site (shuai 2026-11-09: "把这里的几个 indel 的基因图画在同一个 pdf 上面，把插入位点前后的
宿主基因，还有 tRNA 也画出来。我想看看他们有没有什么 pattern").

Every allele is a window of its construct (allele_reads/constructs.fa = the whole Sacchari_3 with the allele's edit, written by
bench/curated_cpr_allele_reads.py): the element interval in construct coordinates (1-based closed) + FLANK bp of host on each side.
  windows   constructs.fa -> <out>/windows.fna, windows.tsv (element interval and sub-segments in window coordinates)
  table     ORFs (pyrodigal trained on Sacchari_3); element proteins take the EXISTING structure-aided annotation
            (struct_annot/protein_annotation.tsv, every representative protein an ORF contains at >= 90 % identity; ORFs of one gene split by frameshifts get a split_group; shuai: "不需要再注释了"); the host
            flank genes were never annotated (whole-genome bakta array 59272 cancelled), so every ORF also gets Pfam 36 --cut_ga;
            tRNAscan-SE -B; cmsearch RF03000 (LOOT RNA) -> the figure's source data bench/figures/cpr_site_gene_maps/cpr_site_gene_maps_source_data.csv
            (one row per feature per allele, window coordinates; plot: bench/plot_cpr_site_gene_maps.py)
Sacchari_B (shuai 2026-11-10: "make a same plot for sacchari-B"): the alleles of the Sacchari_B site matrix (ALLELES_B; constructs of
allele_reads_B/, ORF model trained on Sacchari_B; outputs <out>_B/ and bench/figures/cpr_site_gene_maps_B/).
usage: python bench/cpr_site_gene_maps.py <summary dir> windows|table [Sacchari_3|Sacchari_B]   (env finddel)"""
import collections, csv, os, re, sys

S = sys.argv[1].rstrip("/"); STEP = sys.argv[2]
GENOME = sys.argv[3] if len(sys.argv) > 3 else "Sacchari_3"
SUFFIX = "" if GENOME == "Sacchari_3" else "_" + GENOME.split("_")[1]
OUT = f"{S}/site_gene_maps{SUFFIX}"; os.makedirs(OUT, exist_ok=True)
FIG = f"/groups/banfield/projects/multienv/findel/bench/figures/cpr_site_gene_maps{SUFFIX}"; os.makedirs(FIG, exist_ok=True)
FLANK = 6000
B = 7874; A = 7095   # module B / module A lengths (constructs.tsv body_bp of E018 / E020)
# key (= matrix column), construct, site, name, element start, element end (construct coordinates), sub-segments (name, start, end)
ALLELES = [
    ("E025", "E025", "tRNA-Pro(TGG)", "E025 (3.3 kb)", 157909, 157908 + 3265, []),
    ("E015", "E015", "tRNA-Arg(TCT)", "UmuC-IE (10.0 kb)", 173234, 173233 + 10009, []),
    ("E011", "E011", "tRNA-Gly(GCC)", "E011 (13.4 kb)", 207286, 207285 + 13387, []),
    ("E013", "E013", "tRNA-Gly(GCC)", "E013, E011 relative (10.8 kb)", 207286, 207285 + 10842, []),
    ("E001", "E001", "tRNA-Glu(TTC)", "Cu-ICE core only (34.4 kb)", 314198, 348574, [("Cu-ICE core", 314198, 348574)]),
    ("E020", "E020", "tRNA-Glu(TTC)", "Cu-ICE core + module A (41.5 kb)", 314198, 348574 + A, [("Cu-ICE core", 314198, 348574), ("module A", 348575, 348574 + A)]),
    ("E018", "E018", "tRNA-Glu(TTC)", "Cu-ICE core + module B (42.3 kb)", 314198, 348574 + B, [("Cu-ICE core", 314198, 348574), ("module B", 348575, 348574 + B)]),
    ("E004", "E004", "tRNA-Glu(TTC)", "IE-23.5 = 15.6 kb element + module B", 313032, 313031 + 23494, [("15.6 kb element", 313032, 313031 + 23494 - 7876), ("module B", 313031 + 23494 - 7875, 313031 + 23494)]),
    ("E002_385", "E002_385", "tRNA-Gln(CTG)", "Defense-ICE at 385 kb (26.5 kb)", 385418, 385417 + 26530, []),
    ("E002_631", "E002_631", "tRNA-Gln(TTG)", "Defense-ICE at 631 kb (26.5 kb)", 631420, 631419 + 26527, []),
    ("E021_resident", "E021_resident", "tRNA-Asn(GTT)", "resident element (8.9 kb)", 676061, 684990, []),
    ("E021", "E021", "tRNA-Asn(GTT)", "NACHT-IE (6.8 kb)", 676061, 676060 + 6826, []),
    ("E006", "E006", "ychF", "ychF-IE-A (19.5 kb)", 936446, 936445 + 19517, []),
]
# Sacchari_B (allele_reads_B/constructs.tsv: element = junction + 1 .. junction + body_bp). The assembly carries E007 (18,392 bp) with
# E016 (8,803 bp) nested at its start, and the 617 bp that typeI-RM-IE replaces at tRNA-Lys(CTT).
ALLELES_B = [
    ("E017", "E017", "tRNA-Lys(TTT)", "E017 IS (8.8 kb)", 109975, 109974 + 8772, []),
    ("E022", "E022", "tRNA-Pro(TGG)", "E022 (6.0 kb)", 138635, 138634 + 6049, []),
    ("LYS176_resident", "LYS176_empty", "tRNA-Lys(CTT)", "resident 617 bp (the assembly)", 176103, 176102 + 617, []),
    ("E012", "E012", "tRNA-Lys(CTT)", "typeI-RM-IE (12.8 kb)", 176103, 176102 + 12835, []),
    ("E007", "E007", "tRNA-Gly(GCC)", "E007 with E016 nested (18.4 kb)", 280343, 280342 + 18392, [("E016 (nested)", 280343, 280342 + 8803), ("E007", 280343 + 8803, 280342 + 18392)]),
    ("E007_noE016", "E007_noE016", "tRNA-Gly(GCC)", "E007 without E016 (9.6 kb)", 280343, 280342 + 18392 - 8803, []),
    ("E008", "E008", "tRNA-Gln(CTG)", "RM-IE (17.6 kb)", 388033, 388032 + 17588, []),
    ("E019", "E019", "tRNA-Gln(CTG)", "HEPN-IE (7.1 kb)", 388031, 388030 + 7138, []),
    ("E014", "E014", "tRNA-Tyr(GTA)", "E014 (10.1 kb)", 513067, 513066 + 10086, []),
    ("E009", "E009", "tRNA-Asn(GTT)", "ABC3C-IE (14.2 kb)", 614046, 614045 + 14169, []),
    ("E023", "E023", "ychF", "E023 (5.9 kb)", 854107, 854106 + 5943, []),
    ("E005", "E005", "ychF", "ychF-IE-B (21.9 kb)", 854108, 854107 + 21932, []),
]
if GENOME == "Sacchari_B": ALLELES = ALLELES_B


def fasta(fn):
    d = {}; k = None
    for l in open(fn):
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


if STEP == "windows":
    cons = fasta(f"{S}/allele_reads{SUFFIX}/constructs.fa")
    with open(f"{OUT}/windows.fna", "w") as fa, open(f"{OUT}/windows.tsv", "w") as tv:
        tv.write("allele\tsite\tname\tconstruct\twin_start\twin_end\tel_start\tel_end\tsegments\n")
        for key, c, site, name, s, e, segs in ALLELES:
            ws, we = max(1, s - FLANK), min(len(cons[c]), e + FLANK); off = ws - 1
            fa.write(f">{key}\n{cons[c][ws - 1:we]}\n")
            tv.write("\t".join(map(str, [key, site, name, c, ws, we, s - off, e - off, ";".join(f"{n}:{a - off}-{b - off}" for n, a, b in segs)])) + "\n")
            print(key, site, name, "window", ws, we, "element", e - s + 1, "bp")
    print("wrote", f"{OUT}/windows.fna", f"{OUT}/windows.tsv")

elif STEP == "table":
    import subprocess, pyrodigal
    BIN = os.path.dirname(sys.executable); C = os.path.dirname(os.path.dirname(S)); T = 8
    def run(cmd): subprocess.run(cmd, shell=True, check=True)
    W = {r["allele"]: r for r in csv.DictReader(open(f"{OUT}/windows.tsv"), delimiter="\t")}
    win = fasta(f"{OUT}/windows.fna")
    # ORFs: pyrodigal trained on the whole Sacchari_3 (the windows are 15-54 kb, too short to train on)
    gf = pyrodigal.GeneFinder(); gf.train(next(iter(fasta(f"{C}/Sacchari_single/{GENOME}/{GENOME}.fa").values())).encode())
    rows = []
    with open(f"{OUT}/orfs.faa", "w") as fa:
        for a, sq in win.items():
            for k, g in enumerate(gf.find_genes(sq.encode()), 1):
                pid = f"{a}_{k}"; fa.write(f">{pid}\n{g.translate().rstrip('*')}\n")
                rows.append(dict(allele=a, feature="CDS", start=g.begin, end=g.end, strand="+" if g.strand > 0 else "-", locus=pid, partial=int(g.partial_begin or g.partial_end)))
    # element proteins: the existing structure-aided annotation (struct_annot/protein_annotation.tsv) through the best diamond hit
    SA = f"{S}/struct_annot"
    run(f"diamond makedb --in {SA}/rep_proteins.faa -d {OUT}/rep --quiet && diamond blastp -q {OUT}/orfs.faa -d {OUT}/rep -o {OUT}/orfs_vs_rep.tsv --quiet -p {T} "
        f"--max-target-seqs 25 --evalue 1e-10 --outfmt 6 qseqid sseqid pident length qlen slen bitscore qstart qend")
    PA = {r["id"]: r for r in csv.DictReader(open(f"{SA}/protein_annotation.tsv"), delimiter="\t")}
    # An ORF takes EVERY representative protein it contains, not only the best hit: the representative record of an element can carry
    # frameshifts (Defense-ICE: three defense genes of 505 / 838 / 746 aa are 2 + 3 + 4 named fragments in struct_annot), so an intact
    # ORF of another record covers several fragments. Best hit first; a further hit is taken when >= 80 % of the representative lies
    # in the ORF and it overlaps the hits already taken by < 20 % of its own length.
    hits = collections.defaultdict(list)
    for l in open(f"{OUT}/orfs_vs_rep.tsv"):
        q, s_, pid, ln, ql, sl, bs, qs, qe = l.split("\t")
        if float(pid) >= 90 and int(ln) >= 0.8 * min(int(ql), int(sl)): hits[q].append((float(bs), s_, float(pid), int(qs), int(qe), int(ln), int(ql), int(sl)))
    best = {}
    for q, hs in hits.items():
        hs.sort(reverse=True); acc = [hs[0]]
        for h in hs[1:]:
            if h[5] >= 0.8 * h[7] and sum(max(0, min(h[4], x[4]) - max(h[3], x[3]) + 1) for x in acc) < 0.2 * (h[4] - h[3] + 1): acc.append(h)
        best[q] = sorted(acc, key=lambda h: h[3])
    PRIO = ["LSR (the integrase)", "conjugation", "defense / restriction-modification", "other recombinase / transposase / IS", "replication / repair / nucleic-acid enzyme",
            "metal / stress / metabolism (host-benefit cargo)", "regulation", "phage-like", "other named protein", "fold match only", "unknown"]   # class of an ORF made of several representatives: the first of these
    # ORFs of one gene split by frameshifts: representatives joined by one intact ORF anywhere (union), or one representative hit by several ORFs
    root = {}
    def find(x):
        while root.get(x, x) != x: x = root[x]
        return x
    # The gene key joins EVERY representative an ORF matches under the containment filter above, not only the ones taken for its name:
    # struct_annot holds the same gene once intact and once as frameshift fragments from another record (module B's LSR = E018_19,
    # 520 aa, and E001_55 + E001_56, 323 + 185 aa), the intact ORF takes only the intact representative (the fragments overlap it),
    # so the two pieces of E004 (best hits E001_55 and E018_19) had different keys and were drawn as two unrelated genes.
    intact = collections.defaultdict(int)
    for q, hs in hits.items():
        for h in hs[1:]: root[find(h[1])] = find(hs[0][1])
    for q, hs in hits.items():
        k = find(hs[0][1]); intact[k] = max([intact[k]] + [max(h[6], h[7]) for h in hs])
    # Pfam 36 (--cut_ga) of every ORF: the host flank genes have no annotation on disk (the whole-genome bakta array 59272 was cancelled)
    if not os.path.exists(f"{OUT}/pfam36.domtbl"):
        run(f"hmmsearch --cpu {T} --cut_ga --domtblout {OUT}/pfam36.domtbl.tmp -o /dev/null /shared/db/pfam/36/Pfam-A.hmm {OUT}/orfs.faa && mv {OUT}/pfam36.domtbl.tmp {OUT}/pfam36.domtbl")
    pf = collections.defaultdict(list)
    for l in open(f"{OUT}/pfam36.domtbl"):
        if not l.startswith("#"): f = l.split(); pf[f[0]].append((int(f[19]), f[3]))
    for r in rows:
        r["pfam"] = ",".join(dict.fromkeys(n for _, n in sorted(pf.get(r["locus"], []))))
        acc = best.get(r["locus"], []); ps = [PA[h[1]] for h in acc if h[1] in PA]
        names = list(dict.fromkeys(p["annotation"] for p in ps))
        fc = min((p["function_class"] for p in ps), key=lambda c: PRIO.index(c) if c in PRIO else len(PRIO)) if ps else ""
        r.update(rep=";".join(h[1] for h in acc), rep_identity=";".join(f"{h[2]:.1f}" for h in acc), annotation=" / ".join(names), function_class=fc,
                 lsr=max((p["lsr"] for p in ps), default=""), split_group="", _key=find(acc[0][1]) if len(acc) == 1 else "", _aa=(r["end"] - r["start"] + 1) // 3)
    for a_ in dict.fromkeys(r["allele"] for r in rows):          # consecutive single-representative ORFs of one strand with the same gene key = one split gene
        rr = sorted((r for r in rows if r["allele"] == a_), key=lambda r: r["start"]); i = 0
        while i < len(rr):
            j = i
            while rr[i]["_key"] and j + 1 < len(rr) and rr[j + 1]["_key"] == rr[i]["_key"] and rr[j + 1]["strand"] == rr[i]["strand"]: j += 1
            if j > i and sum(x["_aa"] for x in rr[i:j + 1]) <= 1.15 * intact[rr[i]["_key"]]:
                for x in rr[i:j + 1]: x["split_group"] = f"{a_}:{rr[i]['_key']}"; x["lsr"] = max(y["lsr"] for y in rr[i:j + 1])   # the pieces of a split LSR are the LSR
            i = j + 1
    # tRNAs (tRNAscan-SE -B) and the LOOT RNA (cmsearch RF03000 --cut_ga) on the windows
    if not os.path.exists(f"{OUT}/trna.txt"): run(f"tRNAscan-SE -B -q -o {OUT}/trna.txt {OUT}/windows.fna > {OUT}/trna.log 2>&1")
    for l in open(f"{OUT}/trna.txt"):
        f = l.split()
        if len(f) < 9 or not f[2].isdigit(): continue
        a, b = int(f[2]), int(f[3])
        rows.append(dict(allele=f[0], feature="tRNA", start=min(a, b), end=max(a, b), strand="+" if a < b else "-", locus="", annotation=f"tRNA-{f[4]}({f[5]})", pfam="", function_class="", lsr="", rep="", rep_identity="", partial=0))
    run(f"cmsearch --cpu {T} --cut_ga --tblout {OUT}/loot.tbl -o /dev/null /groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/pattern/RF03000.cm {OUT}/windows.fna")
    for l in open(f"{OUT}/loot.tbl"):
        if l.startswith("#"): continue
        f = l.split(); a, b = sorted((int(f[7]), int(f[8])))
        rows.append(dict(allele=f[0], feature="LOOT", start=a, end=b, strand=f[9], locus="", annotation=f"LOOT RNA RF03000 (score {f[14]})", pfam="", function_class="", lsr="", rep="", rep_identity="", partial=0))
    out = f"{FIG}/cpr_site_gene_maps{SUFFIX}_source_data.csv"
    cols = ["allele", "site", "name", "window_bp", "el_start", "el_end", "segments", "feature", "start", "end", "strand", "where", "locus", "partial", "annotation", "function_class", "lsr", "pfam", "rep", "rep_identity", "split_group"]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, extrasaction="ignore", restval=""); w.writeheader()
        for key in W:
            x = W[key]; es, ee = int(x["el_start"]), int(x["el_end"])
            for r in sorted((r for r in rows if r["allele"] == key), key=lambda r: r["start"]):
                mid = (r["start"] + r["end"]) / 2
                where = "element" if es <= mid <= ee else "host"
                if where == "host" and r["start"] <= ee and r["end"] >= es: where = "host_boundary"   # a host gene that reaches into the element interval
                if where == "element" and (r["start"] < es or r["end"] > ee): where = "element_boundary"
                w.writerow(dict(r, site=x["site"], name=x["name"], window_bp=int(x["win_end"]) - int(x["win_start"]) + 1, el_start=es, el_end=ee, segments=x["segments"], where=where))
    print("source data:", out, "| features:", len(rows))
    for key in W:
        rr = [r for r in rows if r["allele"] == key]; n = collections.Counter(r["feature"] for r in rr)
        print(" ", key, dict(n), "ORFs with an existing annotation:", sum(1 for r in rr if r.get("rep")), "| with Pfam:", sum(1 for r in rr if r["feature"] == "CDS" and r["pfam"]))
