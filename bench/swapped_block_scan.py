#!/usr/bin/env python
"""Pairs of release indels whose sequences hold the same two blocks in SWAPPED order (shuai 2026-12-28: "besides the
L7 example of Figure 5, is there another indel in which the two elements are in a different order?").

The L7 pattern: record q = block A | block B, record t = block B | block A, both blocks on the same strand. In an
all-vs-all alignment of the indel sequences (minimap2 -x asm20 -X -c: no self hit, each pair once, no long join) that is
two alignment pieces of ONE strand whose order in q is the reverse of their order in t.

Steps
  1. pieces: alignments of >= --min-piece bp and identity >= --min-id (1 - de).
  2. a piece is a REPEAT of its pair, and is dropped, when another piece of the pair covers >= half of its q interval at
     a different place of t, or >= half of its t interval at a different place of q (an IS in two copies, an internal
     duplication: such a pair looks swapped without being so).
  3. swapped pair of pieces: same strand, order in q opposite to the order in t (strand -: after flipping t), overlap
     in q and in t <= --max-ovl of the shorter piece. The best pair of pieces (largest summed length) is the row of q, t.
  4. the rotation test: an insertion B|A after a genome copy of A is the SAME event as A|B before it (a tandem
     duplication, or a breakpoint that slides over a repeat). For each record of a row the genome flanks of the record
     (--flank bp, or the length of the longer block) are aligned to the record sequence (mappy asm20); `flank_copy` gives
     the longest flank piece that lies next to the breakpoint in the flank and reaches the far end of the record (the
     signature of a rotation), 0 = none.
  5. cases: connected components of the rows (records as nodes).

Two target sets (--targets):
  indels   the PAF is the indel sequences against themselves; a row = two records, each holding one order.
  genomes  the PAF is the indel sequences against whole genomes (headers <genome_id>|<contig>): the L7 form, one order is an
           indel and the other is assembled in a genome, where it need not be an indel. Here the two pieces must lie within
           --near bp of each other in the genome, the pieces inside the record's own interval of its own genome are left out
           first (a deletion aligns to itself), and step 4 tests the record only: a second copy of a block in the genome
           is caught by step 2. Cases = the sequence clusters of the records (column `cluster` of records.tsv).

Coordinates in the output are 1-based closed. Output: <out>/swapped_pairs[_genomes].tsv (one row per record pair or per
record and genome), <out>/swapped_cases[_genomes].tsv (one row per case, with its best row).
usage (env finddel): python bench/swapped_block_scan.py --paf all_vs_all.paf --out DIR
                     python bench/swapped_block_scan.py --paf indels_vs_genomes.paf --targets genomes --out DIR
"""
import argparse, collections, csv, os, sys
import mappy, pysam

F = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--paf", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--release", default=f"{F}/release/complete_indels_2026-12-22")
ap.add_argument("--min-piece", type=int, default=2000)
ap.add_argument("--min-id", type=float, default=0.90)
ap.add_argument("--max-ovl", type=float, default=0.10)
ap.add_argument("--flank", type=int, default=20000)
ap.add_argument("--targets", choices=("indels", "genomes"), default="indels")
ap.add_argument("--near", type=int, default=20000, help="genomes: largest distance (bp) between the two pieces in the genome")
ap.add_argument("--records", default=f"{F}/release/indel_mobility_gene_2026-12-22_sides/records.tsv")
a = ap.parse_args()

EXCLUDED = ("asthma_", "pozobravo_1", "RHA_A58")            # never in a release since 2026-11-20; asserted below
meta = {}
for r in csv.DictReader(open(f"{a.release}/complete_indels_ge500bp.tsv"), delimiter="\t"):
    assert not r["sample"].startswith(EXCLUDED), r["sample"]
    meta[r["record_uid"]] = r
uid = lambda name: name.rsplit("|", 1)[0] if name.endswith(("|removed", "|inserted")) else name   # noqa: E731

# ---------------------------------------------------------------------------------------------- 1. pieces per pair
pairs = collections.defaultdict(list)
for line in open(a.paf):
    f = line.split("\t", 12)
    blen = int(f[10])
    if blen < a.min_piece:
        continue
    de = [x for x in line.rstrip().split("\t")[12:] if x.startswith("de:f:")]
    ident = 1 - float(de[0][5:]) if de else int(f[9]) / blen
    if ident < a.min_id:
        continue
    q, t = f[0], f[5]
    if a.targets == "indels" and uid(q) == uid(t):          # the two sides of one REP record
        continue
    if a.targets == "genomes":
        m = meta[uid(q)]
        if t.split("|")[0] == m["genome_id"] and m["type"] != "INS" and not q.endswith("|inserted") \
                and int(f[7]) + 1 >= int(m["start"]) - 50 and int(f[8]) <= int(m["end"]) + 50:
            continue                                        # the record on its own interval of its own genome
    pairs[(q, t)].append(dict(qs=int(f[2]), qe=int(f[3]), ts=int(f[7]), te=int(f[8]), strand=f[4], ident=ident,
                              ql=int(f[1]), tl=int(f[6])))
print(f"{len(pairs)} record pairs with a piece >= {a.min_piece} bp at >= {a.min_id}", file=sys.stderr)


def ovl(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


rows = []
for (q, t), ps in pairs.items():
    if len(ps) < 2:
        continue
    # ------------------------------------------------------------------------------------------ 2. repeats of the pair
    keep = []
    for i, p in enumerate(ps):
        rep = False
        for j, o in enumerate(ps):
            if i == j:
                continue
            oq, ot = ovl(p["qs"], p["qe"], o["qs"], o["qe"]), ovl(p["ts"], p["te"], o["ts"], o["te"])
            lq, lt = p["qe"] - p["qs"], p["te"] - p["ts"]
            if (oq >= 0.5 * lq and ot < 0.1 * lt) or (ot >= 0.5 * lt and oq < 0.1 * lq):
                rep = True
                break
        if not rep:
            keep.append(p)
    # ------------------------------------------------------------------------------------------ 3. swapped pieces
    best = None
    for i in range(len(keep)):
        for j in range(i + 1, len(keep)):
            p, o = keep[i], keep[j]
            if p["strand"] != o["strand"]:
                continue
            short = min(p["qe"] - p["qs"], o["qe"] - o["qs"], p["te"] - p["ts"], o["te"] - o["ts"])
            if ovl(p["qs"], p["qe"], o["qs"], o["qe"]) > a.max_ovl * short or ovl(p["ts"], p["te"], o["ts"], o["te"]) > a.max_ovl * short:
                continue
            first, second = (p, o) if p["qs"] < o["qs"] else (o, p)
            t_before = first["ts"] < second["ts"]            # order in t as written
            colinear = t_before if p["strand"] == "+" else not t_before
            if colinear:
                continue
            if a.targets == "genomes" and max(p["ts"], o["ts"]) - min(p["te"], o["te"]) > a.near:
                continue
            score = (first["qe"] - first["qs"]) + (second["qe"] - second["qs"])
            if best is None or score > best[0]:
                best = (score, first, second)
    if best:
        _, x, y = best
        cov_q = ((x["qe"] - x["qs"]) + (y["qe"] - y["qs"])) / x["ql"]
        cov_t = ((x["te"] - x["ts"]) + (y["te"] - y["ts"])) / x["tl"]
        rows.append(dict(q=q, t=t, strand=x["strand"], q_len=x["ql"], t_len=x["tl"],
                         q_piece1=f"{x['qs'] + 1}-{x['qe']}", t_piece1=f"{x['ts'] + 1}-{x['te']}", id1=f"{x['ident']:.4f}",
                         q_piece2=f"{y['qs'] + 1}-{y['qe']}", t_piece2=f"{y['ts'] + 1}-{y['te']}", id2=f"{y['ident']:.4f}",
                         len1=x["qe"] - x["qs"], len2=y["qe"] - y["qs"], cov_q=f"{cov_q:.3f}", cov_t=f"{cov_t:.3f}",
                         n_pieces_pair=len(ps), n_pieces_kept=len(keep)))
print(f"{len(rows)} record pairs with two swapped pieces", file=sys.stderr)

# ---------------------------------------------------------------------------------------------- 4. the rotation test
seqs = pysam.FastaFile(os.path.join(os.path.dirname(os.path.abspath(a.paf)), "indels_ge4kb.fa"))
genomes = {}
flank_cache = {}


def flank_copy(name):
    """longest piece (bp) of a genome flank that lies at the breakpoint in the flank and reaches the far end of the record
    sequence = a rotation; (bp, side). 0 when the record has no such copy. '|removed' of a REP is not tested (its other
    allele is the inserted sequence, not the empty site): NA."""
    if name in flank_cache:
        return flank_cache[name]
    m = meta[uid(name)]
    if m["type"] == "REP":
        flank_cache[name] = ("NA", "")
        return flank_cache[name]
    gf = m["genome_fasta"]
    if gf not in genomes:
        genomes[gf] = pysam.FastaFile(gf)
    g = genomes[gf]
    contig = m["contig"] if m["contig"] in g.references else g.references[0]
    glen = g.get_reference_length(contig)
    s, e = int(m["start"]), int(m["end"])                  # 1-based closed; INS: start = end = the base before the insertion
    left_end, right_start = (s, s + 1) if m["type"] == "INS" else (s - 1, e + 1)      # last base of the left flank, first of the right
    seq = seqs.fetch(name)
    L = len(seq)
    al = mappy.Aligner(seq=seq, preset="asm20")
    best = (0, "")
    # left flank: its END touches the breakpoint; a rotation copy = the flank's last bases match the record's LAST bases
    lf = g.fetch(contig, max(0, left_end - a.flank), left_end)
    for h in al.map(lf):
        if h.strand == 1 and h.q_en >= len(lf) - 30 and h.r_en >= L - 30 and h.blen >= 500 and h.blen > best[0]:
            best = (h.blen, "left")
    rf = g.fetch(contig, right_start - 1, min(glen, right_start - 1 + a.flank))
    for h in al.map(rf):
        if h.strand == 1 and h.q_st <= 30 and h.r_st <= 30 and h.blen >= 500 and h.blen > best[0]:
            best = (h.blen, "right")
    flank_cache[name] = best
    return best


gmeta = {}
if a.targets == "genomes":
    for g in csv.DictReader(open(f"{a.release}/genomes.tsv"), delimiter="\t"):
        gmeta[g["genome_id"]] = g
    cluster = {}
    for r in csv.DictReader(open(a.records), delimiter="\t"):
        cluster[(r["record_uid"], r["side"])] = r["cluster"]
    side = lambda name: name.rsplit("|", 1)[1] if name.endswith(("|removed", "|inserted")) else ("inserted" if meta[name]["type"] == "INS" else "removed")   # noqa: E731

for r in rows:
    for k in ("q", "t") if a.targets == "indels" else ("q",):
        m = meta[uid(r[k])]
        bp, sd = flank_copy(r[k])
        r.update({f"{k}_flank_copy": bp, f"{k}_flank_copy_side": sd, f"{k}_genome": m["genome_id"], f"{k}_sample": m["sample"],
                  f"{k}_type": m["type"], f"{k}_pos": f"{m['start']}-{m['end']}", f"{k}_filter": m["filter"], f"{k}_host_group": m["host_group"],
                  f"{k}_taxon": ";".join(x for x in (m["tax_phylum"], m["tax_family"], m["tax_genus"], m["tax_species"]) if x),
                  f"{k}_n_integrase": m["n_integrase"], f"{k}_n_transposase": m["n_transposase"], f"{k}_sv_class": m["sv_class"],
                  f"{k}_key_genes": m["key_genes"]})
    if a.targets == "genomes":
        gid = r["t"].split("|")[0]
        g = gmeta.get(gid, {})
        r.update(t_genome=gid, t_sample=g.get("sample", ""), t_host_group=g.get("host_group", ""), t_type="genome", t_key_genes="",
                 t_taxon=";".join(x for x in (g.get("tax_phylum", ""), g.get("tax_family", ""), g.get("tax_genus", ""), g.get("tax_species", "")) if x),
                 t_flank_copy="NA", q_cluster=cluster.get((uid(r["q"]), side(r["q"])), "NA"))
        x1, x2 = [tuple(int(v) for v in r[c].split("-")) for c in ("t_piece1", "t_piece2")]
        r["t_gap"] = max(x1[0], x2[0]) - min(x1[1], x2[1]) - 1
    r["same_genome"] = int(r["q_genome"] == r["t_genome"])
    r["rotation"] = int(any(isinstance(r.get(f"{k}_flank_copy"), int) and r[f"{k}_flank_copy"] >= 0.5 * min(r["len1"], r["len2"]) for k in ("q", "t")))

# ---------------------------------------------------------------------------------------------- 5. cases
par = {}


def find(x):
    while par.setdefault(x, x) != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


comp = collections.defaultdict(list)
if a.targets == "indels":
    for r in rows:
        par[find(uid(r["q"]))] = find(uid(r["t"]))
    for r in rows:
        comp[find(uid(r["q"]))].append(r)
else:
    for r in rows:
        comp[r["q_cluster"] if r["q_cluster"] != "NA" else r["q"]].append(r)
order = sorted(comp.values(), key=lambda rs: -max(min(x["len1"], x["len2"]) for x in rs))
os.makedirs(a.out, exist_ok=True)
sfx = "" if a.targets == "indels" else "_genomes"
cols = list(rows[0]) if rows else []
with open(f"{a.out}/swapped_pairs{sfx}.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, ["case"] + cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for i, rs in enumerate(order, 1):
        for r in sorted(rs, key=lambda x: -min(x["len1"], x["len2"])):
            w.writerow(dict(r, case=i))
with open(f"{a.out}/swapped_cases{sfx}.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow("case n_pairs n_records n_genomes n_pairs_no_rotation n_pairs_other_genome taxa best_q best_t q_len t_len len1 len2 id1 id2 cov_q cov_t rotation same_genome "
               "q_type t_type q_key_genes t_key_genes".split())
    for i, rs in enumerate(order, 1):
        b = max(rs, key=lambda x: (1 - x["rotation"], 1 - x["same_genome"], min(x["len1"], x["len2"])))
        recs = {uid(x["q"]) for x in rs} | ({uid(x["t"]) for x in rs} if a.targets == "indels" else set())
        gens = {x[f"{k}_genome"] for x in rs for k in ("q", "t")}
        taxa = sorted({x[f"{k}_taxon"] for x in rs for k in ("q", "t")})
        w.writerow([i, len(rs), len(recs), len(gens), sum(1 - x["rotation"] for x in rs), sum(1 - x["same_genome"] for x in rs), " | ".join(taxa[:4]), b["q"], b["t"],
                    b["q_len"], b["t_len"], b["len1"], b["len2"], b["id1"], b["id2"], b["cov_q"], b["cov_t"], b["rotation"], b["same_genome"], b["q_type"], b["t_type"],
                    b["q_key_genes"], b["t_key_genes"]])
print(f"{len(order)} cases -> {a.out}", file=sys.stderr)
