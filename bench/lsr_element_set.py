#!/usr/bin/env python
"""The shared input of the "RNAs beyond Rfam LOOT / repeat scars" analyses of the CPR LSR elements (2026-11-16).

One element set for the LSR analyses (the inverted repeat scans, the IR tree, LOOT; first written for lsr_loot_sensitivity.py,
lsr_other_rna.py and lsr_scars.py, which are in backup/lsr_exploratory_scripts_2026-12-28 of the data root since 2026-12-28): the kept
events (bench/element_filter.py) of the CPR LSR elements, their contexts, genes, LSR genes, known
RF03000 (LOOT) hits at the Rfam gathering threshold, and the nulls.

Coordinates: every position is 1-based closed. `ctx_*` columns are positions in the context sequence
(left flank + element + right flank, elements_ctx.fna); the element is ctx[el_ctx_start .. el_ctx_end].
context_genes.tsv of the release uses element coordinates (1 = first element base, flank positions <= 0); they are
converted here once (ctx = element coordinate + left_flank).

Writes into OUT/input:
  elements.tsv           one row per record (element = its element; element_rep = 1 marks the chosen record of the element)
  elements_ctx.fna       context sequences of these records (id = rec)
  elements_only.fna      the element alone (id = rec)
  elements_genes.tsv     pyrodigal genes of the contexts in ctx coordinates, is_lsr flag
  lsr_genes.tsv          the LSR genes (ctx coordinates, strand, aa length, upstream intergenic interval)
  loot_ga.tbl / loot_ga.tsv   cmsearch --cut_ga of the stock RF03000 on elements_ctx.fna
  cpr_genomes.tsv        the CPR genomes of the release (genome_id, contig, length, fasta)
  noncpr_genomes.tsv     a fixed random sample of non-CPR, non-virus genomes (false-positive null of the LOOT search)
  controls/controls.tsv + controls.fna   per element (on its chosen record) NCTRL windows of the same genome, as long as the
                         context, that touch no InDel record (kept or excluded) of that genome (+- PAD)
  README.txt             counts

usage (env finddel): python bench/lsr_element_set.py <sides dir> <release dir> <lsr_events.tsv> <RF03000.cm> <out dir>
                     <fig3_elements.csv> <panel_b_events.csv>
fig3_elements.csv (bench/fig3_cpr_data.py --min-genes 3) names the CPR LSR elements and the chosen record of each;
panel_b_events.csv (bench/indel_landscape_data.py) gives their kept events (>= element_filter.MIN_GENES genes).
lsr_events.tsv = that of bench/fig3_lsr_tree.py (one LSR gene per event, looked up by record_uid and side).
"""
import csv
import os
import random
import subprocess
import sys
from collections import defaultdict

import pysam

import element_filter

SIDES, REL, LSR_EVENTS, CM, OUT, ELEMENTS, EVENTS = sys.argv[1:8]
CMSEARCH = os.environ.get("CMSEARCH", "/home/shuaiw/miniconda3/envs/bakta_env/bin/cmsearch")
NCTRL, PAD, NNULL, SEED = 5, 5000, 200, 20261116
INP = f"{OUT}/input"
os.makedirs(f"{INP}/controls", exist_ok=True)


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def write(path, rows, hdr):
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, hdr, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fasta(path, want=None):
    out, name = {}, None
    for line in open(path):
        if line[0] == ">":
            name = line[1:].split()[0]
            name = name if want is None or name in want else None
            if name:
                out[name] = []
        elif name:
            out[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


def wrap(fh, name, seq):
    fh.write(f">{name}\n")
    for i in range(0, len(seq), 80):
        fh.write(seq[i:i + 80] + "\n")


# ---- the element set
chosen = {r["element"]: (r["record_uid"], r["side"]) for r in csv.DictReader(open(ELEMENTS))
          if r["host_group"] == "CPR" and r["mobility_gene"] == "LSR"}
ev = element_filter.kept_events(EVENTS)
ev = ev[ev.element.isin(chosen)]
assert {r.element: (r.record_uid, r.side) for r in ev[ev.element_rep == 1].itertuples()} == chosen, \
    "the element table and the events table do not have the same chosen records"
recs = element_filter.record_rows(tsv(f"{SIDES}/records.tsv"), ev.to_dict("records"))
ids = {r["rec"] for r in recs}
meta = {r["rec"]: r for r in tsv(f"{SIDES}/context_meta.tsv") if r["rec"] in ids}
rel = {r["record_uid"]: r for r in tsv(f"{REL}/complete_indels_ge500bp.tsv")}
ctx = fasta(f"{SIDES}/context.fna", ids)
assert set(ctx) == ids, "context.fna lacks records"

genes = defaultdict(list)
for g in tsv(f"{SIDES}/context_genes.tsv"):
    if g["rec"] in ids:
        genes[g["rec"]].append(g)
keys = {(r["record_uid"], r["side"]): r["rec"] for r in recs}
lsr_of = {keys[(r["record_uid"], r["side"])]: r["protein"] for r in tsv(LSR_EVENTS) if (r["record_uid"], r["side"]) in keys}
lsr_prot = set(lsr_of.values())

el_rows, gene_rows, lsr_rows = [], [], []
for r in recs:
    m, rid = meta[r["rec"]], r["rec"]
    lf, rf, el = int(m["left_flank"]), int(m["right_flank"]), int(m["element_len"])
    assert len(ctx[rid]) == lf + el + rf, rid
    x = rel[r["record_uid"]]
    row = dict(r, contig=x["contig"], genome_fasta=x["genome_fasta"], vcf_pos=x["vcf_pos"], vcf_end=x["vcf_end"],
               genome_start=x["start"], genome_end=x["end"], support=x["support"], af=x["af"],
               left_flank=lf, right_flank=rf, element_len=el, ctx_len=len(ctx[rid]), el_ctx_start=lf + 1,
               el_ctx_end=lf + el, att_core=m["att_core"], att_core_null_mean=m["null_mean"])
    gs = sorted(genes[rid], key=lambda g: int(g["start"]))
    conv = [(int(g["start"]) + lf, int(g["end"]) + lf) for g in gs]
    n_lsr = 0
    for i, g in enumerate(gs):
        s, e = conv[i]
        is_lsr = int(g["protein"] in lsr_prot)
        gene_rows.append(dict(rec=rid, protein=g["protein"], ctx_start=s, ctx_end=e, strand=g["strand"], part=g["part"],
                              place=g["class"], partial=g["partial"], aa_len=g["aa_len"], is_lsr=is_lsr))
        if not is_lsr:
            continue
        n_lsr += 1
        # the intergenic interval in front of the LSR start codon (where LOOT sits): up to the neighbouring gene
        if g["strand"] == "+":
            prev_end = max([b for a, b in conv if b < s], default=0)
            up_s, up_e = prev_end + 1, s - 1
            nb = [gs[j] for j in range(len(gs)) if conv[j][1] == prev_end]
        else:
            nxt = min([a for a, b in conv if a > e], default=len(ctx[rid]) + 1)
            up_s, up_e = e + 1, nxt - 1
            nb = [gs[j] for j in range(len(gs)) if conv[j][0] == nxt]
        lsr_rows.append(dict(rec=rid, element=r["element"], protein=g["protein"], ctx_start=s, ctx_end=e, strand=g["strand"],
                             aa_len=g["aa_len"], place=g["class"], upstream_ctx_start=up_s, upstream_ctx_end=up_e,
                             upstream_len=max(0, up_e - up_s + 1),
                             upstream_neighbour_strand=nb[0]["strand"] if nb else "",
                             divergent=int(bool(nb) and nb[0]["strand"] != g["strand"]),
                             element_rep=r["element_rep"]))
    assert rid not in lsr_of or n_lsr == 1, (rid, lsr_of[rid], "the LSR gene of lsr_events.tsv is not among the context genes")
    row["n_lsr_genes"] = n_lsr
    el_rows.append(row)

with open(f"{INP}/elements_ctx.fna", "w") as a, open(f"{INP}/elements_only.fna", "w") as b:
    for r in el_rows:
        wrap(a, r["rec"], ctx[r["rec"]])
        wrap(b, r["rec"], ctx[r["rec"]][r["el_ctx_start"] - 1:r["el_ctx_end"]])

# ---- the known LOOT: the stock model at its gathering threshold
tbl = f"{INP}/loot_ga.tbl"
subprocess.run([CMSEARCH, "-o", "/dev/null", "--tblout", tbl, "--cut_ga", "--cpu", "8", CM, f"{INP}/elements_ctx.fna"],
               check=True)
loot = defaultdict(list)
for line in open(tbl):
    if line[0] == "#":
        continue
    f = line.split()
    a, b = int(f[7]), int(f[8])
    loot[f[0]].append(dict(rec=f[0], ctx_start=min(a, b), ctx_end=max(a, b), strand=f[9], mdl_from=f[5], mdl_to=f[6],
                           trunc=f[10], bits=float(f[14]), evalue=f[15]))
loot_rows = []
for r in el_rows:
    hits = sorted(loot[r["rec"]], key=lambda h: h["ctx_start"])
    for h in hits:
        h["where"] = ("element" if h["ctx_start"] >= r["el_ctx_start"] and h["ctx_end"] <= r["el_ctx_end"] else
                      "flank" if h["ctx_end"] < r["el_ctx_start"] or h["ctx_start"] > r["el_ctx_end"] else "junction")
        h["element"], h["element_rep"] = r["element"], r["element_rep"]
        loot_rows.append(h)
    r["n_loot_ga_in_element"] = sum(h["where"] != "flank" for h in hits)
    r["n_loot_ga_in_flank"] = sum(h["where"] == "flank" for h in hits)
    r["loot_ga_ctx"] = ";".join(f"{h['ctx_start']}-{h['ctx_end']}({h['strand']},{h['bits']})" for h in hits)

EL_HDR = ["rec", "element", "record_uid", "genome_id", "contig", "habitat", "tax_class", "tax_genus", "type", "side", "filter",
          "support", "af", "genome_start", "genome_end", "vcf_pos", "vcf_end", "element_len", "left_flank",
          "right_flank", "ctx_len", "el_ctx_start", "el_ctx_end", "cluster", "element_rep", "cluster_records",
          "n_genes_in", "n_lsr_genes", "promge_subfamilies_in", "tRNA", "tRNA_junction_class",
          "junction_offset_from_tRNA_3prime_end", "k_end", "k_start", "att_core", "att_core_null_mean",
          "att_core_null_max", "n_loot_ga_in_element", "n_loot_ga_in_flank", "loot_ga_ctx", "genome_fasta"]
write(f"{INP}/elements.tsv", el_rows, EL_HDR)
write(f"{INP}/elements_genes.tsv", gene_rows, list(gene_rows[0]))
write(f"{INP}/lsr_genes.tsv", lsr_rows, list(lsr_rows[0]))
write(f"{INP}/loot_ga.tsv", loot_rows, ["rec", "element", "element_rep", "ctx_start", "ctx_end", "strand", "where", "bits",
                                        "evalue", "mdl_from", "mdl_to", "trunc"])

# ---- genomes: CPR, and the non-CPR null sample
gen = tsv(f"{REL}/genomes.tsv")
GH = ["genome_id", "host_group", "tax_phylum", "tax_class", "habitat", "contig", "genome_length", "genome_fasta"]
write(f"{INP}/cpr_genomes.tsv", [g for g in gen if g["host_group"] == "CPR"], GH)
rng = random.Random(SEED)
other = sorted((g for g in gen if g["host_group"] not in ("CPR", "virus")), key=lambda g: g["genome_id"])
write(f"{INP}/noncpr_genomes.tsv", sorted(rng.sample(other, NNULL), key=lambda g: g["genome_id"]), GH)

# ---- control windows: same genome, same length as the context, away from every InDel record of the genome
busy = defaultdict(list)                                    # genome_id -> [(contig, start, end)] of every record
for path in (f"{REL}/complete_indels_ge500bp.tsv", f"{REL}/excluded.tsv"):
    for x in tsv(path):
        busy[x["genome_id"]].append((x["contig"], int(x["start"]) - PAD, int(x["end"]) + PAD))
ctrl_rows, n_short = [], 0
with open(f"{INP}/controls/controls.fna", "w") as fh:
    for r in el_rows:
        if r["element_rep"] != 1:
            continue
        fa = pysam.FastaFile(r["genome_fasta"])
        L, taken = r["ctx_len"], list(busy[r["genome_id"]])
        contigs = [(c, n) for c, n in zip(fa.references, fa.lengths) if n >= L]
        got = 0
        for _ in range(2000):
            if got == NCTRL or not contigs:
                break
            c, n = rng.choice(contigs)
            s = rng.randint(1, n - L + 1)
            e = s + L - 1
            if any(tc == c and s <= te and e >= ts for tc, ts, te in taken):
                continue
            got += 1
            taken.append((c, s, e))                         # controls of one genome do not overlap each other
            cid = f"{r['rec']}_ctrl{got}"
            wrap(fh, cid, fa.fetch(c, s - 1, e).upper())
            ctrl_rows.append(dict(control=cid, rec=r["rec"], genome_id=r["genome_id"], contig=c, start=s, end=e,
                                  length=L))
        n_short += got < NCTRL
        fa.close()
write(f"{INP}/controls/controls.tsv", ctrl_rows, list(ctrl_rows[0]))

rep = [r for r in el_rows if r["element_rep"] == 1]
assert len(rep) == len(chosen)
lines = [
    f"sides dir   {SIDES}", f"release dir {REL}", f"model       {CM} (cmsearch --cut_ga)",
    f"elements of {ELEMENTS}, events of {EVENTS}",
    f"records (kept events of CPR LSR elements){len(el_rows)} in {len({r['genome_id'] for r in el_rows})} genomes",
    f"representative elements                  {len(rep)} in {len({r['genome_id'] for r in rep})} genomes, "
    f"{sum(r['element_len'] for r in rep)} bp of element",
    f"LSR genes in the contexts                {len(lsr_rows)} ({sum(x['element_rep'] == 1 for x in lsr_rows)} "
    f"in representatives); representatives without an LSR gene row: {sum(r['n_lsr_genes'] == 0 for r in rep)}",
    f"RF03000 hits at GA, all records          {len(loot_rows)} ({sum(h['where'] != 'flank' for h in loot_rows)} in "
    f"elements, {sum(h['where'] == 'flank' for h in loot_rows)} in flanks)",
    f"representatives with LOOT in the element {sum(r['n_loot_ga_in_element'] > 0 for r in rep)} / {len(rep)}; "
    f"in element or flank {sum(r['n_loot_ga_in_element'] + r['n_loot_ga_in_flank'] > 0 for r in rep)}",
    f"CPR genomes                              {sum(g['host_group'] == 'CPR' for g in gen)}",
    f"non-CPR null genomes (seed {SEED})    {NNULL} of {len(other)}",
    f"control windows                          {len(ctrl_rows)} ({NCTRL} per representative; {n_short} elements "
    f"with fewer)",
]
open(f"{INP}/README.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
