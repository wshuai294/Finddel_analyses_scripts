#!/usr/bin/env python
"""Do the Omnitrophota LSR elements show the CPR LSR-element hallmarks? (PI question 2026-11-23)

Four CPR hallmarks, measured with one pipeline on the LSR element records of the linear round of Omnitrophota
(bench/linear_element_derep_2026-11-23_omni/ie) and, as positive control, of CPR (host_group CPR of
bench/linear_element_derep_2026-11-23/ie):
  1 at_tRNA_3prime_end   records.tsv tRNA_junction_class == 3prime_end_of_tRNA (tRNA name kept).
  2 LSR layout           definitions of stage 3 of bench/lsr_tail_all_hosts.py applied to the gene calls of context_genes.tsv
                         (class != flank; start / end are element coordinates, 1 = first element base, <= 0 = left flank).
                         LSR gene = the LSR protein whose 3' end is nearest to the element end it reads toward;
                         dist_cds_end_to_boundary_nt = 3' end of the CDS minus the last element base on that side, in the reading
                         direction (> 0 = the CDS runs past the element end); stop_inside_element = dist <= 0;
                         lsr_reads_outward = the 3' end is nearer to the boundary it reads toward than to the other element end;
                         open_3prime = the CDS 3' end lies within 2 nt of the context end (the gene runs off the context, the stop
                         is not seen; such a gene has dist > 0 and is counted as "no stop inside" but reported separately);
                         trna_at_boundary = aragorn (-t -gcbact -w) call within 25 nt of the boundary (0 = overlaps the last
                         element base), nearest one; tRNA_antisense = its strand differs from the LSR.
  3 two-unit inverted repeat  the arm rule of bench/lsr_inverted_junction_noncpr.py unchanged (called once per lineage with
                         --elements --sides --out; the elements table lists EVERY record of the lineage, mobility_gene = LSR for an
                         LSR element record, else class_in_element, so the non-LSR records are the comparator and the script also
                         shuffles the LSR elements). Columns call, clean_both, two_block, arm lengths, gap, ends_in_one_direct_repeat.
  4 LOOT RNA             cmsearch --cut_ga with Rfam RF03000 on the contexts of the LSR records: hit inside the element / only in a
                         flank / none, score, element coordinates, strand.
LSR protein: classify_protein(sorted Pfam names from mob.domtbl, aa_len)[0] == "LSR" (bench/cpr_elements/pattern_common.py), gene
class != flank, exactly as bench/omni_lsr_vs_cpr.py. LSR element record = a record with >= 1 such protein. Guard: the Omnitrophota
set must equal the 44 records of omni_lsr_vs_cpr_2026-11-23/omni_lsr_recs.txt. CPR_type (Omnitrophota): any LSR protein of the record
with CPR_identity >= 0.7 in omni_lsr_vs_cpr_2026-11-23/hits.tsv.
Counting: per record, and per non-redundant element (one vote per `cluster`; an element has a feature when any of its LSR records has
it). Fisher exact two-sided P (scipy when present, else the same fisher() as lsr_inverted_junction_noncpr.py), Omnitrophota vs CPR and
Omnitrophota CPR-type vs own-lineage. All coordinates 1-based closed.
Outputs (<out dir>): per_record.tsv, summary.tsv, ir_summary.tsv (comparator and shuffle counts of the IR scan per lineage),
ir_<lineage>/ (the IR script's output), work/ (contexts, aragorn, cmsearch raw).
usage: /home/shuaiw/miniconda3/envs/finddel/bin/python bench/omni_lsr_element_features.py <out dir> [threads]
"""
import collections
import csv
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + "/cpr_elements")
from pattern_common import classify_protein  # noqa: E402

F = "/groups/banfield/projects/multienv/findel"
IE = {"Omnitrophota": f"{F}/bench/linear_element_derep_2026-11-23_omni/ie", "CPR": f"{F}/bench/linear_element_derep_2026-11-23/ie"}
HITS = f"{F}/bench/omni_lsr_vs_cpr_2026-11-23/hits.tsv"
GUARD = f"{F}/bench/omni_lsr_vs_cpr_2026-11-23/omni_lsr_recs.txt"
BAKTA = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
RF03000 = f"{F}/cpr_elements/2026-11-09/pattern/RF03000.cm"
BLASTN_DIR = "/shared/software/bin"
OUT = sys.argv[1]
THREADS = min(12, int(sys.argv[2])) if len(sys.argv) > 2 else 8
WORK = OUT + "/work"
os.makedirs(WORK, exist_ok=True)
TRNA_WIN = 25


def read_tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def write_tsv(p, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(p, "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_fasta(p, want=None):
    out, n = {}, None
    for line in open(p):
        if line[0] == ">":
            n = line[1:].split()[0]
            n = n if want is None or n in want else None
            if n:
                out[n] = []
        elif n:
            out[n].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def fisher(a, b, c, d):
    try:
        from scipy.stats import fisher_exact
        return fisher_exact([[a, b], [c, d]])[1]
    except ImportError:
        pass

    def lc(n, k):
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    n = a + b + c + d
    r1, c1 = a + b, a + c
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    p0 = math.exp(lc(r1, a) + lc(n - r1, c1 - a) - lc(n, c1))
    tot = 0.0
    for x in range(lo, hi + 1):
        p = math.exp(lc(r1, x) + lc(n - r1, c1 - x) - lc(n, c1))
        if p <= p0 * (1 + 1e-9):
            tot += p
    return min(1.0, tot)


# ------------------------------------------------------------------------------------------ LSR records and genes
PFX = {"Omnitrophota": "OM_", "CPR": "CP_"}
recs, meta, lsr_genes = {}, {}, collections.defaultdict(list)
for lin, d in IE.items():
    pf = collections.defaultdict(set)
    for line in open(f"{d}/mob.domtbl"):
        if line[0] != "#":
            f = line.split()
            pf[f[0]].add(f[3])
    rr = read_tsv(f"{d}/records.tsv")
    if lin == "CPR":
        rr = [r for r in rr if r["host_group"] == "CPR"]
    # R-numbers are per folder and clash between the lineages: every internal key is PFX + rec
    for r in rr:
        r["lineage"] = lin
        r["rec0"] = r["rec"]
        r["rec"] = PFX[lin] + r["rec"]
        recs[r["rec"]] = r
    for m in read_tsv(f"{d}/context_meta.tsv"):
        if PFX[lin] + m["rec"] in recs:
            meta[PFX[lin] + m["rec"]] = {k: (int(v) if k in ("left_flank", "right_flank", "element_len") else v) for k, v in m.items()}
    for g in read_tsv(f"{d}/context_genes.tsv"):
        k = PFX[lin] + g["rec"]
        if k in recs and g["class"] != "flank" and classify_protein(sorted(pf.get(g["protein"], ())), int(g["aa_len"]))[0] == "LSR":
            lsr_genes[k].append(g)
omni_lsr = {x["rec0"] for r, x in recs.items() if x["lineage"] == "Omnitrophota" and r in lsr_genes}
guard = {l.strip() for l in open(GUARD) if l.strip()}
assert omni_lsr == guard, ("Omnitrophota LSR set differs from the guard file", sorted(omni_lsr ^ guard))
lsr_recs = sorted(lsr_genes)
print("LSR element records", collections.Counter(recs[r]["lineage"] for r in lsr_recs), flush=True)
assert len(lsr_recs) == len(set(lsr_recs))

# ------------------------------------------------------------------------------------------ contexts of the LSR records
ctx = {}
for lin, d in IE.items():
    want = {r for r in lsr_recs if recs[r]["lineage"] == lin}
    ctx.update({PFX[lin] + k: v for k, v in read_fasta(f"{d}/context.fna", {r[3:] for r in want}).items()})
with open(WORK + "/ctx.fna", "w") as fh:
    for r in lsr_recs:
        fh.write(f">{r}\n{ctx[r].upper()}\n")
for r in lsr_recs:
    m = meta[r]
    assert len(ctx[r]) == m["left_flank"] + m["element_len"] + m["right_flank"], r

# ------------------------------------------------------------------------------------------ tRNA (aragorn), element coordinates
if not os.path.exists(WORK + "/aragorn.txt"):
    subprocess.run(f"{BAKTA}/aragorn -t -gcbact -w -o {WORK}/aragorn.txt {WORK}/ctx.fna", shell=True, check=True)
trna = collections.defaultdict(list)
cur = None
for ln in open(WORK + "/aragorn.txt"):
    if ln.startswith(">"):
        cur = ln[1:].split()[0]
        continue
    m = re.match(r"\s*\d+\s+(tRNA-\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", ln)
    if m and cur in meta:
        lf = meta[cur]["left_flank"]
        trna[cur].append((int(m[3]) - lf, int(m[4]) - lf, "-" if m[2] else "+", f"{m[1]}({m[5].upper()})"))

# ------------------------------------------------------------------------------------------ LOOT (cmsearch RF03000)
if not os.path.exists(WORK + "/loot.tblout"):
    subprocess.run(f"{BAKTA}/cmsearch --cut_ga --cpu {THREADS} --tblout {WORK}/loot.tblout -o /dev/null {RF03000} {WORK}/ctx.fna",
                   shell=True, check=True)
loot = collections.defaultdict(list)
for ln in open(WORK + "/loot.tblout"):
    if ln[0] == "#":
        continue
    f = ln.split()
    r = f[0]
    lf = meta[r]["left_flank"]
    a, b = int(f[7]) - lf, int(f[8]) - lf
    strand = f[9]
    lo, hi = min(a, b), max(a, b)
    loot[r].append((float(f[14]), lo, hi, strand))


# ------------------------------------------------------------------------------------------ layout
def layout(r):
    m = meta[r]
    n, lf, rf = m["element_len"], m["left_flank"], m["right_flank"]
    best = None
    for g in lsr_genes[r]:
        s, e, st = int(g["start"]), int(g["end"]), g["strand"]
        dist = (e - n) if st == "+" else (1 - s)             # 3' end minus last element base on the side it reads to
        key = abs(dist)
        if best is None or key < best[0]:
            best = (key, g, dist)
    _, g, dist = best
    s, e, st = int(g["start"]), int(g["end"]), g["strand"]
    end3 = e if st == "+" else s
    nearer_to = abs(end3 - (n if st == "+" else 1)) < abs(end3 - (1 if st == "+" else n))
    open3 = (end3 >= n + rf - 2) if st == "+" else (end3 <= 1 - lf + 2)
    b = n if st == "+" else 1                                  # last element base on the side it reads to
    tb = None
    for (a1, a2, ts, name) in trna.get(r, []):
        d = max(0, a1 - b, b - a2)
        if d <= TRNA_WIN and (tb is None or d < tb[0]):
            tb = (d, ts, name)
    return dict(lsr_gene=g["protein"], lsr_gene_start=s, lsr_gene_end=e, lsr_strand=st, lsr_aa=g["aa_len"], n_lsr_genes=len(lsr_genes[r]),
                element_len_ctx=n, boundary_base=b, lsr_reads_outward=int(nearer_to), dist_cds_end_to_boundary_nt=dist,
                stop_inside_element=int(dist <= 0), open_3prime=int(open3),
                trna_at_boundary=tb[2] if tb else "", trna_dist_nt=tb[0] if tb else "", trna_strand=tb[1] if tb else "",
                tRNA_antisense=int(tb is not None and tb[1] != st))


# ------------------------------------------------------------------------------------------ IR scan, once per lineage
ir = {}
for lin, d in IE.items():
    rows = []
    for r in read_tsv(f"{d}/records.tsv"):
        if lin == "CPR" and r["host_group"] != "CPR":
            continue
        rows.append(dict(record_uid=r["record_uid"], side=r["side"], element=r["cluster"], host_group=lin,
                         mobility_gene="LSR" if PFX[lin] + r["rec"] in lsr_genes else ("LSR_by_class_only" if r["class_in_element"] == "LSR" else r["class_in_element"])))
    csvp = f"{WORK}/elements_{lin}.csv"
    with open(csvp, "w") as fh:
        w = csv.DictWriter(fh, ["record_uid", "side", "element", "host_group", "mobility_gene"])
        w.writeheader()
        w.writerows(rows)
    od = f"{OUT}/ir_{lin}"
    if not os.path.exists(od + "/arch_elements.tsv"):
        env = dict(os.environ, PATH=BLASTN_DIR + ":" + os.environ["PATH"])
        subprocess.run([sys.executable, HERE + "/lsr_inverted_junction_noncpr.py", str(THREADS), "--elements", csvp, "--sides", d, "--out", od],
                       check=True, env=env, stdout=open(f"{WORK}/ir_{lin}.log", "w"))
    ir[lin] = {PFX[lin] + x["rec"]: x for x in read_tsv(od + "/arch_elements.tsv") if x["set"] == "LSR"}
    ir[lin + "_all"] = read_tsv(od + "/arch_elements.tsv")

# ------------------------------------------------------------------------------------------ CPR identity (Omnitrophota)
cpr_id = collections.defaultdict(float)
for h in read_tsv(HITS):
    rec = "OM_" + h["query"].split("|")[-1].rsplit("_", 1)[0]
    cpr_id[rec] = max(cpr_id[rec], float(h["CPR_identity"] or 0))

# ------------------------------------------------------------------------------------------ per record
out = []
for r in lsr_recs:
    x = recs[r]
    o = dict(rec=x["rec0"], key=r, record_uid=x["record_uid"], lineage=x["lineage"], genome_id=x["genome_id"], type=x["type"], filter=x["filter"],
             length=x["length"], cluster=x["cluster"], is_representative=x["is_representative"])
    if x["lineage"] == "Omnitrophota":
        o["max_CPR_identity"] = f"{cpr_id.get(r, 0):.3f}"
        o["CPR_type"] = int(cpr_id.get(r, 0) >= 0.7)
    else:
        o["max_CPR_identity"], o["CPR_type"] = "", ""
    o["tRNA"] = x["tRNA"]
    o["tRNA_junction_class"] = x["tRNA_junction_class"]
    o["at_tRNA_3prime_end"] = int(x["tRNA_junction_class"] == "3prime_end_of_tRNA")
    o.update(layout(r))
    o["no_stop_inside"] = int(o["lsr_reads_outward"] and o["dist_cds_end_to_boundary_nt"] > 0)
    o["antisense_tRNA_at_boundary"] = int(o["lsr_reads_outward"] and o["tRNA_antisense"] and o["trna_at_boundary"] != "")
    a = ir[x["lineage"]][r]
    for k in ("call", "clean_both", "two_block", "s_arm_len", "s_arm_pid", "e_arm_len", "e_arm_pid", "gap", "site", "ends_in_one_direct_repeat"):
        o["ir_" + k] = a[k]
    o["two_unit_IR"] = int(a["two_block"] == "1" or a["two_block"] == 1)
    o["any_arm"] = int(a["call"] != "none")
    n = meta[r]["element_len"]
    hs = loot.get(r, [])
    ins = [h for h in hs if h[2] >= 1 and h[1] <= n]
    if ins:
        h = max(ins, key=lambda h: h[0])
        o.update(loot="inside_element", loot_score=h[0], loot_start=h[1], loot_end=h[2], loot_strand=h[3])
    elif hs:
        h = max(hs, key=lambda h: h[0])
        o.update(loot="flank_only", loot_score=h[0], loot_start=h[1], loot_end=h[2], loot_strand=h[3])
    else:
        o.update(loot="none", loot_score="", loot_start="", loot_end="", loot_strand="")
    o["loot_inside"] = int(o["loot"] == "inside_element")
    out.append(o)
write_tsv(OUT + "/per_record.tsv", out)

# ------------------------------------------------------------------------------------------ summary
FEATS = [("at_tRNA_3prime_end", "element at 3' end of a tRNA"), ("lsr_reads_outward", "LSR reads outward"),
         ("no_stop_inside", "outward, CDS runs past element end (no stop inside)"), ("open_3prime", "  of which gene open at 3' end (off context)"),
         ("antisense_tRNA_at_boundary", "outward + tRNA within 25 nt of that end, antisense"),
         ("any_arm", "any IR arm"), ("two_unit_IR", "two-unit IR (clean both arms, two_block)"), ("loot_inside", "LOOT (RF03000) inside element")]
SETS = {"Omnitrophota": lambda o: o["lineage"] == "Omnitrophota", "CPR": lambda o: o["lineage"] == "CPR",
        "Omni_CPRtype": lambda o: o["lineage"] == "Omnitrophota" and o["CPR_type"] == 1,
        "Omni_own": lambda o: o["lineage"] == "Omnitrophota" and o["CPR_type"] == 0}


def units(rows, unit):
    if unit == "record":
        return [{k: int(r[k]) for k, _ in FEATS} for r in rows]
    g = collections.defaultdict(list)
    for r in rows:
        g[r["cluster"] or r["rec"]].append(r)
    return [{k: int(any(int(x[k]) for x in v)) for k, _ in FEATS} for v in g.values()]


summ = []
for unit in ("record", "element"):
    U = {s: units([o for o in out if f(o)], unit) for s, f in SETS.items()}
    for k, desc in FEATS:
        row = dict(unit=unit, feature=k, description=desc.strip())
        c = {}
        for s in SETS:
            c[s] = (sum(u[k] for u in U[s]), len(U[s]))
            row[s] = f"{c[s][0]}/{c[s][1]}"
            row[s + "_pct"] = f"{100 * c[s][0] / c[s][1]:.1f}" if c[s][1] else ""
        row["fisher_p_Omni_vs_CPR"] = "%.3g" % fisher(c["Omnitrophota"][0], c["Omnitrophota"][1] - c["Omnitrophota"][0],
                                                       c["CPR"][0], c["CPR"][1] - c["CPR"][0])
        a, b = c["Omni_CPRtype"], c["Omni_own"]
        row["fisher_p_CPRtype_vs_own"] = "%.3g" % fisher(a[0], a[1] - a[0], b[0], b[1] - b[0]) if a[1] and b[1] else ""
        summ.append(row)
write_tsv(OUT + "/summary.tsv", summ)

irs = []
for lin in IE:
    A = ir[lin + "_all"]
    shuf = read_tsv(f"{OUT}/ir_{lin}/arms_raw.tsv")
    shuf = [s for s in shuf if s["name"].endswith("_shuf")]
    L = [a for a in A if a["set"] == "LSR"]
    C = [a for a in A if a["set"] == "non-LSR"]
    for name, rs, key in (("LSR", L, "call"), ("non-LSR comparator", C, "call"), ("LSR shuffled", shuf, "call")):
        irs.append(dict(lineage=lin, set=name, n=len(rs), any_arm=sum(r[key] != "none" for r in rs), both=sum(r[key] == "both" for r in rs),
                        clean_both=sum(int(r["clean_both"]) for r in rs),
                        two_block=sum(int(r["two_block"]) for r in rs) if name != "LSR shuffled" else sum(int(r["two_block"]) for r in rs)))
write_tsv(OUT + "/ir_summary.tsv", irs)
print(open(OUT + "/summary.tsv").read())
print(open(OUT + "/ir_summary.tsv").read())
