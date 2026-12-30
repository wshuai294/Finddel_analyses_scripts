#!/usr/bin/env python
"""Source data of the figure "CPR LSR elements that end in the tRNA-like arm" (bench/plot_arm_lsr_elements.py).

The arm is the motif of an outside hypothesis (2026-12-18): GTTC[CT]AA[ACT].TCG, a tRNA T-loop-like sequence said to end
small recombinase-free "units" that stack behind tRNA genes of Patescibacteriota. Here: the CPR InDel records of the
release whose element carries a large serine recombinase (LSR) AND ends in that arm.

Selection (no hand list): host_group CPR, representative of its cluster, class_in_element LSR (records.tsv of the context
folder), and an arm inside the element that reads towards an element end and stops at most MAX_END nt before it. That end is
the FAR end; the record is turned so that the other end (the tRNA side) is on the left.

Per record: tRNA genes of the turned window (ARAGORN), genes (context_genes.tsv) with their Pfam 36 domains (hmmsearch, E
1e-5, the proteins of context_proteins.faa), arms on both strands, the two junction sequences, the terminal repeat (bases
that end / start alike at the two junctions) and the distance of GTTC from each junction.

Stacked sites (panel c): a record is "stacked" when, past its far end, the next LSR gene starts within 200 bp or another arm
of the same strand follows in the drawn flank. Records of one genome and tRNA are one site. For each site the allele WITHOUT
the element (the two flanks joined; for an insertion this is the assembled genome) gets its own genes (pyrodigal meta, as
bench/release_ie_context.py), Pfam domains, tRNA genes and arms.

Writes <out>/arm_lsr_elements_source_data_records.csv, _features.csv (the alleles WITH the element) and _alleles.csv (the
alleles without it, stacked sites only).
usage (env finddel, it has pyrodigal): python bench/arm_lsr_elements_data.py [--out DIR] [--work DIR] [--reuse]
"""
import argparse
import csv
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpr_gene_map_common as GM  # noqa: E402
import cpr_names  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REL = "/groups/banfield/projects/multienv/findel/release"
CTX = f"{REL}/indel_mobility_gene_2026-12-13_sides"
TABLE = f"{REL}/complete_indels_2026-12-13/complete_indels_ge500bp.tsv"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
HMMSEARCH = "/shared/software/bin/hmmsearch"
ARAGORN = "/home/shuaiw/miniconda3/envs/bakta_env/bin/aragorn"
ARM = "GTTC[CT]AA[ACT].TCG"                 # the pattern of the hypothesis' test on newer genomes
MAX_END = 60                                # an arm "ends the element" when it stops at most this far before the end
VIEW = 2000                                 # flank kept / searched for tRNA genes on each side, bp
EW = 4000                                   # flank of the allele without the element given to the gene caller, bp
SEQ_BEFORE, SEQ_AFTER = 31, 6               # junction sequence window of panel b

# gene classes of the maps = the classes (names, colours) of the other CPR gene maps, bench/cpr_gene_map_common.py. Those maps
# read the class from the structure-aided annotation of their elements; these records have none, so the class comes from the
# Pfam domain names below (first match wins, in the order of GM.PRIO after the LSR). A gene with other domains is GM.OTHER,
# one without a domain GM.HYP; a flanking gene is GM.HOST unless it is an LSR (the LSR of a neighbouring element).
CLASSES = [
    (GM.LSR[0], {"Resolvase", "Recombinase", "Zn_ribbon_recom"}),
    ("conjugation", {"T4SS_pilin", "TraC_F_IV", "P-loop_TraG", "TraG-D_C", "DUF87", "Replic_Relax", "PrgI"}),
    ("defense / restriction-modification", {"Methylase_S", "HSDR_N_2", "N6_Mtase", "N6_N4_Mtase", "MethyltransfD12",
                                            "Type_ISP_C", "Cons_hypoth95"}),
    ("other recombinase / transposase / IS", {"DDE_Tnp_1", "rve_3", "Phage_integrase"}),
    ("replication / repair / nucleic-acid enzyme", {"Phage_CRI", "Prim-Pol", "PriCT_1", "ResIII", "Helicase_C", "AAA_11",
                                                    "AAA_12", "zf-C4_Topoisom", "RVT_1"}),
    ("regulation", {"HTH_17", "HTH_3", "HTH_32"}),
]
assert all(nm == GM.LSR[0] or nm in GM.CCOL for nm, _ in CLASSES)
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s[::-1].translate(COMP)


def tsv(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def arms(seq):
    """[(0-based start, strand)] of every arm in seq, both strands"""
    out = [(m.start(), "+") for m in re.finditer(f"(?={ARM})", seq)]
    out += [(len(seq) - m.start() - 12, "-") for m in re.finditer(f"(?={ARM})", rc(seq))]
    return sorted(out)


def common_suffix(a, b, cap=15):
    k = 0
    while k < cap and k < len(a) and k < len(b) and a[-1 - k] == b[-1 - k]:
        k += 1
    return k


def common_prefix(a, b, cap=15):
    k = 0
    while k < cap and k < len(a) and k < len(b) and a[k] == b[k]:
        k += 1
    return k


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=f"{HERE}/figures/arm_lsr_elements")
    ap.add_argument("--work", default="/groups/banfield/projects/multienv/findel/cpr_unit_motif_check/2026-12-18/fig_work")
    ap.add_argument("--reuse", action="store_true", help="keep the ARAGORN / hmmsearch outputs of --work")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    os.makedirs(a.work, exist_ok=True)

    cand = {r["rec"]: r for r in tsv(f"{CTX}/records.tsv")
            if r["host_group"] == "CPR" and r["is_representative"] == "1" and r["class_in_element"] == "LSR"}
    meta = {r["rec"]: r for r in tsv(f"{CTX}/context_meta.tsv") if r["rec"] in cand}
    seq, name = {}, None
    for line in open(f"{CTX}/context.fna"):
        if line[0] == ">":
            name = line[1:].strip()
        elif name in cand:
            seq[name] = seq.get(name, "") + line.strip().upper()

    # 1. the records whose element ends in an arm; turned so that the far end is on the right
    sel = {}
    for rec in cand:
        s, lf, L = seq[rec], int(meta[rec]["left_flank"]), int(meta[rec]["element_len"])
        a0, b0 = lf, lf + L
        right = [b0 - (p + 12) for p, st in arms(s) if st == "+" and p >= a0 and 0 <= b0 - (p + 12) <= MAX_END]
        left = [p - a0 for p, st in arms(s) if st == "-" and p + 12 <= b0 and 0 <= p - a0 <= MAX_END]
        if not right and not left:
            continue
        assert not (right and left), f"{rec}: an arm at both ends"
        o = s if right else rc(s)
        st0 = a0 if right else len(s) - b0          # 0-based start of the element in the turned sequence
        sel[rec] = dict(o=o, a=st0, L=L, fwd=bool(right))
    print(f"{len(cand)} CPR LSR representatives, {len(sel)} end in an arm")

    # 2. tRNA genes of the turned windows
    win_fa, tr_out = f"{a.work}/windows.fna", f"{a.work}/windows.aragorn.txt"
    with open(win_fa, "w") as f:
        for rec, x in sel.items():
            x["w0"] = max(0, x["a"] - VIEW)
            f.write(f">{rec}\n{x['o'][x['w0']:x['a'] + x['L'] + VIEW]}\n")
    if not (a.reuse and os.path.exists(tr_out)):
        subprocess.run([ARAGORN, "-t", "-m", "-gcbact", "-l", "-w", "-o", tr_out, win_fa], check=True)
    trna, cur = {r: [] for r in sel}, None
    for line in open(tr_out):
        if line[0] == ">":
            cur = line[1:].split()[0]
            continue
        m = re.match(r"\d+\s+(tRNA-\S+|tmRNA)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", line)
        if m:
            x = sel[cur]
            off = x["w0"] - x["a"]                 # window position 1 -> element coordinate
            trna[cur].append((int(m.group(3)) + off, int(m.group(4)) + off, "-" if m.group(2) else "+",
                              f"{m.group(1)}({m.group(5).upper().replace('U', 'T')})"))

    # 3. genes and their Pfam domains
    genes = {r: [] for r in sel}
    for g in tsv(f"{CTX}/context_genes.tsv"):
        if g["rec"] in sel:
            genes[g["rec"]].append(g)
    prot_fa, dom_out = f"{a.work}/proteins.faa", f"{a.work}/proteins.pfam.domtbl"
    keep, n = False, 0
    with open(prot_fa, "w") as f:
        for line in open(f"{CTX}/context_proteins.faa"):
            if line[0] == ">":
                keep = line[1:].split()[0].rsplit("_", 1)[0] in sel
                n += keep
            if keep:
                f.write(line.replace("*", ""))
    if not (a.reuse and os.path.exists(dom_out)):
        subprocess.run([HMMSEARCH, "--cpu", "12", "-E", "1e-5", "--domE", "1e-5", "--domtblout", dom_out, PFAM, prot_fa],
                       check=True, stdout=subprocess.DEVNULL)
    dom = {}
    for line in open(dom_out):
        if line[0] != "#":
            f = line.split()
            dom.setdefault(f[0], []).append((float(f[12]), f[3], int(f[17]), int(f[18])))

    def architecture(p):
        used, out = [], []
        for e, nm, x, y in sorted(dom.get(p, [])):          # best domain first, overlapping weaker ones dropped
            if any(min(y, v) - max(x, u) > 0.5 * (y - x) for u, v in used):
                continue
            used.append((x, y))
            out.append((x, nm))
        return [nm for _, nm in sorted(out)]

    rel = {r["record_uid"]: r for r in tsv(TABLE) if r["host_group"] == "CPR"}

    # 4. tables, in the order genome, then position
    order = sorted(sel, key=lambda r: (cand[r]["genome_id"], int(rel[cand[r]["record_uid"]]["start"]), cand[r]["record_uid"]))
    rows, feats = [], []
    for i, rec in enumerate(order, 1):
        x, c = sel[rec], cand[rec]
        o, st0, L = x["o"], x["a"], x["L"]
        t = rel[c["record_uid"]]
        near = [q for q in trna[rec] if q[2] == "+" and abs(q[1]) <= 30]      # a tRNA whose 3' end is at the junction
        assert len(near) == 1, f"{rec}: tRNA at the junction {near}"
        for s0, e0, sd, nm in trna[rec]:
            feats.append(dict(n=i, rec=rec, kind="tRNA", start=s0, end=e0, strand=sd, aa_len="", where="flank" if e0 < 1 or s0 > L
                              else "inside", pfam="", gene_class="tRNA", label=nm, drawn=1))
        arm_end = None
        for p, sd in arms(o):
            s0 = p - st0 + 1
            if not (-VIEW <= s0 <= L + VIEW):
                continue
            inside = s0 >= 1 and s0 + 11 <= L
            feats.append(dict(n=i, rec=rec, kind="arm", start=s0, end=s0 + 11, strand=sd, aa_len="",
                              where="inside" if inside else "flank", pfam="", gene_class="arm", label=o[p:p + 12],
                              drawn=int(sd == "+")))             # an arm of the other strand does not read towards the far end
            if inside and sd == "+" and L - (s0 + 11) <= MAX_END:
                arm_end = s0
        for g in genes[rec]:
            s0, e0, sd = int(g["start"]), int(g["end"]), g["strand"]
            if not x["fwd"]:
                s0, e0, sd = L + 1 - e0, L + 1 - s0, "-" if sd == "+" else "+"
            if e0 < -VIEW or s0 > L + VIEW:
                continue
            arch = architecture(g["protein"])
            where = "inside" if s0 >= 1 and e0 <= L else ("flank" if e0 < 1 or s0 > L else "crosses a junction")
            cls = next((nm for nm, ds in CLASSES if ds & set(arch)), None)
            if where == "flank":
                cls = cls if cls == GM.LSR[0] else GM.HOST[0]
            elif cls is None:
                cls = GM.OTHER[0] if arch else GM.HYP[0]
            feats.append(dict(n=i, rec=rec, kind="gene", start=s0, end=e0, strand=sd, aa_len=g["aa_len"], where=where,
                              pfam=" + ".join(arch), gene_class=cls, label=g["protein"], drawn=1))
        tside, far = o[st0 - SEQ_BEFORE:st0 + SEQ_AFTER], o[st0 + L - SEQ_BEFORE:st0 + L + SEQ_AFTER]
        ksuf, kpre = common_suffix(o[:st0], o[:st0 + L]), common_prefix(o[st0:], o[st0 + L:])
        g_t = max(m.start() for m in re.finditer("(?=GTTC)", o[st0 - 40:st0 - 10])) - 40      # the T-loop GTTC of the tRNA
        lsr = [f for f in feats if f["n"] == i and f["gene_class"] == GM.LSR[0]]
        rows.append(dict(
            n=i, rec=rec, record_uid=c["record_uid"], genome_id=c["genome_id"], ggkbase_group=cpr_names.group(c["genome_id"]),
            habitat=c["habitat"], type=c["type"], element_bp=L, af=t["af"], filter=t["filter"], support=t["support"],
            tRNA=near[0][3], tRNA_3prime_end_offset=near[0][1], repeat_before_junction=ksuf, repeat_after_junction=kpre,
            GTTC_to_junction_tRNA=-g_t, GTTC_to_far_end_arm=L - arm_end + 1, arm_end_to_far_end=L - (arm_end + 11),
            n_arms_same_strand_inside=sum(1 for f in feats if f["n"] == i and f["kind"] == "arm" and f["drawn"] and f["where"] == "inside"),
            n_arms_same_strand_flank=sum(1 for f in feats if f["n"] == i and f["kind"] == "arm" and f["drawn"] and f["where"] == "flank"),
            n_genes_inside=sum(1 for f in feats if f["n"] == i and f["kind"] == "gene" and f["where"] == "inside"),
            n_LSR_genes_in_view=len(lsr), tRNA_side_seq=tside, far_end_seq=far, seq_before=SEQ_BEFORE, seq_after=SEQ_AFTER))
    # 5. stacked sites and their allele without the element
    import pyrodigal
    gf = pyrodigal.GeneFinder(meta=True)
    sites = {}
    for r in rows:
        L, fl = r["element_bp"], [f for f in feats if f["n"] == r["n"]]
        next_lsr = any(f["kind"] == "gene" and f["gene_class"] == GM.LSR[0] and f["start"] <= L + 200 and f["end"] > L + 300 for f in fl)
        next_arm = any(f["kind"] == "arm" and f["drawn"] and f["start"] > L for f in fl)
        r["stacked_site"] = ""
        if next_lsr or next_arm:
            sites.setdefault((r["genome_id"], r["tRNA"]), []).append(r)
    alle, eprot, eseq = [], {}, {}
    for k, (key, rs) in enumerate(sorted(sites.items(), key=lambda v: v[1][0]["n"]), 1):
        sid = f"S{k}"
        for r in rs:
            r["stacked_site"] = sid
        x = sel[rs[0]["rec"]]
        e = x["o"][x["a"] - EW:x["a"]] + x["o"][x["a"] + x["L"]:x["a"] + x["L"] + EW]      # coordinate 1 = e[EW]
        eseq[sid] = e
        base = dict(site=sid, records=";".join(str(r["n"]) for r in rs), allele="without the element")
        for j, g in enumerate(gf.find_genes(e.encode()), 1):
            s0, e0 = g.begin - EW, g.end - EW
            if e0 < -VIEW or s0 > VIEW:
                continue
            eprot[f"{sid}_{j:03d}"] = (s0, e0, "+" if g.strand == 1 else "-", g.translate().rstrip("*"), base)
        for p, sd in arms(e):
            s0 = p - EW + 1
            if -VIEW <= s0 <= VIEW:
                alle.append(dict(base, kind="arm", start=s0, end=s0 + 11, strand=sd, aa_len="", pfam="", gene_class="arm",
                                 label=e[p:p + 12], drawn=int(sd == "+")))
    ep_fa, ep_dom, ew_fa, ew_tr = (f"{a.work}/empty_proteins.faa", f"{a.work}/empty_proteins.pfam.domtbl",
                                   f"{a.work}/empty_windows.fna", f"{a.work}/empty_windows.aragorn.txt")
    with open(ep_fa, "w") as f:
        for pid, v in eprot.items():
            f.write(f">{pid}\n{v[3]}\n")
    with open(ew_fa, "w") as f:
        for sid, e in eseq.items():
            f.write(f">{sid}\n{e[EW - VIEW:EW + VIEW]}\n")
    if not (a.reuse and os.path.exists(ep_dom) and os.path.exists(ew_tr)):
        subprocess.run([HMMSEARCH, "--cpu", "12", "-E", "1e-5", "--domE", "1e-5", "--domtblout", ep_dom, PFAM, ep_fa],
                       check=True, stdout=subprocess.DEVNULL)
        subprocess.run([ARAGORN, "-t", "-m", "-gcbact", "-l", "-w", "-o", ew_tr, ew_fa], check=True)
    for line in open(ep_dom):
        if line[0] != "#":
            f = line.split()
            dom.setdefault(f[0], []).append((float(f[12]), f[3], int(f[17]), int(f[18])))
    for pid, (s0, e0, sd, aa, base) in eprot.items():
        arch = architecture(pid)
        cls = GM.LSR[0] if CLASSES[0][1] & set(arch) else GM.HOST[0]      # every gene of this allele is a flanking gene
        alle.append(dict(base, kind="gene", start=s0, end=e0, strand=sd, aa_len=len(aa), pfam=" + ".join(arch), gene_class=cls,
                         label=pid, drawn=1))
    cur = None
    for line in open(ew_tr):
        if line[0] == ">":
            cur = line[1:].split()[0]
            continue
        m = re.match(r"\d+\s+(tRNA-\S+|tmRNA)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", line)
        if m:
            base = next(v[4] for pid, v in eprot.items() if pid.startswith(cur + "_"))
            alle.append(dict(base, kind="tRNA", start=int(m.group(3)) - VIEW, end=int(m.group(4)) - VIEW,
                             strand="-" if m.group(2) else "+", aa_len="", pfam="", gene_class="tRNA",
                             label=f"{m.group(1)}({m.group(5).upper().replace('U', 'T')})", drawn=1))
    alle.sort(key=lambda v: (v["site"], v["start"]))
    print("stacked sites:", {s: [r["n"] for r in rs] for (s, rs) in ((rs[0]["stacked_site"], rs) for rs in sites.values())})
    for nm, table in (("records", rows), ("features", feats), ("alleles", alle)):
        path = f"{a.out}/arm_lsr_elements_source_data_{nm}.csv"
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(table[0]))
            w.writeheader()
            w.writerows(table)
        print(path, len(table))
    for r in rows:
        print(r["n"], r["record_uid"], r["ggkbase_group"], r["type"], r["element_bp"], "AF", r["af"], r["tRNA"],
              "GTTC tRNA / arm:", r["GTTC_to_junction_tRNA"], "/", r["GTTC_to_far_end_arm"],
              "repeat", r["repeat_before_junction"], "+", r["repeat_after_junction"])


if __name__ == "__main__":
    main()
