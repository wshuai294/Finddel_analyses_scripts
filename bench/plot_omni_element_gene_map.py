#!/usr/bin/env python
"""Gene map of one integrative element (record of the Omnitrophota / linear-contig element set), general version.

Two steps in one script:
  data step : cut the record out of the context set, Pfam 36 hmmsearch (--cut_ga) of all its proteins, aragorn for the
              tRNAs, direct-repeat core check; writes source_data/*.csv (+ cached domtbl / aragorn output / fasta).
              Skipped when the caches exist (--rebuild to redo).
  plot step : reads ONLY the source_data CSVs and draws the figure (panel a: locus to scale, one or more rows with
              the same scale; panel b: domain architecture of each giant protein >= 2,000 aa).
Coordinates: all 1-based closed, in ELEMENT coordinates (1 = first element base, <= 0 = left flank, > length = right flank).
Per-record label wording lives in LABELS below (everything else comes from the data).
Usage: /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_omni_element_gene_map.py --rec R00314 [--out DIR] [--flank 3000] [--note TEXT] [--rebuild]
"""
import argparse, collections, csv, math, os, re, subprocess, sys

D = "/groups/banfield/projects/multienv/findel/bench/linear_element_derep_2026-11-23_omni/ie"
BAKTA = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
GIANT_AA = 2000
BIG_AA = 1000
HEAD_FRAC = 450 / 34047          # arrow head length as a fraction of the drawn span

CATS = [("lsr", "Large serine recombinase", "#D55E00"),
        ("tyr", "Tyrosine recombinase", "#F0A3C4"),
        ("tnp", "Transposase", "#882255"),
        ("giant", "Giant repeat protein (>= 2,000 aa)", "#0072B2"),
        ("phage", "Phage-related", "#009E73"),
        ("secretion", "Secretion / transport", "#56B4E9"),
        ("reg", "Regulator", "#E69F00"),
        ("other", "Other annotated", "#CC79A7"),
        ("none", "No Pfam hit", "#FFFFFF"),
        ("host", "Host flank gene", "#BBBBBB")]
CATCOL = {c: col for c, _, col in CATS}
# per-record wording of the legend / domain names
CATNAME_OVER = {"R00314": {"giant": "Giant TpsA-like exoprotein"}}
DOMNAME_OVER = {"R00314": {"TPS": "TPS secretion domain"}}
CATNAME = {c: n for c, n, _ in CATS}
DOMPAL = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#56B4E9", "#E69F00", "#882255", "#44AA99", "#117733", "#999933"]

# per-record label wording (protein -> text); everything not listed gets a generic label from its Pfam hits
LABELS = {
    "R00314": {"R00314_013": "TpsA-like exoprotein, TPS + YDG x28 (4,867 aa)", "R00314_005": "AA_perm", "R00314_006": "TerL, large terminase (578 aa)",
               "R00314_008": "ParB nuclease / MTase (419 aa)",
               "R00314_014": "ShlB / POTRA transporter (569 aa)", "R00314_015": "HTH_3", "R00314_016": "Response_reg",
               "R00314_017": "RNase HII", "R00314_023": "HTH_38", "R00314_024": "PRTase"},
}


def read_rec(path, rec):
    seq, on = [], False
    for ln in open(path):
        if ln.startswith(">"):
            if on: break
            on = ln[1:].split()[0] == rec
        elif on:
            seq.append(ln.strip())
    return "".join(seq).upper()


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def category(names, aa, in_element):
    if not in_element: return "host"
    n = set(names)
    low = [x.lower() for x in names]
    if n & {"Resolvase", "Recombinase", "Zn_ribbon_recom"}: return "lsr"
    if any(x.startswith("Phage_int") for x in names): return "tyr"
    if aa >= GIANT_AA: return "giant"
    if any(k in x for x in low for k in ("shlb", "potra", "t4ss", "type_iv", "secretin", "t2ss", "t6ss", "trag", "trad",
                                         "tonb", "omp_b-brl", "bac_surface_ag", "omp85", "trwb", "relaxase", "conjug",
                                         "abc_tran", "abc2_membrane", "seca", "secy", "type_iii", "tra_", "trb", "virb", "vird")):
        return "secretion"
    if any(k in x for x in low for k in ("termin", "phage", "portal", "capsid", "tail", "baseplate", "virion", "parbc",
                                         "n6_n4", "gp", "head_", "gpu", "gpd", "gpl")) and not any(x.startswith("phage_int") for x in low):
        return "phage"
    if any(("transpos" in x) or x.startswith("dde") or x.startswith("is200") or x.startswith("is66") or x.startswith("htH_tnp".lower())
           or x.startswith("tnp") or x == "rve" or x.startswith("orfb") or x.startswith("hth_tnp") or x.startswith("hth_21") for x in low):
        return "tnp"
    if any(x.startswith("hth_") or x in ("response_reg", "gere", "sigma70_r4", "tetr_n", "marr", "lysr_substrate", "helix_turn_helix", "cro")
           for x in low):
        return "reg"
    if names: return "other"
    return "none"


def best_name(doms):
    return max(doms, key=lambda d: d["score"])["domain"]


def build(sd, rec, flank_hint, redo_tools=True):
    meta = next(r for r in tsv(f"{D}/context_meta.tsv") if r["rec"] == rec)
    lf, rf, L = int(meta["left_flank"]), int(meta["right_flank"]), int(meta["element_len"])
    k = int(meta["k_start"])
    null_mean, null_max = float(meta["null_mean"]), int(meta["null_max"])
    seq = read_rec(f"{D}/context.fna", rec)
    assert len(seq) == lf + L + rf, (len(seq), lf, L, rf)
    open(f"{sd}/{rec}_context.fna", "w").write(f">{rec}\n{seq}\n")
    prots, cur = {}, None
    for ln in open(f"{D}/context_proteins.faa"):
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            if cur.startswith(rec + "_"): prots[cur] = []
            else: cur = None
        elif cur: prots[cur].append(ln.strip())
    with open(f"{sd}/{rec}_proteins.faa", "w") as fh:
        for p, s in prots.items(): fh.write(f">{p}\n{''.join(s)}\n")
    dt = f"{sd}/{rec}_pfam.domtbl"
    if redo_tools or not os.path.exists(dt):
        subprocess.run(f"{BAKTA}/hmmsearch --cut_ga --max --cpu 8 --domtblout {dt} -o /dev/null {PFAM} {sd}/{rec}_proteins.faa",
                       shell=True, check=True)
    doms = {}
    for ln in open(dt):
        if ln[0] == "#": continue
        f = ln.split()
        doms.setdefault(f[0], []).append(dict(domain=f[3], env_from=int(f[19]), env_to=int(f[20]), score=float(f[13]),
                                              ievalue=float(f[12])))
    if redo_tools or not os.path.exists(f"{sd}/{rec}_aragorn.txt"):
        subprocess.run(f"{BAKTA}/aragorn -t -gcbact -w -o {sd}/{rec}_aragorn.txt {sd}/{rec}_context.fna", shell=True, check=True)
    trna = []
    for ln in open(f"{sd}/{rec}_aragorn.txt"):
        m = re.match(r"\s*\d+\s+(tRNA-\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", ln)
        if m: trna.append((f"{m[1]}({m[5].upper()})", "-" if m[2] else "+", int(m[3]) - lf, int(m[4]) - lf))
    # core: direct repeat check (second copy in the right flank, or at the element end)
    core_l = seq[lf:lf + k] if k else ""
    flank_r = seq[lf + L:lf + L + k] if k else ""
    elem_end = seq[lf + L - k:lf + L] if k else ""
    mode = "none"
    if k and flank_r == core_l: mode = "right_flank"
    elif k and elem_end == core_l: mode = "element_end"
    # A core is a finding only when it is LONGER than the direct repeat that unrelated flanks give. That null is
    # already in the element set (context_meta null_mean / null_max: this element's sequence against the flanks of 20
    # other records, release_ie_context.py). At k = 1 a "match" is a one-in-four coin flip, and the two alleles of
    # susan2_4080_L REP_21 duly came out "right_flank" (R00761) and "none" (R00762) at the SAME site. A core at or
    # below the null is written to features.csv with its null and is not drawn: there is no att core to show.
    above_null = k > null_max
    # empty site: last 150 bp of the left flank joined to the first 150 bp of the right flank; a tRNA that spans the joined
    # junction and is not found (same name) within 100 bp of either junction of the integrated context is split by the element
    EW = 150
    es = seq[lf - EW:lf] + seq[lf + L:lf + L + EW]
    open(f"{sd}/{rec}_empty_site.fna", "w").write(f">{rec}_empty_site\n{es}\n")
    if redo_tools or not os.path.exists(f"{sd}/{rec}_empty_aragorn.txt"):
        subprocess.run(f"{BAKTA}/aragorn -t -gcbact -w -o {sd}/{rec}_empty_aragorn.txt {sd}/{rec}_empty_site.fna", shell=True, check=True)
    halves = []
    for ln in open(f"{sd}/{rec}_empty_aragorn.txt"):
        m = re.match(r"\s*\d+\s+(tRNA-\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", ln)
        if not m: continue
        n, st, a, b = f"{m[1]}({m[5].upper()})", "-" if m[2] else "+", int(m[3]), int(m[4])
        if not (a <= EW and b >= EW + 1): continue
        near = [t for t in trna if t[0] == n and ((t[2] <= 1 + 100 and t[3] >= 1 - 100) or (t[2] <= L + 100 and t[3] >= L - 100))]
        if near: continue
        five_right = (st == "-")      # minus strand: the 5' half lies at the higher coordinate = right flank
        halves.append((n, st, a, b, ("5'" if five_right else "3'"), ("3'" if five_right else "5'")))
    with open(f"{sd}/features.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["feature", "start", "end", "strand", "note"])
        w.writerow(["element", 1, L, ".", f"left_flank={lf};right_flank={rf};k_start={k}"])
        if mode != "none" and above_null:
            w.writerow(["core_left", 1, k, "+", core_l])
            a = L + 1 if mode == "right_flank" else L - k + 1
            w.writerow(["core_right", a, a + k - 1, "+", flank_r if mode == "right_flank" else elem_end])
        for n, s, a, b in trna:
            own = bool(halves) and a >= 1 and b <= L
            w.writerow(["element_tRNA" if own else "tRNA", a, b, s, n])
        for n, st, a, b, h_r, h_l in halves:
            w.writerow(["host_tRNA_half_left", a - EW, 0, st, f"host {n}, {h_l} half"])
            w.writerow(["host_tRNA_half_right", L + 1, L + (b - EW), st, f"host {n}, {h_r} half"])
            w.writerow(["empty_site_tRNA", a, b, st, f"{n} in the empty site (left {EW} bp + right {EW} bp), junction after position {EW}"])
        w.writerow(["core_check", "", "", "", f"direct_repeat={mode};element_first{k}={core_l};element_last{k}={elem_end};"
                    f"left_flank_last{k}={seq[lf - k:lf] if k else ''};right_flank_first{k}={flank_r};"
                    f"k={k};null_mean={null_mean};null_max={null_max};above_null={int(above_null)}"
                    + ("" if above_null else ";not_drawn=core_at_or_below_the_null")])
    rows = [r for r in tsv(f"{D}/context_genes.tsv") if r["rec"] == rec]
    lab_over = LABELS.get(rec, {})
    with open(f"{sd}/genes.csv", "w", newline="") as fh, open(f"{sd}/giant_domains.csv", "w", newline="") as fd:
        w = csv.writer(fh)
        w.writerow(["protein", "elem_start", "elem_end", "strand", "aa_len", "class_in_input", "pfam_domains", "category", "label"])
        wd = csv.writer(fd)
        wd.writerow(["protein", "domain", "domain_index", "aa_env_start", "aa_env_end", "score", "ievalue"])
        for r in rows:
            p, aa = r["protein"], int(r["aa_len"])
            dl = sorted(doms.get(p, []), key=lambda d: d["env_from"])
            names = [d["domain"] for d in dl]
            ine = r["class"] == "in_element"
            cat = category(names, aa, ine)
            lab = ""
            if names:
                cnt = collections.Counter(names)
                dom = cnt.most_common(1)[0][0] if cat == "giant" else best_name(dl)
                if cat == "lsr": lab = "LSR"
                elif cat == "tyr": lab = "tyrosine recombinase"
                elif cat == "giant": lab = (f"{dom} protein" if dom.lower().endswith("repeat") else f"{dom}-repeat protein") if cnt[dom] >= 2 else f"{dom} giant protein"
                else: lab = dom
                if cat in ("lsr", "tyr", "giant", "secretion", "phage") or (ine and aa >= BIG_AA): lab += f" ({aa:,} aa)"
            elif cat == "giant":
                lab = f"giant protein ({aa:,} aa)"
            elif ine and aa >= BIG_AA:
                lab = f"no-hit protein ({aa:,} aa)"
            lab = lab_over.get(p, lab)
            w.writerow([p, r["start"], r["end"], r["strand"], aa, r["class"], ";".join(names), cat, lab])
            if cat == "giant":
                idx = collections.Counter()
                for d in dl:
                    idx[d["domain"]] += 1
                    wd.writerow([p, d["domain"], idx[d["domain"]], d["env_from"], d["env_to"], d["score"], d["ievalue"]])


def header_lines(rec, flank, note, host_split=None):
    r = next(x for x in tsv(f"{D}/records.tsv") if x["rec"] == rec)
    uid = r["record_uid"]
    rel = next(x for x in tsv(f"{D}/rel/complete_indels_ge500bp.tsv") if x["record_uid"] == uid)
    L = int(r["length"])
    l1 = f"Integrative element {rec}, {L:,} bp, {r['tax_phylum']} ({r['tax_class']}, {r['tax_genus']})"
    ljx = ""
    if r["tRNA"] and r["tRNA_junction_class"] and not r["tRNA_junction_class"].startswith("no_tRNA"):
        cls = {"3prime_end_of_tRNA": "3' end of the tRNA"}.get(r["tRNA_junction_class"], r["tRNA_junction_class"].replace("_", " "))
        off = int(r["junction_offset_from_tRNA_3prime_end"] or 0)
        ljx = f"Junction at {r['tRNA']}: {cls}" + (f" ({off} nt from the tRNA 3' end)" if off else "")
    if host_split:
        nm, own = host_split
        where = "anticodon loop of the host" if r["tRNA_junction_class"] == "anticodon_loop_region" else "host"
        ljx = f"Integrated into the {where} {nm} (host gene split)" + (f"; the element carries its own intact {nm}" if own else "")
    s, e = int(rel["start"]), int(rel["end"])
    if rel["type"] == "INS":
        l2 = f"Contig {rel['contig']}, inserted (assembled) after position {s:,}"
    else:
        l2 = f"Contig {rel['contig']}, {s + 1:,}-{e:,}"
    also = [x["record_uid"] for x in tsv(f"{D}/records.tsv") if x["cluster"] == r["cluster"] and x["rec"] != rec]
    l3 = f"Finddel record {uid}"
    if also: l3 += "; also: " + ", ".join(also[:4]) + (f" (+{len(also) - 4} more)" if len(also) > 4 else "")
    l3 += f"; {flank:,} bp of flank each side"
    out = [l1, l2] + ([ljx] if ljx else []) + [l3]
    if note: out.append(note)
    return out


def plot(out, sd, rec, flank, note, rows_opt):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Rectangle
    import numpy as np
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "pdf.fonttype": 42})
    genes = list(csv.DictReader(open(f"{sd}/genes.csv")))
    feats = list(csv.DictReader(open(f"{sd}/features.csv")))
    gdom = list(csv.DictReader(open(f"{sd}/giant_domains.csv")))
    L = int(next(f for f in feats if f["feature"] == "element")["end"])
    meta = next(f for f in feats if f["feature"] == "element")["note"]
    lfl = int(re.search(r"left_flank=(\d+)", meta)[1]); rfl = int(re.search(r"right_flank=(\d+)", meta)[1])
    core = [f for f in feats if f["feature"] in ("core_left", "core_right")]
    trna = [f for f in feats if f["feature"] in ("tRNA", "element_tRNA", "host_tRNA_half_left", "host_tRNA_half_right")]
    has_halves = any(f["feature"].startswith("host_tRNA_half") for f in feats)
    host_split = None
    if has_halves:
        hn = re.search(r"host (tRNA-\S+?), ", next(f for f in feats if f["feature"] == "host_tRNA_half_left")["note"])[1]
        host_split = (hn, any(f["feature"] == "element_tRNA" and f["note"] == hn for f in feats))
    lo, hi = -min(flank, lfl), L + min(flank, rfl)
    span = hi - lo
    nrows = rows_opt or max(1, math.ceil(span / 45000))
    rspan = span / nrows
    bounds = [(lo + i * rspan, lo + (i + 1) * rspan) for i in range(nrows)]
    head = HEAD_FRAC * rspan * nrows
    hdr = header_lines(rec, flank, note, host_split)
    giants = [g for g in genes if g["category"] == "giant"]
    for c, n_ in CATNAME_OVER.get(rec, {}).items():
        CATS[:] = [(a_, (n_ if a_ == c else b_), c_) for a_, b_, c_ in CATS]
    dname = DOMNAME_OVER.get(rec, {})
    present = [c for c, _, _ in CATS if any(g["category"] == c for g in genes if int(g["elem_end"]) >= lo and int(g["elem_start"]) <= hi)]
    if trna: present_extra = ["tRNA"]
    else: present_extra = []
    if core: present_extra.append("core")
    fig_w = 183 / 25.4
    UNIT = 5.9   # mm per y unit in panel a

    def solve_row(ax, rlo, rhi, nl_try):
        fig = ax.figure
        fig.canvas.draw(); rd = fig.canvas.get_renderer()
        inv = ax.transData.inverted()
        pad = 0.0035 * span / nrows * nrows / 1.0 * (rspan / span) * nrows / nrows
        pad = 0.0035 * rspan * (1 if nrows == 1 else 1)
        mand, opt = [], []

        def width(txt):
            t = ax.text(0, 0, txt, fontsize=6.5, ha="center", va="center")
            bb = t.get_window_extent(rd); t.remove()
            return inv.transform((bb.x1, 0))[0] - inv.transform((bb.x0, 0))[0]
        for g in genes:
            s, e = int(g["elem_start"]), int(g["elem_end"])
            cs, ce = max(s, rlo), min(e, rhi)
            if ce <= cs or not g["label"]: continue
            # a gene spanning two rows is labelled in the row holding the larger part
            best = max(range(nrows), key=lambda i: min(e, bounds[i][1]) - max(s, bounds[i][0]))
            if bounds[best] != (rlo, rhi): continue
            aa = int(g["aa_len"])
            ine = g["class_in_input"] == "in_element"
            m = g["category"] in ("lsr", "tyr", "giant", "secretion", "phage") or (ine and aa >= BIG_AA)
            (mand if m else opt).append(dict(x=(cs + ce) / 2, txt=g["label"], w=width(g["label"]), side=1, leader=True, kind="gene", cat=g["category"]))
        for t in trna:
            a, b = int(t["start"]), int(t["end"])
            if b < rlo or a > rhi: continue
            if t["feature"].startswith("host_tRNA_half"): txt = t["note"]
            elif t["feature"] == "element_tRNA": txt = f"element-borne {t['note']}, intact, {t['strand']} strand"
            else: txt = f"{t['note']}, {t['strand']} strand"
            mand.append(dict(x=(a + b) / 2, txt=txt, w=width(txt), side=-1, leader=True, kind="trna", cat="trna"))
        neg = [-1.55 - 0.55 * i for i in range(2 + int(has_halves) + (nl_try - 6))]
        fixed = []
        cl = next((c for c in core if c["feature"] == "core_left"), None)
        cr = next((c for c in core if c["feature"] == "core_right"), None)
        if cl and rlo <= 1 <= rhi:
            txt = f"7 bp core {cl['note']}" if len(cl["note"]) == 7 else f"{len(cl['note'])} bp core {cl['note']}"
            w = width(txt); fixed.append(dict(x=0, txt=txt, w=w, side=-1, leader=False, kind="fixed", fixed=(-1.55, 0.0 + 250 + w / 2)))
        if cr and rlo <= int(cr["end"]) <= rhi + 1:
            where = "direct repeat, in right flank" if int(cr["start"]) > L else "direct repeat, at element end"
            txt = f"{len(cr['note'])} bp core {cr['note']} ({where})"
            w = width(txt); fixed.append(dict(x=L, txt=txt, w=w, side=-1, leader=False, kind="fixed", fixed=(neg[1 + int(has_halves)], L + 600 - w / 2)))
        levels = [1.1 + 0.6 * i for i in range(nl_try)]

        def cands_for(it):
            w = it["w"]
            if "fixed" in it: return [it["fixed"]]
            offs = sorted(range(-int(w / 2) + int(0.0025 * rspan), int(w / 2) - int(0.0025 * rspan) + 1, max(1, int(0.0044 * rspan))), key=abs) or [0]
            lv = levels if it["side"] > 0 else neg
            if it["kind"] == "gene" and it["cat"] == "secretion" and False: pass
            c = [(v, it["x"] + d) for v in lv for d in offs]
            out_c = []
            for v, cx in c:
                if cx - w / 2 < rlo or cx + w / 2 > rhi: continue
                if v > 0 and ((cx + w / 2 > -pad * 1.3 and cx - w / 2 < pad * 1.3) or (cx + w / 2 > L - pad * 1.3 and cx - w / 2 < L + pad * 1.3)):
                    continue
                out_c.append((v, cx))
            return out_c

        def compat(a, ca, b, cb):
            (va, xa), (vb, xb) = ca, cb
            if (va > 0) != (vb > 0): return True
            a0, a1, b0, b1 = xa - a["w"] / 2, xa + a["w"] / 2, xb - b["w"] / 2, xb + b["w"] / 2
            if va == vb and not (a1 + pad < b0 or a0 - pad > b1): return False
            m = 0.0006 * rspan
            ca_lower = abs(vb) < abs(va)   # b is nearer the track than a
            if ca_lower and a["leader"] and b0 - m < a["x"] < b1 + m: return False
            if (not ca_lower) and abs(va) != abs(vb) and b["leader"] and a0 - m < b["x"] < a1 + m: return False
            return True
        for it in mand + opt: it["cands"] = cands_for(it)
        for it in fixed: it["cands"] = cands_for(it)
        import random
        optids = set(id(o) for o in opt)

        def repair(it, chosen):
            for c in it["cands"]:
                cf = [(o, cc) for o, cc in chosen if not compat(it, c, o, cc)]
                if len(cf) > 2 or any(id(o) not in optids for o, _ in cf): continue
                cfids = set(id(o) for o, _ in cf)
                base = [x for x in chosen if id(x[0]) not in cfids] + [(it, c)]
                new, ok = [], True
                for o, _ in cf:
                    for c2 in o["cands"]:
                        if all(compat(o, c2, p, pc) for p, pc in base + new):
                            new.append((o, c2)); break
                    else:
                        ok = False; break
                if ok:
                    chosen[:] = base + new; return True
            return False
        base = fixed + mand
        if os.environ.get("GM_DEBUG"): print("  items", [(it["txt"][:22], round(it["x"]), len(it["cands"])) for it in base], flush=True)
        if os.environ.get("GM_DEBUG"):
            for it in base:
                if it["kind"] != "gene": print("   cands", it["txt"][:20], round(it["w"]), sorted(set(v for v, _ in it["cands"])), [round(c) for v, c in it["cands"][:3]], flush=True)
        if any(not it["cands"] for it in base): return None
        best = None
        for trial in range(150 if len(opt) <= 20 else 40):
            rnd = random.Random(trial)
            its = [dict(it) for it in base]
            if trial:
                for it in its:
                    if "fixed" not in it:
                        lvs = sorted(set(v for v, _ in it["cands"]), key=abs)
                        it["cands"] = sorted(it["cands"], key=lambda c: (lvs.index(c[0]) if trial % 2 else 0, rnd.random()))
                rnd.shuffle(its)
            items = sorted(its, key=lambda it: (len(it["cands"]) != 1,) + ((len(it["cands"]),) if trial % 3 == 0 else (it["x"],)))
            nodes = [0]; sel = {}; depth = [0]

            def rec_(k):
                nodes[0] += 1
                if nodes[0] > 500: return False
                if k == len(items): return True
                it = items[k]
                depth[0] = max(depth[0], k)
                for c in it["cands"]:
                    if all(compat(it, c, items[m], sel[m]) for m in range(k)):
                        sel[k] = c
                        if rec_(k + 1): return True
                return False
            if not rec_(0):
                if os.environ.get("GM_DEBUG") and trial < 3: print("   trial", trial, "depth", depth[0], "stuck at", items[min(depth[0], len(items) - 1)]["txt"][:25], flush=True)
                continue
            chosen = [(items[k], sel[k]) for k in range(len(items))]
            n_unl = 0
            failed = []
            olist = sorted(opt, key=lambda t: t["x"])
            if trial: rnd.shuffle(olist)
            for it in olist:
                cl = it["cands"] if not trial else sorted(it["cands"], key=lambda c: (abs(c[0]), rnd.random()))
                for c in cl:
                    if all(compat(it, c, o, cc) for o, cc in chosen):
                        chosen.append((it, c)); break
                else:
                    failed.append(it)
            n_unl = len(failed)
            score = (n_unl, sum(abs(v) for _, (v, _) in chosen))
            if best is None or score < best[0]: best = (score, chosen, n_unl, failed)
            if n_unl == 0 and trial > 5: break
        if best is None: return None
        _, chosen, n_unl, failed = best
        for it in failed:        # one-step repair of the best trial: move up to two optional labels out of the way
            if repair(it, chosen): n_unl -= 1
        return chosen, n_unl

    # ---- layout in mm (from the top); pass 1 solves the label slots, pass 2 redraws with row heights fitted to the used slots
    hdr_mm = 3.4 * len(hdr) + 3
    pb_row_mm = 24
    legend_mm = 15
    pb_mm = (pb_row_mm * len(giants) + 6) if giants else 0

    def make_fig(tops, ylos):
        row_mms = [(t - y) * UNIT + 8 for t, y in zip(tops, ylos)]
        H = hdr_mm + sum(row_mms) + legend_mm + pb_mm + 4
        fig = plt.figure(figsize=(fig_w, H / 25.4))
        axes = []
        y_cursor = H - hdr_mm
        for i, (rlo, rhi) in enumerate(bounds):
            ax = fig.add_axes([0.03, (y_cursor - row_mms[i] + 8) / H, 0.95, (tops[i] - ylos[i]) * UNIT / H])
            ax.set_xlim(rlo, rhi); ax.set_ylim(ylos[i], tops[i])
            ax.yaxis.set_visible(False)
            for sp in ("left", "right", "top"): ax.spines[sp].set_visible(False)
            step = next(s for s in (1000, 2000, 3000, 5000, 10000, 20000) if rspan / s <= 14)
            t0 = int(math.ceil(rlo / step) * step)
            tk = list(range(t0, int(rhi) + 1, step))
            ax.set_xticks(tk); ax.set_xticklabels([f"{x / 1000:g}" for x in tk])
            if step % 3 == 0: ax.set_xticks(list(range(int(math.ceil(rlo / (step // 3)) * (step // 3)), int(rhi) + 1, step // 3)), minor=True)
            ax.tick_params(labelsize=6.5, length=3); ax.tick_params(which="minor", length=1.5)
            if i == nrows - 1: ax.set_xlabel("Position in element (kb; 1 = first element base)", fontsize=6.5, labelpad=1)
            axes.append(ax)
            y_cursor -= row_mms[i]
        return fig, axes, H, row_mms
    best_run = None
    opt_total = sum(1 for g in genes if g["label"] and not (g["category"] in ("lsr", "tyr", "giant", "secretion", "phage") or (g["class_in_input"] == "in_element" and int(g["aa_len"]) >= BIG_AA)))
    n_levels = 6
    while True:
        ylo_n = -2.45 - 0.55 * (int(has_halves) + n_levels - 6)
        fig, axes, H, row_mms = make_fig([1.1 + 0.6 * (n_levels - 1) + 0.8] * nrows, [ylo_n] * nrows)
        sols = []
        for ax, (rlo, rhi) in zip(axes, bounds):
            s_ = solve_row(ax, rlo, rhi, n_levels)
            if os.environ.get("GM_DEBUG"): print("row", rlo, "levels", n_levels, "ok" if s_ else "FAIL", flush=True)
            if s_ is None: break
            sols.append(s_)
        plt.close(fig)
        if len(sols) == nrows:
            tot = sum(u for _, u in sols)
            if best_run is None or tot < best_run[0]: best_run = (tot, n_levels, sols)
            if tot == 0 or n_levels >= (8 if opt_total <= 40 else 6): break
        elif best_run is not None or n_levels > 12:
            if best_run is None: sys.exit("label placement failed")
            break
        n_levels += 1
    _, n_levels, sols = best_run
    tops = [max([v for _, (v, _) in ch if v > 0] or [0.3]) + 0.9 for ch, _ in sols]
    ylos = [min(-1.45, min([v for _, (v, _) in ch if v < 0] or [0]) - 0.5) for ch, _ in sols]
    fig, axes, H, row_mms = make_fig(tops, ylos)
    # ---- draw panel a
    yb, h = 0.0, 0.34
    n_unlabelled = 0
    for ax, (rlo, rhi), (chosen, n_unl), top in zip(axes, bounds, sols, tops):
        n_unlabelled += n_unl
        ax.plot([rlo, rhi], [yb, yb], color="#777777", lw=0.6, zorder=1)
        for g in genes:
            s, e = int(g["elem_start"]), int(g["elem_end"])
            if e < rlo or s > rhi: continue
            hl = min(head, (e - s) * 0.6)
            if g["strand"] == "+":
                pts = [(s, yb - h), (e - hl, yb - h), (e, yb), (e - hl, yb + h), (s, yb + h)]
            else:
                pts = [(e, yb - h), (s + hl, yb - h), (s, yb), (s + hl, yb + h), (e, yb + h)]
            ax.add_patch(Polygon(pts, closed=True, fc=CATCOL[g["category"]], ec="black", lw=0.5, zorder=3))
        for x in (0.5, L + 0.5):
            if rlo <= x <= rhi:
                ax.plot([x, x], [-1.05, top - 0.5], ls="--", color="black", lw=0.7, zorder=2)
        if rlo <= 0.5 <= rhi: ax.text(0, top - 0.4, "element start", fontsize=6.5, ha="center", va="bottom")
        if rlo <= L + 0.5 <= rhi: ax.text(L, top - 0.4, "element end", fontsize=6.5, ha="center", va="bottom")
        for c in core:
            a, b = int(c["start"]), int(c["end"])
            if rlo <= (a + b) / 2 <= rhi:
                ax.plot([(a + b) / 2], [yb - 0.62], marker="^", ms=7, mfc="#F0E442", mec="black", mew=0.7, zorder=7, clip_on=False)
        for t in trna:
            a, b = int(t["start"]), int(t["end"])
            if b < rlo or a > rhi: continue
            if t["feature"].startswith("host_tRNA_half"):
                ax.add_patch(Rectangle((a - 0.5, yb - 1.1), b - a + 1, 0.4, fc="white", ec="#CC3311", lw=0.5, hatch="//////", zorder=5))
            else:
                ax.add_patch(Rectangle((a - 0.5, yb - 1.1), b - a + 1, 0.4, fc="#CC3311", ec="black", lw=0.5, zorder=5))
        for it, (v, cx) in chosen:
            if it["kind"] == "gene":
                ax.plot([it["x"], it["x"]], [yb + h, v - 0.2], color="#555555", lw=0.4, zorder=2)
                ax.text(cx, v, it["txt"], fontsize=6.5, ha="center", va="center", zorder=6, bbox=dict(fc="white", ec="none", pad=0.4))
            elif it["kind"] == "trna":
                ax.plot([it["x"], it["x"]], [yb - 1.12, v + 0.2], color="#CC3311", lw=0.5, zorder=2)
                ax.text(cx, v, it["txt"], fontsize=6.5, ha="center", va="center", color="#CC3311", zorder=6, bbox=dict(fc="white", ec="none", pad=0.4))
            else:
                ax.text(cx, v, it["txt"], fontsize=6.5, ha="center", va="center", zorder=6)
    # legend
    handles, names = [], []
    for c, n, col in CATS:
        if c in present:
            handles.append(Rectangle((0, 0), 1, 1, fc=col, ec="black", lw=0.5)); names.append(n)
    if any(t["feature"] in ("tRNA", "element_tRNA") for t in trna): handles.append(Rectangle((0, 0), 1, 1, fc="#CC3311", ec="black", lw=0.5)); names.append("tRNA (aragorn)")
    if has_halves: handles.append(Rectangle((0, 0), 1, 1, fc="white", ec="#CC3311", lw=0.5, hatch="//////")); names.append("Host tRNA half (gene split by the element)")
    if core: handles.append(Rectangle((0, 0), 1, 1, fc="#F0E442", ec="black", lw=0.5)); names.append("Direct-repeat core")
    leg_top = (H - hdr_mm - sum(row_mms) - 1) / H
    fig.legend(handles, names, loc="upper center", ncol=4, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, leg_top),
               columnspacing=1.0, handlelength=1.2)
    # header
    fig.text(0.005, 1 - 1.5 / H, "a", fontsize=9, fontweight="bold", va="top")
    fig.text(0.03, 1 - 1.5 / H, "\n".join(hdr), fontsize=6.5, va="top", ha="left", linespacing=1.3)
    # panel b
    notes = []
    if giants:
        colmap = {}
        for n_, _c in collections.Counter(d["domain"] for d in gdom).most_common():
            colmap[n_] = DOMPAL[len(colmap) % len(DOMPAL)]
        y_b = pb_mm
        fig.text(0.005, (pb_mm + 1) / H, "b", fontsize=9, fontweight="bold", va="top")
        for gi, g in enumerate(giants):
            p, aa = g["protein"], int(g["aa_len"])
            dl = sorted([d for d in gdom if d["protein"] == p], key=lambda d: int(d["aa_env_start"]))
            ytop = pb_mm - 6 - gi * pb_row_mm
            axb = fig.add_axes([0.03, (ytop - pb_row_mm + 9) / H, 0.95, (pb_row_mm - 9) / H])
            axb.set_xlim(0, aa); axb.set_ylim(-0.1, 2.1)
            axb.add_patch(Rectangle((0, 0.2), aa, 0.5, fc="white", ec="black", lw=0.5))
            lanes = []
            for d in dl:
                a, b = int(d["aa_env_start"]), int(d["aa_env_end"])
                ln = 0
                while ln < len(lanes) and lanes[ln] > a + 20: ln += 1
                if ln == len(lanes): lanes.append(0)
                lanes[ln] = b
                axb.add_patch(Rectangle((a - 0.5, 0.2 + 0.5 * ln * 0 - (0.0 if ln == 0 else 0.0) + (0.0 if ln == 0 else 0.55 * ln)), b - a + 1,
                                        0.5, fc=colmap[d["domain"]], ec="black", lw=0.3))
            # unannotated stretches
            cov = np.zeros(aa + 2, dtype=bool)
            for d in dl: cov[int(d["aa_env_start"]):int(d["aa_env_end"]) + 1] = True
            gaps, i = [], 1
            while i <= aa:
                if not cov[i]:
                    j = i
                    while j + 1 <= aa and not cov[j + 1]: j += 1
                    gaps.append((i, j)); i = j + 1
                else: i += 1
            width_ax = 0.95 * fig_w * 25.4
            for a, b in gaps:
                txt = f"no Pfam domain, aa {a:,}-{b:,}"
                terminal = (a == 1 or b == aa)
                if (b - a + 1) / aa * width_ax >= len(txt) * 1.55 + 4:
                    axb.text((a + b) / 2, 0.45, txt, fontsize=6.5, ha="center", va="center")
                elif terminal or (b - a + 1) >= 250:
                    axb.plot([a, b], [0.8, 0.8], color="black", lw=0.6)
                    axb.text(b if b == aa else (a if a == 1 else (a + b) / 2) - 0.5 * (a == 1), 0.84,
                             ("C-terminal tail, " if b == aa else "N-terminal, " if a == 1 else "") + txt,
                             fontsize=6.5, ha="right" if b == aa else ("left" if a == 1 else "center"), va="bottom")
            fam = collections.OrderedDict()
            for d in dl: fam.setdefault(d["domain"], []).append(int(d["aa_env_start"]))
            parts, lnames = [], []
            for n_, st in fam.items():
                dn = dname.get(n_, n_)
                dd = [d for d in dl if d["domain"] == n_]
                if len(st) >= 3:
                    per = np.diff(sorted(st))
                    parts.append(f"{len(st)} {dn} (start-to-start spacing median {np.median(per):.0f} aa, range {per.min()}-{per.max()})")
                    lnames.append(f"{dn} x{len(st)}")
                else:
                    parts.append(f"{len(st)} {dn}")
                    lnames.append(f"{dn} (aa {int(dd[0]['aa_env_start'])}-{int(dd[0]['aa_env_end'])})" if len(st) == 1 else f"{dn} x{len(st)}")
            summ = f"{p}: giant protein, {aa:,} aa; " + "; ".join(parts) + " (Pfam, GA cutoff)"
            axb.text(aa / 2, 1.9, summ, fontsize=6.5, ha="center", va="center")
            hs = [Rectangle((0, 0), 1, 1, fc=colmap[n_], ec="black", lw=0.4) for n_ in fam]
            axb.legend(hs, lnames, loc="center", bbox_to_anchor=(0.5, 0.66), ncol=min(len(fam), 5), fontsize=6.5, frameon=False,
                       handlelength=1.0, columnspacing=1.0)
            for sp in ("left", "right", "top"): axb.spines[sp].set_visible(False)
            axb.yaxis.set_visible(False)
            axb.set_xticks(range(0, aa + 1, 500)); axb.tick_params(labelsize=6.5, length=2)
            axb.set_xlabel("Residue (aa)", fontsize=6.5, labelpad=1)
            notes.append(summ)
    os.makedirs(out, exist_ok=True)
    name = f"omni_{rec.lower()}_gene_map"
    fig.savefig(f"{out}/{name}.pdf"); fig.savefig(f"{out}/{name}.png", dpi=300)
    print("figure:", f"{out}/{name}.pdf", f"{out}/{name}.png", f"rows={nrows} levels={n_levels} unlabelled_optional={n_unlabelled}")
    print("\n".join(hdr)); print("\n".join(notes))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rec", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--flank", type=int, default=3000)
    ap.add_argument("--note", default="")
    ap.add_argument("--rows", type=int, default=0)
    ap.add_argument("--rebuild", action="store_true", help="rebuild the tables (hmmsearch / aragorn rerun)")
    ap.add_argument("--retable", action="store_true", help="rebuild the tables from the cached domtbl / aragorn output")
    a = ap.parse_args()
    out = a.out or f"/home/shuaiw/Finddel/bench/figures/omni_{a.rec.lower()}_gene_map"
    sd = f"{out}/source_data"
    os.makedirs(sd, exist_ok=True)
    if a.rebuild or a.retable or not os.path.exists(f"{sd}/genes.csv"):
        build(sd, a.rec, a.flank, redo_tools=not a.retable)
    plot(out, sd, a.rec, a.flank, a.note, a.rows)
    open(f"{out}/COMMAND.txt", "w").write(
        f"/home/shuaiw/miniconda3/envs/sv_bench/bin/python /home/shuaiw/Finddel/bench/plot_omni_element_gene_map.py --rec {a.rec} --out {out}"
        f" --flank {a.flank}" + (f" --note {a.note!r}" if a.note else "") + (f" --rows {a.rows}" if a.rows else "") + "\n")


if __name__ == "__main__":
    main()
