"""Step 2a-7: lsr_architecture.tsv, integration_sites.tsv, lsr_gene_strings.tsv.
Usage: python pattern_arch_sites.py   (env finddel)
"""
import re, collections
from pattern_common import *
W = 300
ec = {r["element_id"]: r for r in tsv(f"{P}/element_classes.tsv")}
meta = {r["element"]: r for r in tsv(f"{P}/context_meta.tsv")}
prot = tsv(f"{P}/proteins.tsv")
fp = {r["family"]: r for r in tsv(f"{P}/family_prevalence.tsv")}
loot = collections.defaultdict(list)
for l in open(f"{P}/loot_context.tbl"):
    if l[0] != "#":
        f = l.split(); loot[f[0]].append((int(f[7]), int(f[8]), f[9], float(f[14])))
pro = collections.defaultdict(list)
for p in prot:
    p["s"] = int(p["start"]); p["e"] = int(p["end"]); p["aa"] = int(p["aa_len"])
    pro[p["element"]].append(p)

def token(p):
    lab = p["machinery_label"]
    if lab:
        return "LSR" if lab.startswith("LSR") else "sSR" if lab == "small_SR" else "Tyr" if "tyrosine" in lab else "IS"
    f = fp.get(p["superfamily"])
    pf = (p["pfam"].split(";")[0] if p["pfam"] else "")
    if f and int(f["n_elements_in_or_edge"]) >= 3:
        return p["superfamily"] + (f"[{pf}]" if pf else "")
    return pf or "hyp"

rows, strings, strings2 = [], collections.Counter(), collections.Counter()
str_lin = collections.defaultdict(set)
for eid, e in ec.items():
    L = int(e["length"])
    gs = sorted([p for p in pro[eid] if p["class"] in ("in_element", "flank_edge")], key=lambda p: p["s"])
    lsrs = [p for p in gs if p["machinery_label"].startswith("LSR") and p["class"] == "in_element"] or \
           [p for p in gs if p["machinery_label"].startswith("LSR")]
    if not lsrs:
        continue
    lsrs.sort(key=lambda p: -p["aa"])
    p = lsrs[0]
    dl, dr_ = p["s"] - 1, L - p["e"]      # nt between element left end and gene start / gene end and element right end (negative = protrudes)
    end = "left" if dl <= dr_ else "right"
    d = min(dl, dr_)
    # transcription toward the nearest end = 'out'
    toward = (p["strand"] == "-") if end == "left" else (p["strand"] == "+")
    i = gs.index(p)
    def rel(q):
        return ">" if q["strand"] == p["strand"] else "<"
    # LSR-oriented order: downstream = along the LSR's transcription direction
    # oriented from the nearest element end inward (END | genes between end and LSR | LSR | inward genes); in_element genes only;
    # arrow '>' = transcribed inward (away from the end), '<' = toward the end
    gi = sorted([q for q in gs if q["class"] == "in_element" or q is p], key=lambda q: q["s"])
    seq = gi if end == "left" else gi[::-1]
    inward = ">" if end == "left" else "<"
    def arrow(q):
        return ">" if (q["strand"] == "+") == (end == "left") else "<"
    j = seq.index(p) if p in seq else None
    if j is None:
        continue
    down = seq[j + 1:j + 4]          # inward neighbours
    up = seq[max(0, j - 2):j]        # between the end and the LSR (end-most first)
    def rel(q):
        return arrow(q)
    s002 = [q for q in gs if q["superfamily"] == "SF002"]
    s002 = min(s002, key=lambda q: abs(q["s"] - p["s"])) if s002 else None
    s002_info = ""
    if s002:
        off = (seq.index(s002) - j) if s002 in seq else None
        s002_info = (f"offset{off:+d}_inward" if off is not None else "outside_element_edge") + f";{'same' if s002['strand'] == p['strand'] else 'opposite'};{s002['aa']}aa"
    lt = [(a - int(meta[eid]["left_flank"]), b - int(meta[eid]["left_flank"]), s, sc) for a, b, s, sc in loot.get(eid, [])]
    lt = [x for x in lt if max(x[0], x[1]) > -1000 and min(x[0], x[1]) < L + 1000]
    ltd = ""
    if lt:
        a, b, s, sc = lt[0]
        gap = (p["s"] - max(a, b) - 1) if p["strand"] == "+" else (min(a, b) - p["e"] - 1)
        ltd = f"{gap}nt_{'upstream' if gap >= 0 else 'overlap_or_downstream'}_of_LSR_start;LOOT_strand_{'same' if (s == '+') == (p['strand'] == '+') else 'opposite'}"
    n_lsr = sum(1 for q in gs if q["machinery_label"].startswith("LSR") and q["class"] == "in_element")
    sf001 = "SF001" if p["superfamily"] == "SF001" else p["superfamily"]
    rows.append({
        "element_id": eid, "length": L, "size_class": e["size_class"], "sources": e["sources"], "n_lineages_genus": e["n_lineages_genus"],
        "host_genera": e["host_genera"], "class_in_element": e["class_in_element"], "n_LSR_in_element": n_lsr, "LSR_protein": p["protein"],
        "LSR_class": p["class"], "LSR_aa": p["aa"], "LSR_family": sf001, "LSR_start": p["s"], "LSR_end": p["e"], "LSR_strand": p["strand"],
        "nearest_end": end, "dist_LSR_to_nearest_end_nt": d, "LSR_orientation": "pointing_out_toward_end" if toward else "pointing_in_away_from_end",
        "LSR_within_1kb_of_end": int(d <= 1000), "gene_between_end_and_LSR": ("|".join(token(q) + rel(q) for q in up) if up else "none"),
        "inward_gene_1": token(down[0]) + rel(down[0]) if down else "element_end",
        "from_end_string": "END|" + ("|".join(token(q) + rel(q) for q in up) + "|" if up else "") + "LSR" + arrow(p) + "|" + "|".join(token(q) + rel(q) for q in down) + ("|END" if len(down) < 3 else ""),
        "inward_3genes": "LSR" + arrow(p) + "|" + "|".join(token(q) + rel(q) for q in down) + ("|END" if len(down) < 3 else ""),
        "end_LSR_inward2": "END|" + (token(up[-1]) + rel(up[-1]) + "|" if up else "") + "LSR" + arrow(p) + "|" + "|".join(token(q) + rel(q) for q in down[:2]),
        "SF002": s002_info, "LOOT": ltd, "GC_delta": e["GC_delta"], "GC_element": e["GC_element"],
    })
    k3 = rows[-1]["inward_3genes"]
    k4 = rows[-1]["end_LSR_inward2"]
    strings[k3] += 1; strings2[k4] += 1
    str_lin[k3] |= set(e["host_genera"].split(";")); str_lin[k4] |= set(e["host_genera"].split(";"))
cols = list(rows[0])
with open(f"{P}/lsr_architecture.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows:
        o.write("\t".join(str(r[c]) for c in cols) + "\n")
with open(f"{P}/lsr_gene_strings.tsv", "w") as o:
    o.write("kind\tstring\tn_elements\tn_genus_lineages\n")
    for k, v in strings.most_common(60):
        o.write(f"LSR+3_inward\t{k}\t{v}\t{len(str_lin[k])}\n")
    for k, v in strings2.most_common(60):
        o.write(f"END+gene_between+LSR+2_inward\t{k}\t{v}\t{len(str_lin[k])}\n")

# ------------------------------------------------------------------ integration sites
dr = {r["element"]: r for r in tsv(f"{P}/dr.tsv")}
trna = collections.defaultdict(list)
ss = {}
cur = None
for l in open(f"{P}/empty_trna.ss"):
    m = re.match(r"(\S+)\.trna(\d+) \((\d+)-(\d+)\)", l)
    if m:
        cur = (m.group(1), int(m.group(2)))
    m = re.search(r"Anticodon: (\w+) at (\d+)-(\d+)", l)
    if m and cur:
        ss[cur] = (int(m.group(2)), int(m.group(3)))
for l in open(f"{P}/empty_trna.out"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or not f[1].strip().isdigit():
        continue
    el_ = f[0].strip(); n = int(f[1]); b, e_ = int(f[2]), int(f[3])
    trna[el_].append(dict(n=n, b=b, e=e_, type=f[4], codon=f[5], score=float(f[8]), ac=ss.get((el_, n), (34, 36))))
dom = collections.defaultdict(list)
for l in open(f"{P}/empty_pfam36.domtbl"):
    if l[0] != "#":
        f = l.split(); dom[f[0]].append(f[3])
egenes = collections.defaultdict(list)
for r in tsv(f"{P}/empty_genes.tsv"):
    r["s"] = int(r["start_rel"]); r["e"] = int(r["end_rel"]); egenes[r["element"]].append(r)
gI = collections.defaultdict(list)    # Rfam RF00028 (group I intron) cmsearch --cut_ga on the empty-site windows (junction at index min(300, left_len))
for l in open(f"{P}/empty_groupI.tbl"):
    if l[0] != "#":
        f = l.split(); gI[f[0]].append((min(int(f[7]), int(f[8])), max(int(f[7]), int(f[8])), float(f[14])))
catr = tsv(f"{CAT}/catalogue.tsv")
site_old = {}
for r in catr:
    if r["integration_site"] and r["element_id"]:
        site_old.setdefault(r["element_id"], collections.Counter())[r["integration_site"]] += 1
sites = []
for eid, e in ec.items():
    L = int(e["length"])
    scope = "LSR_ge5kb" if (L >= 5000 and e["class_with_flank_edge"] == "LSR") else ("LSR_lt5kb" if e["class_with_flank_edge"] == "LSR" else ("other_ge5kb" if L >= 5000 else "other_lt5kb"))
    d_ = dr[eid]; jl = min(W, int(d_["left_len"]))
    k_end, k_start = int(d_["k_end"]), int(d_["k_start"])
    best = None
    for t in trna.get(eid, []):
        lo, hi = min(t["b"], t["e"]), max(t["b"], t["e"]); Lt = hi - lo + 1
        plus = t["b"] < t["e"]
        pos = (jl - (lo - 1)) if plus else (hi - jl)           # tRNA nt 5' of the junction (left-normalized placement)
        a_, b_ = (pos - k_end, pos + k_start) if plus else (pos - k_start, pos + k_end)
        dist = 0 if (lo - 1 <= jl <= hi) else min(abs(lo - 1 - jl), abs(jl - hi))
        if dist > 100:
            continue
        acs, ace = t["ac"]
        if a_ <= Lt + 3 and b_ >= Lt - 3:
            cat_ = "3prime_end_of_tRNA"
        elif b_ < 0:
            cat_ = f"upstream_of_tRNA_{-b_}bp"
        elif a_ > Lt + 3:
            cat_ = f"downstream_of_tRNA_{a_ - Lt}bp"
        elif a_ <= ace + 2 and b_ >= acs - 2:
            cat_ = "anticodon_loop_region (intron-like)"
        elif a_ > ace + 2:
            cat_ = "tRNA_3prime_half_internal"
        else:
            cat_ = "tRNA_5prime_half"
        cand = dict(t=t, pos=pos, a=a_, b=b_, Lt=Lt, cat=cat_, dist=dist, strand="+" if plus else "-")
        if best is None or dist < best["dist"] or (dist == best["dist"] and t["score"] > best["t"]["score"]):
            best = cand
    # gene context
    gl = sorted(egenes.get(eid, []), key=lambda r: abs(r["s"]) if r["relation"] != "covers_junction" else -1)
    gcov = [g for g in gl if g["relation"] == "covers_junction"]
    gdesc, gpf, ychf = "", "", False
    if gcov:
        g = gcov[0]
        from_start = (-g["s"] + 1) if g["strand"] == "+" else g["e"]           # nt of the gene 5' of the junction (junction inside gene)
        gpf = ";".join(sorted(set(dom.get(g["protein"], []))))
        glen = 3 * int(g["aa_len"]) + 3
        zone = "start_codon_end(first_60nt)" if from_start <= 60 else ("stop_end(last_60nt)" if glen - from_start <= 60 else "internal")
        gdesc = f"inside_gene({g['strand']},{g['aa_len']}aa,{from_start}nt_from_start_codon,{zone},{gpf or 'no_Pfam'})"
        ychf = ("FeoB_N" in gpf or "YchF-GTPase_C" in gpf) and 330 <= int(g["aa_len"]) <= 400 and from_start <= 60
    else:
        near = [g for g in gl if g["relation"] != "covers_junction"][:2]
        gdesc = "intergenic:" + ";".join(f"{g['relation']}_{g['strand']}_{(abs(g['s']) if g['relation']=='downstream' else abs(g['e']))}bp_{'5side' if (g['relation']=='downstream')==(g['strand']=='+') else '3side'}_{'/'.join(sorted(set(dom.get(g['protein'], []))))[:30] or 'no_Pfam'}" for g in near)
    old = site_old.get(eid)
    gdesc_I = ""
    for a1, b1, sc1 in gI.get(eid, []):
        ov = ""
        if best:
            lo_, hi_ = min(best["t"]["b"], best["t"]["e"]), max(best["t"]["b"], best["t"]["e"])
            ov = "overlaps_the_tRNA_call" if (a1 <= hi_ and b1 >= lo_) else "outside_tRNA_call"
        gdesc_I = f"groupI_intron(RF00028,{sc1:.0f}bits,{a1 - jl}..{b1 - jl}_rel_junction,{ov})"
    sites.append({
        "element_id": eid, "length": L, "size_class": e["size_class"], "scope": scope, "rep_type": e["rep_type"], "class_in_element": e["class_in_element"],
        "machinery": e["machinery_in_element"], "sources": e["sources"], "n_lineages_genus": e["n_lineages_genus"],
        "tRNA": (f"tRNA-{best['t']['type']}({best['t']['codon']})") if best else "", "tRNA_score": best["t"]["score"] if best else "",
        "tRNA_strand": best["strand"] if best else "", "tRNA_len": best["Lt"] if best else "",
        "junction_in_tRNA_nt_from_5prime": best["pos"] if best else "", "att_interval_in_tRNA": (f"{best['a']}..{best['b']}") if best else "",
        "tRNA_anticodon_positions": ("%d-%d" % best["t"]["ac"]) if best else "",
        "junction_offset_from_tRNA_3prime_end(nt; 0 = at the 3' end, negative = inside)": (best["pos"] - best["Lt"]) if best else "",
        "tRNA_junction_class": best["cat"] if best else "no_tRNA_within_100bp",
        "group_I_intron_in_300bp_window": gdesc_I, "gene_at_junction": gdesc, "YchF_at_junction": int(ychf),
        "k_end": k_end, "k_start": k_start, "att_core_len": k_end + k_start, "att_core_null_mean": d_["null_mean"], "att_core_null_max": d_["null_max"],
        "earlier_integration_site(curated site homology; blank = not computed)": ";".join(f"{k}:{v}" for k, v in (old or {}).items()),
    })
cols = list(sites[0])
with open(f"{P}/integration_sites.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in sites:
        o.write("\t".join(str(r[c]) for c in cols) + "\n")
print(len(rows), len(sites))
