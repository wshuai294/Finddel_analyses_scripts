"""Shared drawing rules of the CPR element gene maps (bench/plot_cpr_site_gene_maps.py, bench/plot_cpr_trna_glu_synteny.py): the colour
class and the label of a gene, the joining of ORFs split by a frameshift, the label spreading. Reads source data CSVs written by
bench/cpr_site_gene_maps.py table (or a subset of its rows)."""
import csv, re

LSR_RE = re.compile(r"\bResolvase\b"); LSR2_RE = re.compile(r"\bRecombinase\b|Zn_ribbon_recom")
# colour = the function class of the existing structure-aided annotation (struct_annot/protein_annotation.tsv); Okabe-Ito
LSR = ("large serine recombinase (LSR)", "#D55E00"); HYP = ("unknown", "#FFFFFF"); HOST = ("host gene (label = Pfam 36 domains)", "#9A9A9A"); OTHER = ("other named protein / fold match", "#C4DCF0")
CLASSES = [("other recombinase / transposase / IS", "#E69F00"), ("conjugation", "#0072B2"), ("replication / repair / nucleic-acid enzyme", "#009E73"),
           ("defense / restriction-modification", "#CC79A7"), ("metal / stress / metabolism (host-benefit cargo)", "#56B4E9"), ("regulation", "#F0E442")]
CCOL = dict(CLASSES)
FALLBACK = [("other recombinase / transposase / IS", r"integrase|recombinase|transposase|resolvase|rve\b|ddE_"), ("conjugation", r"virb|t4ss|trbl|trwb|tra[cg]\b|relaxase|cag"),
            ("replication / repair / nucleic-acid enzyme", r"primase|toprim|zf-chc2|aaa_25|ftsk|helicase|imps|umuc|giy-yig|dead\b|resiii"),
            ("defense / restriction-modification", r"methyltransf|n6_mtase|eco57i|smods|nacht|duf262|duf1524|hepn|toxin"), ("regulation", r"hth|sigma")]
ABB = [("domain-containing protein", ""), ("family protein", ""), (" protein", ""), ("Putative ", ""), ("putative ", ""), ("transcriptional regulator", "regulator"), ("Transcriptional regulator", "regulator"),
       ("methyltransferase", "MTase"), ("Methyltransferase", "MTase"), ("  ", " ")]


def is_lsr(r): return r["lsr"] == "1" or r["function_class"].startswith("LSR") or bool(LSR_RE.search(r["pfam"]) and LSR2_RE.search(r["pfam"]))


PRIO = ["conjugation", "defense / restriction-modification", "other recombinase / transposase / IS", "replication / repair / nucleic-acid enzyme", "metal / stress / metabolism (host-benefit cargo)", "regulation"]
GCLASS = {}                                    # the pieces of a split gene take one class: the first of PRIO among the pieces (as the intact ORF does in the table step)


def cat(r):
    if r["where"].startswith("host"): return HOST
    if is_lsr(r): return LSR
    fc = GCLASS.get(r.get("split_group"), r["function_class"])
    if fc in CCOL: return fc, CCOL[fc]
    if fc == "unknown": return HYP
    if fc: return OTHER
    for n, rx in FALLBACK:                      # an element ORF without an existing annotation (E025, the resident tRNA-Asn element): its Pfam names
        if re.search(rx, r["pfam"].lower()): return n, CCOL[n]
    return OTHER if r["pfam"] else HYP


def label(r):
    if r["feature"] != "CDS": return r["annotation"]
    doms = " + ".join([x for x in r["pfam"].split(",") if x][:2])
    if r.get("_label") is not None: return r["_label"]
    if is_lsr(r) and not r["where"].startswith("host"): return f"LSR ({(r['end'] - r['start'] + 1) // 3 - 1} aa)"
    if r["where"].startswith("host") or not r["function_class"]: return doms if len(doms) <= 24 else doms.split(" + ")[0]
    if r["function_class"] == "unknown": return ""
    if ";" in r["rep"]: return doms if doms and len(doms) <= 24 else doms.split(" + ")[0] if doms else "/".join(dict.fromkeys(re.sub(r"\s*[\[(].*", "", x).strip() for x in r["annotation"].split(" / ")))[:24]   # an ORF of several representative fragments: its own Pfam domains
    s = re.sub(r"\s*[\[(].*", "", r["annotation"]).split(";")[0]
    for a_, b_ in ABB: s = s.replace(a_, b_)
    s = s.strip(" ,;")
    if not s: return doms if len(doms) <= 24 else doms.split(" + ")[0]      # annotated by its Pfam domains only
    return s if len(s) <= 24 else s[:23].rstrip() + "."



def spread(xs, gap):
    """Label positions >= gap apart, each run of crowded labels centred on its genes (xs sorted)."""
    cl = [[x, x, 1] for x in xs]                   # cluster: [sum of wanted positions, first wanted, n]; merged while clusters overlap
    out = []
    for c in cl:
        out.append(c)
        while len(out) > 1:
            a, b = out[-2], out[-1]; ca = a[0] / a[2]; cb = b[0] / b[2]
            if cb - (b[2] - 1) * gap / 2 - (ca + (a[2] - 1) * gap / 2) >= gap: break
            out[-2:] = [[a[0] + b[0], a[1], a[2] + b[2]]]
    res = []
    for s, _, n in out:
        c = s / n; res += [c + (k - (n - 1) / 2) * gap for k in range(n)]
    return res


def load(src):
    """Rows of a source data CSV (integers parsed), ORFs of one gene split by a frameshift joined; returns (rows, joined groups)."""
    R = list(csv.DictReader(open(src)))
    for r in R:
        for k in ("start", "end", "el_start", "el_end", "window_bp"): r[k] = int(r[k])
    for r in R:
        g = r.get("split_group")
        if g and r["function_class"] in PRIO and (g not in GCLASS or PRIO.index(r["function_class"]) < PRIO.index(GCLASS[g])): GCLASS[g] = r["function_class"]
    # ORFs of one gene split by a frameshift in the record (split_group of the source data) are drawn as ONE gene over their whole span
    # (shuai 2026-11-10: such a frameshift is an assembly error, not a split gene). The source data keeps the ORFs as called.
    MERGED = []
    for g in dict.fromkeys(r["split_group"] for r in R if r.get("split_group")):
        m = sorted((r for r in R if r.get("split_group") == g), key=lambda r: r["start"]); big = max(m, key=lambda r: r["end"] - r["start"])
        x = dict(big, start=m[0]["start"], end=m[-1]["end"], lsr=max(r["lsr"] for r in m), pfam=",".join(dict.fromkeys(d for r in m for d in r["pfam"].split(",") if d)),
                 function_class=GCLASS.get(g, big["function_class"]), split_group="")
        if not (is_lsr(x) and not x["where"].startswith("host")): x["_label"] = label(big) or next((l for l in map(label, m) if l), "")
        R[R.index(m[0])] = x; MERGED.append((g, len(m), x["start"], x["end"]))
        for r in m[1:]: R.remove(r)
    return R, MERGED
