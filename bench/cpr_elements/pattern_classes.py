"""Step 2a-5: element_classes.tsv, family_prevalence.tsv, presence_matrix.tsv, cargo.tsv.
Usage: python pattern_classes.py   (env finddel; reads CAT/pattern/*)
"""
import re, collections, pysam, statistics as st
from pattern_common import *

F = "/groups/banfield/projects/multienv/findel"
el = tsv(f"{CAT}/elements.tsv")
cat = tsv(f"{CAT}/catalogue.tsv")
meta = {r["element"]: r for r in tsv(f"{P}/context_meta.tsv")}
prot = tsv(f"{P}/proteins.tsv")
pfn = {r["pfam_acc"] if False else r["acc"]: r for r in []}
desc = {}
for l in open(f"{P}/pfam36_names.tsv"):
    a, n, d = l.rstrip("\n").split("\t"); desc[n] = d
by_el = collections.defaultdict(list)
for r in cat:
    if r["element_id"]:
        by_el[r["element_id"]].append(r)
pro = collections.defaultdict(list)
for r in prot:
    r["pf"] = [x for x in r["pfam_all"].split(";") if x]; r["pf_shown"] = [x for x in r["pfam"].split(";") if x]
    r["aa"] = int(r["aa_len"]); r["s"] = int(r["start"]); r["e"] = int(r["end"])
    pro[r["element"]].append(r)

# ---- machinery label per protein; family propagation: a protein with no Pfam hit at all inherits the label of its family
# (earlier SF or new 30 % / 80 % cluster) when >= 2 Pfam-annotated members of that family carry the label and they are >= 60 % of the
# family's Pfam-annotated members (a truncated ORF loses its domain hit, its family still names it)
famlab = collections.defaultdict(collections.Counter); famfine = collections.defaultdict(collections.Counter); famann = collections.Counter()
def coarse(s_, t_, i_):
    return "LSR" if s_ in ("LSR", "LSR_fragment") else "small_SR" if s_ == "small_SR" else "tyrosine" if t_ else "IS" if i_ else None
for r in prot:
    if r["pf"]:
        famann[r["superfamily"]] += 1
        s_, t_, i_ = classify_protein(r["pf"], r["aa"])
        c_ = coarse(s_, t_, i_)
        if c_:
            famlab[r["superfamily"]][c_] += 1
            famfine[(r["superfamily"], c_)][s_ if c_ in ("LSR", "small_SR") else i_ if c_ == "IS" else "tyrosine"] += 1
famdom = {}
for f, c in famlab.items():
    lab, n_ = c.most_common(1)[0]
    if n_ >= 2 and n_ >= 0.6 * famann[f]:
        famdom[f] = (lab, famfine[(f, lab)].most_common(1)[0][0])
n_inh = 0
for r in prot:
    r["inherited"] = ""
    if not r["pf"] and r["superfamily"] in famdom:
        r["inherited"] = famdom[r["superfamily"]]; n_inh += 1
print("proteins without Pfam that inherit a machinery label from their family:", n_inh, collections.Counter(r["inherited"][0] + ":" + r["inherited"][1] for r in prot if r["inherited"]))
def labels(p):
    s_, t_, i_ = classify_protein(p["pf"], p["aa"])
    h = p["inherited"]
    if h:
        c_, fine = h
        if c_ == "LSR":
            s_ = "LSR" if p["aa"] >= 350 else "LSR_fragment"
        elif c_ == "small_SR":
            s_ = "small_SR"
        elif c_ == "tyrosine":
            t_ = True
        else:
            i_ = fine
    return s_, t_, i_

# ---- host contig GC and element GC
man = {r["genome_id"]: r["ref_fa"] for r in tsv(f"{F}/batch/CPR/manifest.tsv")}
man.update({r["genome_id"]: r["fasta"] for r in tsv(f"{F}/curated_cpr/genomes.tsv")})
gcache = {}
def contig_gc(gid, contig):
    k = (gid, contig)
    if k not in gcache:
        s = pysam.FastaFile(man[gid]).fetch(contig).upper()
        at = sum(s.count(c) for c in "GC")
        gcache[k] = at / max(1, sum(s.count(c) for c in "ACGT"))
    return gcache[k]
seqs = {}
n = None
for l in open(f"{CAT}/elements.fna"):
    if l[0] == ">":
        n = l[1:].split()[0]; seqs[n] = []
    else:
        seqs[n].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}

# ---- LOOT (RF03000, cmsearch --cut_ga on the element contexts)
loot = {}
for l in open(f"{P}/loot_context.tbl"):
    if l[0] == "#":
        continue
    f = l.split()
    loot.setdefault(f[0], []).append((int(f[7]), int(f[8]), f[9], float(f[14])))

def rank(c):
    return {"LSR": 0, "tyrosine_recombinase": 1, "small_serine_recombinase": 2, "DDE_IS_transposase": 3, "none": 4}[c]
rows = []
for e in el:
    eid = e["element_id"]; L = int(e["length"]); m = meta[eid]
    a = int(m["left_flank"])
    ps = pro[eid]
    res = {}
    for tag, cls in (("in", {"in_element"}), ("edge", {"flank_edge"})):
        lsr = set(); fr = set(); ssr = set(); tyr = set(); isf = set(); other = set(); maxlsr = 0
        for p in ps:
            if p["class"] not in cls:
                continue
            s_, t_, i_ = labels(p)
            if s_ == "LSR":
                lsr.add(p["protein"]); maxlsr = max(maxlsr, p["aa"])
            elif s_ == "LSR_fragment":
                fr.add(p["protein"])
            elif s_ == "small_SR":
                ssr.add(p["protein"])
            if t_:
                tyr.add(p["protein"])
            if i_:
                isf.add(i_)
            for lab, rx in OTHER_MOB:
                if any(re.search(rx, x) for x in p["pf"]):
                    other.add(lab)
        if "IS3/IS481/IS21-like (rve)" in isf and any(set(p["pf"]) & IS3_HTH for p in ps if p["class"] in cls):
            isf.discard("IS3/IS481/IS21-like (rve)"); isf.add("IS3 (rve + HTH)")
        res[tag] = dict(lsr=lsr, fr=fr, ssr=ssr, tyr=tyr, isf=isf, other=other, maxlsr=maxlsr)
    def primary(*tags):
        lsr = any(res[t]["lsr"] or res[t]["fr"] for t in tags)
        tyr = any(res[t]["tyr"] for t in tags)
        ssr = any(res[t]["ssr"] for t in tags)
        isf = any(res[t]["isf"] for t in tags)
        return "LSR" if lsr else "tyrosine_recombinase" if tyr else "small_serine_recombinase" if ssr else "DDE_IS_transposase" if isf else "none"
    cr = by_el[eid]
    g, o = lineages(cr)
    srcs = sorted({r["source"].split("_")[0] for r in cr})
    gc_el = sum(seqs[eid].count(c) for c in "GC") / max(1, sum(seqs[eid].count(c) for c in "ACGT"))
    gc_h = contig_gc(m["genome"], m["contig"])
    # LOOT within element +- 1 kb (context coordinates; element = [a, a + L))
    lt = [(s0 - a, e0 - a, strand, sc) for s0, e0, strand, sc in loot.get(eid, []) if max(s0, e0) > a - 1000 and min(s0, e0) < a + L + 1000]
    mach_in = [k for k, v in (("LSR", res["in"]["lsr"] | res["in"]["fr"]), ("tyrosine", res["in"]["tyr"]), ("small_SR", res["in"]["ssr"]), ("IS", res["in"]["isf"])) if v]
    lsr_in = res["in"]["lsr"] | res["in"]["fr"]
    rows.append({
        "element_id": eid, "length": L, "size_class": size_class(L), "rep_type": e["rep_type"], "sources": ";".join(srcs),
        "n_records": e["n_records"], "n_genomes": e["n_genomes"], "n_samples": e["n_samples"], "environments": e["environments"],
        "host_genera": ";".join(sorted(g)), "n_lineages_genus": len(g), "n_lineages_order": len(o), "host_orders": ";".join(sorted(o)),
        "class_in_element": primary("in"), "class_with_flank_edge": primary("in", "edge"),
        "LSR_in": len(res["in"]["lsr"]), "LSR_fragment_in": len(res["in"]["fr"]), "LSR_edge_only": int(bool((res["edge"]["lsr"] | res["edge"]["fr"]) and not lsr_in)),
        "LSR_max_aa": res["in"]["maxlsr"], "tyrosine_in": len(res["in"]["tyr"]), "tyrosine_edge_only": int(bool(res["edge"]["tyr"]) and not res["in"]["tyr"]),
        "small_SR_in": len(res["in"]["ssr"]), "small_SR_edge_only": int(bool(res["edge"]["ssr"]) and not res["in"]["ssr"]),
        "IS_families_in": ";".join(sorted(res["in"]["isf"])), "IS_families_edge_only": ";".join(sorted(res["edge"]["isf"] - res["in"]["isf"])),
        "machinery_in_element": "+".join(mach_in) or "none", "other_mobility_in": ";".join(sorted(res["in"]["other"])),
        "n_proteins_in": sum(p["class"] == "in_element" for p in ps),
        "frac_no_pfam_in": "%.3f" % (sum(p["class"] == "in_element" and not p["pf"] for p in ps) / max(1, sum(p["class"] == "in_element" for p in ps))),
        "GC_element": "%.3f" % gc_el, "GC_host_contig": "%.3f" % gc_h, "GC_delta": "%.3f" % (gc_el - gc_h),
        "LOOT_in_or_within_1kb": ";".join(f"{x[0]}-{x[1]}{x[2]}:{x[3]:.1f}" for x in lt),
        "earlier_sv_class": e["sv_class"], "earlier_mobility_edge": e["mobility_edge"], "earlier_loot": e["loot"],
        "curated_element": e["curated_element"], "batch_EG": e["batch_EG"], "earlier_integration_site": e["integration_site"],
        "satellite_verdict": e["satellite_verdict"], "annotated_by": e["annotated_by"], "rep_genome": m["genome"],
    })
cols = list(rows[0])
with open(f"{P}/element_classes.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows:
        o.write("\t".join(str(r[c]) for c in cols) + "\n")
EC = {r["element_id"]: r for r in rows}

# ---- family x element presence and prevalence (in_element = 2, flank_edge only = 1)
pres = collections.defaultdict(dict)
fam_pf = collections.defaultdict(collections.Counter)
fam_aa = collections.defaultdict(list)
for p in prot:
    if p["class"] == "flank":
        continue
    v = 2 if p["class"] == "in_element" else 1
    d = pres[p["superfamily"]]
    d[p["element"]] = max(d.get(p["element"], 0), v)
    fam_pf[p["superfamily"]][p["pfam"] or "no_Pfam"] += 1
    fam_aa[p["superfamily"]].append(p["aa"])
host_g = {r["element_id"]: set(r["host_genera"].split(";")) for r in rows}
host_o = {r["element_id"]: set(r["host_orders"].split(";")) for r in rows}
srcset = {r["element_id"]: set(r["sources"].split(";")) for r in rows}
genome_of = {eid: {x["genome_id"] for x in by_el[eid]} for eid in EC}
sf_known = {r["sf"]: r for r in tsv(f"{F}/batch/runs/2026-11-05_a2a5675/CPR_IE_protein_clusters/master_superfamilies.tsv")}
fp = []
for fam, d in pres.items():
    ins = [e for e, v in d.items() if v == 2]; both = list(d)
    if len(both) < 2:
        continue
    def lin(es, h):
        return set().union(*[h[e] for e in es]) if es else set()
    cnt = collections.Counter(g for e in both for g in host_g[e])
    top = cnt.most_common(1)[0][1] / len(both) if both else 0
    fp.append({
        "family": fam, "kind": "earlier_SF" if fam.startswith("SF") else "new_family",
        "top_pfam": fam_pf[fam].most_common(1)[0][0], "median_aa": int(st.median(fam_aa[fam])),
        "n_elements_in_element": len(ins), "n_elements_in_or_edge": len(both),
        "frac_of_538": "%.3f" % (len(both) / len(EC)),
        "n_lineages_genus": len(lin(both, host_g)), "n_lineages_order": len(lin(both, host_o)),
        "n_genomes": len(set().union(*[genome_of[e] for e in both])),
        "n_elements_batch": sum("batch" in srcset[e] for e in both), "n_elements_curated": sum("curated" in srcset[e] for e in both),
        "n_elements_ge5kb": sum(int(EC[e]["length"]) >= 5000 for e in both),
        "n_elements_5_10kb": sum(EC[e]["size_class"] == "5-10 kb" for e in both),
        "n_elements_LSR": sum(EC[e]["class_with_flank_edge"] == "LSR" for e in both),
        "max_lineage_share": "%.2f" % top,
        "earlier_n_element_groups": sf_known[fam]["n_element_groups"] if fam in sf_known else "",
        "earlier_n_host_lineages": sf_known[fam]["n_host_lineages"] if fam in sf_known else "",
        "earlier_pfam": sf_known[fam]["pfam"] if fam in sf_known else "",
        "elements_sample": ";".join(sorted(both)[:6]),
    })
fp.sort(key=lambda r: -r["n_elements_in_or_edge"])
cols = list(fp[0])
with open(f"{P}/family_prevalence.tsv", "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in fp:
        o.write("\t".join(str(r[c]) for c in cols) + "\n")
fams = [r["family"] for r in fp]
with open(f"{P}/presence_matrix.tsv", "w") as o:
    o.write("element_id\t" + "\t".join(fams) + "\n")
    for e in EC:
        o.write(e + "\t" + "\t".join(str(pres[f].get(e, 0)) for f in fams) + "\n")

# ---- cargo categories (keyword rules on Pfam names; first match wins; mobility machinery excluded)
CARGO = [
    ("restriction_modification", r"^(N6_N4_Mtase|DNA_methylase|N6_Mtase|EcoRI_methylase|MmeI_Mtase|Methylase_S|MethyltransfD12|HsdM|ResIII|Mrr_cat|RE_|Eco57I|Type_ISP|TaqI|DpnII|HNH_\d|HsdR|Restrict)"),
    ("defense_other", r"^(Cas|Abi|HEPN|NACHT|TIR|SIR2|DUF4297|Beta-Casp|RMMBL|Gabija|DndB|DUF4435|PDDEXK)"),
    ("toxin_antitoxin", r"(toxin|antitox|^PIN|^Fic$|HipA|^Phd|^Doc$|Zeta_toxin|VapB|Maz[EF]|Pem[IK]|Ccd[AB]|HicB|Rel[BE]|ParE|BrnA|BrnT|YafQ|HigB|TA_)"),
    ("metal_resistance_transport", r"^(Mer[TPCAR]$|MerC|HMA|Cation_efflux|CusB|Cop[CZ]|Cupredoxin|Cu-oxidase|Cu-binding|ArsA|ArsB|ACR3|Arsenate|E1-E2_ATPase|ZT_dimer|CutA1|Cation_ATPase|Hemerythrin|Ferritin)"),
    ("conjugation_phage_mobility_other", r"^(T4SS|TraG|P-loop_TraG|TraC_F_IV|Replic_Relax|Terminase|Phage_|RVT_|Relaxase|VirB|VirD|Tra[A-Z]|DNA_primase|Primase|Helicase_C|UvrD|DUF87|ParB|Rep_)"),
    ("regulator", r"^(HTH_|MerR|TetR|Trans_reg_C|HisKA|HATPase_c|Sigma|GerE|LysR|AraC|XRE|Lambda_|Peptidase_S24|CopG|MarR|Crp|ArsR|Response_reg|zf-dskA)"),
    ("glycosyl_surface", r"^(Glyco|Glycos|GDP_Man|Epimerase|RmlD|Polysacc|3Beta_HSD|NAD_binding_4|Bac_transf|GtrA|Mannos|PMT_2|Acyl_transf_3|SpaA|LysM|N_methyl|T4SS_pilin|Transpeptidase|PBP|Transgly|Cadherin|fn3|VCBS)"),
    ("transport", r"^(ABC_tran|BPD_transp|AI-2E|Mem_trans|MFS|Aa_trans|Trp_Tyr_perm|Sulfate_transp|BPD_|OEP|MacB|FtsX)"),
    ("metabolism_other", r"(ase$|ase_|^Pribosyl|^NAD|^Aminotran|^Acyltrans|^Acetyltrans|^Citrate|^Transket|^Pyr_redox|dehydro|^Ubie|^Methyltrans|^TP_methyl|^SpoU|^tRNA|^Hydrolase|^NUDIX|^HD$|^GTP_EFTU|^MMR_HSR1|^AAA|^Radical_SAM|^PrmA|^Cob_|^OMPdec|^Formyl)"),
]
mobility_pf = set(SSR_DOM) | TYR_DOM | {n for n, _ in IS_MAP} | RVE | IS3_HTH | {"HTH_Tnp_1", "HTH_38", "HTH_21"}
cargo_rows = []
for eid in EC:
    c = collections.Counter()
    for p in pro[eid]:
        if p["class"] != "in_element":
            continue
        if p["inherited"]:
            c["mobility_machinery(recombinase/IS)"] += 1; continue
        if not p["pf"]:
            c["no_Pfam_hypothetical"] += 1; continue
        if set(p["pf"]) & mobility_pf:
            c["mobility_machinery(recombinase/IS)"] += 1; continue
        cc = "other_Pfam_domain"
        for x in p["pf"]:
            if x.startswith("DUF") and len(p["pf"]) == 1:
                cc = "DUF_only"; break
            hit = next((lab for lab, rx in CARGO if re.search(rx, x)), None)
            if hit:
                cc = hit; break
        c[cc] += 1
    cargo_rows.append((eid, c))
cats = ["restriction_modification", "defense_other", "toxin_antitoxin", "metal_resistance_transport", "conjugation_phage_mobility_other",
        "regulator", "glycosyl_surface", "transport", "metabolism_other", "DUF_only", "other_Pfam_domain", "mobility_machinery(recombinase/IS)", "no_Pfam_hypothetical"]
with open(f"{P}/cargo.tsv", "w") as o:
    o.write("element_id\tsize_class\tclass_in_element\tn_proteins\t" + "\t".join(cats) + "\n")
    for eid, c in cargo_rows:
        o.write(f"{eid}\t{EC[eid]['size_class']}\t{EC[eid]['class_in_element']}\t{sum(c.values())}\t" + "\t".join(str(c.get(k, 0)) for k in cats) + "\n")
# proteins.tsv gets the machinery label (pfam rule or family propagation)
cols_p = list(prot[0].keys())
base = ["element", "protein", "start", "end", "strand", "class", "part", "aa_len", "partial", "pfam", "pfam_acc", "pfam_all", "superfamily", "family_source", "sf_pident", "sf_evalue", "sf_best_target"]
with open(f"{P}/proteins.tsv", "w") as o:
    o.write("\t".join(base + ["machinery_label", "machinery_label_source"]) + "\n")
    for p in prot:
        s_, t_, i_ = labels(p)
        lab = ";".join(x for x in (s_, "tyrosine_recombinase" if t_ else None, i_) if x)
        src = "pfam" if (p["pf"] and lab) else ("family_propagation" if p["inherited"] else "")
        o.write("\t".join([p[c] for c in base] + [lab, src]) + "\n")
print("done", len(rows), len(fp))
