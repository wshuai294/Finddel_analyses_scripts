"""Shared loaders and the Pfam-based machinery rules for the pattern analysis (step 2a)."""
import csv, collections, re
CAT = "/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09"
P = f"{CAT}/pattern"

def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))

SIZE_BINS = [("1-2 kb", 2000), ("2-5 kb", 5000), ("5-10 kb", 10000), ("10-20 kb", 20000), ("20-50 kb", 50000), ("> 50 kb", 10**12)]
def size_class(n):
    return next(k for k, t in SIZE_BINS if n < t)

# ---- mobility machinery from the Pfam 36 domain set of one protein
SSR_DOM = {"Resolvase", "Recombinase", "Zn_ribbon_recom"}
TYR_DOM = {"Phage_integrase", "Phage_int_SAM_1", "Phage_int_SAM_4", "Phage_int_SAM_5", "Arm-DNA-bind_3", "Phage_int_SAM_3", "Arm-DNA-bind_1"}
IS_MAP = [   # (Pfam name, IS family label); first match in list order wins per protein
    ("Y1_Tnp", "IS200/IS605 (Y1_Tnp)"), ("DEDD_Tnp_IS110", "IS110"), ("Transposase_20", "IS110"),
    ("DDE_Tnp_IS240", "IS6 (DDE_Tnp_IS240)"), ("Transposase_mut", "IS256"), ("DDE_Tnp_IS1595", "IS1595"),
    ("Zn_Tnp_IS1595", "IS1595"), ("DDE_Tnp_ISL3", "ISL3"), ("HTH_Tnp_ISL3", "ISL3"), ("DDE_Tnp_IS66", "IS66"),
    ("DDE_Tnp_IS66_C", "IS66"), ("TnpB_IS66", "IS66"), ("LZ_Tnp_IS66", "IS66"), ("DDE_3", "IS630"), ("HTH_Tnp_IS630", "IS630"),
    ("DDE_Tnp_Tn3", "Tn3"), ("IstB_IS21", "IS21"), ("LZ_Tnp_IS481", "IS481"), ("DDE_Tnp_IS30", "IS30"),
    ("DDE_Tnp_2", "ISC1217-type (DDE_Tnp_2)"), ("DDE_Tnp_1", "IS4/IS5 group (DDE_Tnp_1)"), ("DDE_Tnp_1_2", "IS4/IS5 group (DDE_Tnp_1)"),
    ("DDE_Tnp_1_3", "IS4/IS5 group (DDE_Tnp_1)"), ("DDE_Tnp_1_4", "IS4/IS5 group (DDE_Tnp_1)"), ("DDE_Tnp_1_5", "IS4/IS5 group (DDE_Tnp_1)"),
    ("DDE_Tnp_1_6", "IS4/IS5 group (DDE_Tnp_1)"), ("DDE_Tnp_1_7", "IS4/IS5 group (DDE_Tnp_1)"), ("DDE_Tnp_4", "DDE_Tnp_4/DDE_5 (IS1182/IS701-like)"),
    ("DDE_5", "DDE_Tnp_4/DDE_5 (IS1182/IS701-like)"), ("DUF772", "DUF772/DUF4096 (IS4-like)"), ("DUF4096", "DUF772/DUF4096 (IS4-like)"),
    ("DDE_Tnp_IS1", "IS1"), ("HTH_Tnp_IS1", "IS1"),
]
IS3_HTH = {"HTH_Tnp_1", "HTH_38", "HTH_21", "HTH_23", "HTH_28", "HTH_29", "HTH_Tnp_1_2", "HTH_32"}
RVE = {"rve", "rve_2", "rve_3"}
OTHER_MOB = [  # (label, regex on Pfam names)
    ("conjugation_T4SS_relaxase", r"^(T4SS|TraG|P-loop_TraG|TraC_F_IV|Replic_Relax|T4SS-DNA_transf|Tra[A-Z]|MobA|Relaxase|VirB|VirD|Trb|CtnDOT)"),
    ("phage_virion_terminase", r"^(Terminase|Phage_(?!int)|Portal|Capsid|Tail|Peptidase_S78|Baseplate|Phage-tail|Head|Gp)"),
    ("reverse_transcriptase_DGR_retron_GII", r"^RVT_"),
]

def classify_protein(pf, aa):
    """Return (ssr_type, tyr, is_fam) for one protein (pf = list of Pfam names)."""
    s = set(pf)
    ssr = None
    if (s & {"Recombinase"}) or ("Zn_ribbon_recom" in s and "Resolvase" in s) or ("Resolvase" in s and aa >= 350):
        ssr = "LSR" if (("Recombinase" in s and "Resolvase" in s) or aa >= 350) else "LSR_fragment"
    elif ("Zn_ribbon_recom" in s):
        ssr = "LSR_fragment"
    elif "Resolvase" in s:
        ssr = "small_SR"
    tyr = bool(s & TYR_DOM)
    isf = None
    for n, lab in IS_MAP:
        if n in s:
            isf = lab; break
    if isf is None and (s & RVE):
        isf = "IS3/IS481/IS21-like (rve)" if not (s & IS3_HTH) else "IS3 (rve + HTH)"
    elif isf is None and (s & IS3_HTH) and ("Y1_Tnp" not in s) and False:
        pass
    return ssr, tyr, isf

def lineages(cat_rows):
    """Lineage sets of an element from its catalogue records: genus level (fallback family, then order) and order level."""
    g, o = set(), set()
    for r in cat_rows:
        if r["source"].startswith("curated"):
            grp = "Saccharibacteria_B" if r["host_group"] == "Sacchari_B" else "Saccharibacteria_A"
            g.add(grp); o.add("o__Saccharibacterales")
        else:
            gen = r["tax_genus"] if r["tax_genus"] not in ("", "?") else ""
            fam = r["tax_family"]; od = r["tax_order"]
            g.add(gen or (("f:" + fam) if fam else (("o:" + od) if od else "unclassified:" + r["genome_id"])))
            o.add(od or ("unclassified:" + r["genome_id"]))
    return g, o
