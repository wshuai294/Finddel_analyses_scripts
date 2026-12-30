"""Phage-satellite screen, step 5: the call (plan 2026-11-09). Deterministic rules over the HMM tables; every
counter behind a call is written in the row. Size-independent: the unit judged is the SATELLITE MODULE = the chain of
marker genes (integrases, core markers, regulators) that starts at an integrase and continues while two consecutive
members are at most 10 genes apart (SatelliteFinder's inter_gene_max_space), not the whole element; virion genes
never join the chain and are counted inside the module plus a 5-gene margin (the PICI model's forbidden-gene
distance). So a module inside a large element (PICJI, satellite + helper composite, satellite with cargo) is found,
and a prophage adjacent to the module forbids it only when it sits within that margin.

Rubric (docs/DESIGN.md "Phage satellites"; de Sousa et al. 2023 NAR, Rossignol et al. 2026 bioRxiv):
  integrase        tyrosine (Phage_integrase PF00589) or serine (Resolvase PF00239 / Recombinase PF07508)
  core markers     alpA (Phage_AlpA PF05930), pri-rep (Prim-Pol PF09250, PriCT_1 PF08708, PriCT_2 PF08707, D5_N
                   PF08706, Pox_D5 = P4 alpha PF03288, AAA_25 PF13481 as in SatelliteFinder's PICI model), terS
                   (Terminase_2 PF03592, Terminase_4 PF05119, Phage_Nu1 PF07471, Phage_term_sma PF10668), P4 subversion
                   (Psu PF07455, Ogr_Delta PF04606, Phage_ASH PF10554, Sid = SatelliteFinder's custom profile),
                   capsid morphogenesis (Phage_capsid PF05065 / Phage_cap_E PF03864: SatelliteFinder's PICI model lists
                   them as accessory, cf-PICI makes its own capsid), toxin-antitoxin (ParE / ParD, PICJI's parDE)
  regulators       HTH_3 (stl) / HTH_17 (merR): reported, never counted (too common)
  virion (forbidden in a satellite module)  portal (Phage_portal PF04860, Phage_prot_Gp6, Portal_Gp20), head-tail
                   connector / adaptor (Phage_connect_1 PF05135, Phage_H_T_join PF05521, Head-tail_con), every tail
                   profile of SatelliteFinder's PICI model + Pfam names Phage_tail* / Sipho_tail / Tape_meas* /
                   Phage_TTP* / Phage_sheath* / Phage_tube* / Baseplate* / Phage_fiber* / Phage_base_V / Phage_GPD /
                   Phage_T7_tail / phage_tail_N / Phage_min_tail / HK97-gp10_like, every holin; TerL (Terminase_1 PF03354,
                   Terminase_3 PF04466, Terminase_6N/6C, Terminase_GpA PF05876, TerL_ATPase PF17289, DNA_pack_N) is
                   forbidden unless the cf-PICI pattern (capsid + TerL, no tail / portal)
  conjugation      T4SS / relaxase from annotate (n_t4ss, n_relaxase) or Pfam (CagE_TrbE_VirB, TrbL, T4SS-DNA_transf,
                   TraG_N, Relaxase, MobA_MobL, Mob_Pre, TrwC): a PICJI has none
Calls: satellite (integrase + >= 2 core marker categories in the module, 0 forbidden genes in the module),
  satellite_helper_composite (such a module plus a virion module elsewhere in the element),
  satellite_with_cargo (such a module inside an element > 2x the module span, remainder without virion genes),
  PICJI pattern = element > 20 kb, tyrosine integrase within 5 genes of an end, alpA + pri-rep, no virion, no
  conjugation module -> satellite (family PICJI-like), satellite_like_unproven (integrase + ONE core marker, no
  virion gene), none. Family by markers: P4-like (any P4 subversion marker), PICI (terS, or capsid morphogenesis +
  pri-rep), cf-PICI (capsid + TerL, no tail), PICJI-like (the pattern above), else "int+markers". SatelliteFinder's
  call (best_solution.tsv of each model) is one column: agreement raises confidence, silence changes nothing.
usage: python bench/satellite_screen/call_satellites.py [--root DIR]   (env finddel)
"""
import argparse, collections, csv, glob, os, re, sys

sys.path.insert(0, os.environ.get("FINDDEL_ROOT", "/home/shuaiw/Finddel"))
from finddel import satellite as SAT   # the module rule and the judgement (shared with `finddel annotate`)

ap = argparse.ArgumentParser()
ap.add_argument("--root", default="/groups/banfield/projects/multienv/findel/satellites/2026-11-09")
a = ap.parse_args()
S = a.root
E = f"{S}/elements"
MODELS = "/groups/banfield/projects/multienv/findel/db/satellite_finder/models/SatelliteFinder/definitions"

# ------------------------------------------------------------------ marker vocabulary (Pfam accession or name)
ACC = {  # accession (without version) -> category
    "PF00589": "int_tyr", "PF00239": "int_ser", "PF07508": "int_ser",
    "PF05930": "alpA", "PF09250": "prirep", "PF08708": "prirep", "PF08707": "prirep", "PF08706": "prirep",
    "PF03288": "prirep", "PF13481": "prirep",
    "PF03592": "terS", "PF05119": "terS", "PF07471": "terS", "PF10668": "terS",
    "PF07455": "psu", "PF04606": "ogr_delta", "PF10554": "ash",
    "PF05065": "capsid", "PF03864": "capsid",
    "PF05016": "ta", "PF03693": "ta", "PF01381": "regulator", "PF12728": "regulator",
    "PF04860": "portal", "PF05133": "portal", "PF05135": "headtail", "PF05521": "headtail",
    "PF03354": "terL", "PF04466": "terL", "PF03237": "terL", "PF17289": "terL", "PF05876": "terL",
}
NAME_RE = [  # Pfam / profile NAME patterns -> category (used when the accession is not in ACC)
    (re.compile(r"^(Phage_tail|Sipho_tail|Tape_meas|Phage_TTP|Phage_sheath|Phage_tube|Baseplate|Phage_fiber|Phage_base_V|"
                r"Phage_GPD|Phage_T7_tail|phage_tail_N|Phage_min_tail|HK97-gp10_like|Phage_T4_gp|Caudo_TAP|Phage_Mu_F|"
                r"Phage_GPO|Phage_GPL|Phage_gp53|Phage_Gp15|Phage_Gp19|tail_PF)", re.I), "tail"),
    (re.compile(r"^(Phage_holin|Holin_|holin_PF)", re.I), "holin"),
    (re.compile(r"^(Terminase_6|DNA_pack_N|Terminase_GpA|TerL_ATPase|Terminase_1$|Terminase_3)", re.I), "terL"),
    (re.compile(r"^(Phage_portal|Portal_Gp20|Phage_prot_Gp6)", re.I), "portal"),
    (re.compile(r"^(Head-tail_con|Phage_connect|Phage_H_T_join|HT_adapt|HT_connect)", re.I), "headtail"),
    (re.compile(r"^(Int_Tyr|PLE_Integrase)", re.I), "int_tyr"), (re.compile(r"^Int_Ser", re.I), "int_ser"),
    (re.compile(r"^sid$", re.I), "sid"), (re.compile(r"^(Psu|Psu_PF)", re.I), "psu"),
    (re.compile(r"^(Delta_PF|Ogr_Delta)", re.I), "ogr_delta"), (re.compile(r"^(Ash_PF|Phage_ASH)", re.I), "ash"),
    (re.compile(r"^(alpA|Phage_AlpA)", re.I), "alpA"),
    (re.compile(r"^(alpha_PF|Pox_D5|PrimPol|Prim-Pol|PriCT|d5N|D5_N|ATPfam)", re.I), "prirep"),
    (re.compile(r"^(Term2|terS|Term_pnu|Term_PT|Terminase_2|Terminase_4|Phage_Nu1|Phage_term_sma)", re.I), "terS"),
    (re.compile(r"^(Capsid_PF|CapsidPE|Phage_capsid|Phage_cap_E)", re.I), "capsid"),
    (re.compile(r"^(merR_PF|stl_PF|HTH_3$|HTH_17$)", re.I), "regulator"),
    (re.compile(r"^(ParE_toxin|ParD_antitoxin|RelE|RelB|HigB|HigA|YafQ|Txe_YoeB|PhdYeFM|MazE|MazF|VapB|VapC|HicA|HicB|YcfA)", re.I), "ta"),
    (re.compile(r"^(CagE_TrbE_VirB|TrbL|T4SS-DNA_transf|TraG_N|VirB8|VirB9|VirB3|TrbI|VirB6|TrbC|T4SS_pilin)", re.I), "t4ss"),
    (re.compile(r"^(Relaxase|MobA_MobL|Mob_Pre|TrwC|MobC|Mob_Pre_C)", re.I), "relaxase"),
    (re.compile(r"^PLE_", re.I), "ple"),
]
CORE, STRONG, VIRION_FORBIDDEN = SAT.CORE, SAT.STRONG, SAT.VIRION_FORBIDDEN
WEAK_PRIREP = {"PF13481", "ATPfam_PF13481.9", "AAA_25"}                               # an AAA ATPase alone is not a primase


def category(name, acc):
    acc0 = (acc or "").split(".")[0]
    if acc0 in ACC:
        return ACC[acc0]
    for rx, cat in NAME_RE:
        if rx.search(name):
            return cat
    return None


# ------------------------------------------------------------------ inputs
def read_domtbl(path, coverage=0.0, ievalue=None):
    """protein -> {category: [profile names]}; a hit counts when i-evalue <= ievalue (if given) and the aligned part
    of the profile covers >= coverage of it."""
    hits = collections.defaultdict(lambda: collections.defaultdict(set))
    raw = collections.defaultdict(set)
    if not os.path.exists(path):
        return hits, raw
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.split()
        if len(f) < 22:  # a line still being written (the SLURM job appends while we read)
            continue
        prot, qname, qacc, qlen = f[0], f[3], f[4], int(f[5])
        iev, hfrom, hto = float(f[12]), int(f[15]), int(f[16])
        if ievalue is not None and iev > ievalue:
            continue
        if (hto - hfrom + 1) / qlen < coverage:
            continue
        raw[prot].add(qname)
        cat = category(qname, qacc)
        if cat:
            hits[prot][cat].add(qname)
    return hits, raw


def read_satellitefinder():
    """element -> {model: n genes} from best_solution.tsv of each model folder."""
    out = collections.defaultdict(dict)
    for p in glob.glob(f"{S}/satellitefinder/*/best_solution.tsv"):
        model = p.split("/")[-2]
        for line in open(p):
            if line[0] == "#" or line.startswith("replicon"):
                continue
            f = line.rstrip("\n").split("\t")
            out[f[0]][model] = out[f[0]].get(model, 0) + 1
    return out


def main():
    elements = list(csv.DictReader(open(f"{E}/elements.tsv"), delimiter="\t"))
    prots = collections.defaultdict(list)
    for r in csv.DictReader(open(f"{E}/proteins.tsv"), delimiter="\t"):
        prots[r["element"]].append(r)
    pf, pf_raw = read_domtbl(f"{S}/hmm/pfam36.domtbl")                       # GA cut-offs applied at search
    sf, sf_raw = read_domtbl(f"{S}/hmm/satprofiles.domtbl", coverage=0.4, ievalue=0.01)  # SatelliteFinder's filter
    sfcalls = read_satellitefinder()
    struct = collections.defaultdict(set)   # step 4b: fold-level categories of the curated CPR elements
    if os.path.exists(f"{S}/struct_markers.tsv"):
        for r in csv.DictReader(open(f"{S}/struct_markers.tsv"), delimiter="\t"):
            struct[r["protein"]].add(r["category"])
    out_rows, module_rows = [], []
    for el in elements:
        eid = el["element"]
        genes = sorted(prots[eid], key=lambda r: int(r["start"]))
        cats = []  # per gene: set of categories
        for g in genes:
            c = set(pf[g["protein"]].keys()) | set(sf[g["protein"]].keys()) | struct.get(g["protein"], set())
            raw = pf_raw.get(g["protein"], set()) | sf_raw.get(g["protein"], set())
            if "prirep" in c and not (raw - WEAK_PRIREP) & {n for n in raw if n.startswith(("Prim-Pol", "PrimPol", "PriCT", "D5_N", "d5N", "Pox_D5", "alpha_PF", "DnaG", "Toprim"))} \
                    and not struct.get(g["protein"], set()) & {"prirep"}:
                c.discard("prirep"); c.add("prirep_weak")   # AAA_25 / ATPfam only: SatelliteFinder accepts it, we do not alone
            if any(n.startswith("Toprim") for n in raw) and ("zf-CHC2" in raw or "DnaG_DnaB_bind" in raw or "DnaB_bind" in raw):
                c.add("prirep")  # a DnaG-type primase (Toprim + zinc finger / DnaB-binding domain), PICJI's "DNA primase"
            # bakta product strings as a fallback: satellite.product_categories (the same regexes as annotate)
            c |= SAT.product_categories(g["product"] or "")
            if "int_ser" in c:
                c.discard("int_tyr")
            cats.append(c)
        n = len(genes)
        count = lambda idx, cat: sum(1 for i in idx if cat in cats[i])
        # the modules: one per integrase gene
        int_idx = [i for i in range(n) if cats[i] & {"int_tyr", "int_ser"}]
        best = None
        # the module and the judgement are finddel/satellite.py's (shared with `finddel annotate`, class
        # phage_satellite, 2026-11-09); the screen keeps only its own category derivation above
        allidx = list(range(n))
        el_t4ss = count(allidx, "t4ss") + (int(el["n_t4ss"] or 0) if el["n_t4ss"] else 0)
        el_relax = count(allidx, "relaxase") + (int(el["n_relaxase"] or 0) if el["n_relaxase"] else 0)
        size = int(el["size"])
        m = SAT.satellite_module(cats, [(int(g["start"]), int(g["end"])) for g in genes])
        el_forb = sum(count(allidx, c) for c in VIRION_FORBIDDEN)
        el_terl, el_caps = count(allidx, "terL"), count(allidx, "capsid")
        call, family, conf, notes = "none", "", "", []
        best = None
        if m is not None:
            mdict = dict(int_gene=genes[m.anchor]["protein"], int_type=m.anchor_type, span=m.span,
                         idx=list(range(m.lo, m.hi + 1)), core=set(m.core), n_core=m.n_core, forbidden=m.forbidden,
                         terL=m.terL, capsid=m.capsid, cfpici=m.cfpici, regulators=m.regulators, ta=m.ta)
            module_rows.append((eid, mdict))
            best = (None, mdict)
            j = SAT.judge_module(m, seq_len=size, n_relaxase=el_relax, n_t4ss=el_t4ss)
            family = j.family
            if j.satellite:
                call = "satellite_helper_composite" if j.composite else ("satellite_with_cargo" if j.cargo else "satellite")
                conf = j.confidence
                notes.extend(j.notes)
            elif m.n_core == 1 and j.refused == "one core marker only":
                call = "satellite_like_unproven"
            elif j.refused and m.n_core >= 1:
                notes.append(f"module refused: {j.refused}")
        sfc = ";".join(f"{k}:{v}" for k, v in sorted(sfcalls.get(eid, {}).items()))
        if sfc and call == "none":
            notes.append("SatelliteFinder calls a system but the module rule does not: read by hand")
        m = best[1] if best else None
        out_rows.append({**{k: el[k] for k in ("element", "set", "genome_id", "sample", "lineage", "sv_id", "svtype", "contig",
                                                "pos", "end", "size", "af", "support", "filter", "sv_class", "mobility_edge",
                                                "n_trna", "rna_products", "cluster", "cluster_size", "cluster_carriers", "flag")},
                         "call": call, "family": family, "confidence": conf, "satellitefinder": sfc,
                         "n_proteins": n, "n_integrase": len(int_idx),
                         "module_int": m["int_gene"] if m else "", "module_int_type": m["int_type"] if m else "",
                         "module_span": f"{m['span'][0]}-{m['span'][1]}" if m else "", "module_n_genes": len(m["idx"]) if m else 0,
                         "module_core": ";".join(sorted(m["core"])) if m else "", "module_n_core": m["n_core"] if m else 0,
                         "module_virion_forbidden": m["forbidden"] if m else "", "module_terL": m["terL"] if m else "",
                         "module_capsid": m["capsid"] if m else "", "module_regulators": m["regulators"] if m else "",
                         "element_virion_forbidden": el_forb, "element_terL": el_terl, "element_capsid": el_caps,
                         "element_t4ss": el_t4ss, "element_relaxase": el_relax,
                         "marker_genes": ";".join(f"{g['protein']}:{'/'.join(sorted(c))}" for g, c in zip(genes, cats) if c),
                         "notes": "; ".join(notes)})
    cols = list(out_rows[0].keys())
    with open(f"{S}/calls.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    with open(f"{S}/modules.tsv", "w") as fh:
        fh.write("element\tint_gene\tint_type\tspan\tn_genes\tcore\tforbidden\tterL\tcapsid\tregulators\tta\n")
        for eid, m in module_rows:
            fh.write(f"{eid}\t{m['int_gene']}\t{m['int_type']}\t{m['span'][0]}-{m['span'][1]}\t{len(m['idx'])}\t"
                     f"{';'.join(sorted(m['core']))}\t{m['forbidden']}\t{m['terL']}\t{m['capsid']}\t{m['regulators']}\t{m['ta']}\n")
    tab = collections.Counter((r["set"], r["call"]) for r in out_rows)
    sets = sorted({r["set"] for r in out_rows})
    calls = ["satellite", "satellite_helper_composite", "satellite_with_cargo", "satellite_like_unproven", "none"]
    print("set\t" + "\t".join(calls))
    for s in sets:
        print(s + "\t" + "\t".join(str(tab.get((s, c), 0)) for c in calls))
    fam = collections.Counter((r["family"]) for r in out_rows if r["call"].startswith("satellite") and r["call"] != "satellite_like_unproven")
    print("families among satellite calls:", dict(fam))


if __name__ == "__main__":
    main()
