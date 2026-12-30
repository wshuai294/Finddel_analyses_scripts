"""CPR element novelty, Q6: verdict table, one row per element group (batch EG / curated element / new CPRE of the elements >= 5 kb).

Per element (tool_recognition.tsv, recombinase_irve_scores.tsv, outside_cpr_hits.tsv, lsr_relatives.tsv) then per group:
  class A  "known class": a standard tool names a class AND the evidence is more than one weak marker:
      prophage_like   geNomad virus summary (default filters) with >= 1 virus hallmark gene
      plasmid_like    geNomad plasmid summary with >= 1 plasmid hallmark gene
      ICE / IME       ConjScan: a relaxase (MOB*) and >= 3 mating-pair / T4CP components with an integrase / recombinase (ICE);
                      relaxase + integrase without a T4SS (IME-like); or the original annotation's sv_class ICE_conjugative
      satellite       SatelliteFinder system or the module rule's satellite call (calls.tsv), whatever the family
      IS_transposon   the element's own sv_class IS_transposon, or an IS transposase (Pfam / ISFinder) and no other class and < 10 kb of non-IS
                      sequence is not computed: recorded as 'IS transposase present' in the basis column only when the element carries no other call
      tycheposon      a protein in a tycheposon clade (Hackl 2023 HMMs) passing the 0.5 x GA filter
  class B  "known machinery, unrecognised cargo": no class A call, but the element carries a recombinase of a known family (serine
      LSR Resolvase + Recombinase, small serine, tyrosine Phage_integrase) = the integration module is known, cargo / architecture not named
  class C  "recognised by no tool": no class A call, no recombinase of a known family.
      For class C the outside-CPR relative search (signature proteins; IMG/VR, IMG/PR at >= 3 proteins on one target at >= 50 % identity) is
      reported in the 'relatives_outside_CPR' column; it is a statement about the databases listed in the report, not about nature.
Weak signals (geNomad score >= 0.5 without summary entry, a single satellite-like marker, geNomad virus without hallmark) go to the basis column
but do not make class A.
usage: python novelty_verdict.py <novelty dir>
"""
import sys

import pandas as pd

ND = sys.argv[1]
CAT = "/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09"
T = pd.read_csv(f"{ND}/tool_recognition.tsv", sep="\t", low_memory=False)
E = pd.read_csv(f"{CAT}/elements.tsv", sep="\t", low_memory=False).set_index("element_id")
R = pd.read_csv(f"{ND}/recombinase_irve_scores.tsv", sep="\t")


def num(x):
    return pd.to_numeric(x, errors="coerce")


# signature superfamilies of the CPR cassette per element: hmmsearch of the SF002 / SF004 / SF006 / SF017 family HMMs (asm_search/sf_sig.hmm,
# built from the 54-element MSAs) on the element proteins, E <= 1e-5 (work/sig_sf.tbl, run by hand, command in the report)
sig = {}
try:
    for line in open(f"{ND}/work/sig_sf.tbl"):
        if line[0] != "#":
            f = line.split()
            sig.setdefault(f[0].rsplit("_", 1)[0], set()).add(f[2])
except FileNotFoundError:
    pass
rows = []
for _, t in T.iterrows():
    el = t.element_id
    basis, classes = [], []
    vh = num(t.get("gn_virus_n_hallmarks"))
    ph = num(t.get("gn_plasmid_n_hallmarks"))
    if t.rec_geNomad_virus == 1:
        if vh >= 1:
            classes.append("prophage_like")
            basis.append(f"geNomad virus {t.gn_virus_score} hallmarks {int(vh)}")
        else:
            basis.append(f"weak: geNomad virus {t.gn_virus_score} no hallmark")
    if t.rec_geNomad_plasmid == 1:
        if ph >= 1:
            classes.append("plasmid_like")
            basis.append(f"geNomad plasmid {t.gn_plasmid_score} hallmarks {int(ph)}")
        else:
            basis.append(f"weak: geNomad plasmid {t.gn_plasmid_score} no hallmark")
    if t.rec_geNomad_any == 0 and t.rec_geNomad_permissive == 1:
        basis.append(f"weak: geNomad score v{t.gn_virus_score}/p{t.gn_plasmid_score} below the default filters")
    has_int = (t.n_LSR + t.n_serine_other + t.n_tyrosine) > 0
    if t.n_relaxase_conjscan > 0 and t.n_t4ss_conjscan >= 3 and has_int:
        classes.append("ICE")
        basis.append(f"ConjScan relaxase + {t.n_t4ss_conjscan} T4SS comp + integrase")
    elif t.n_relaxase_conjscan > 0 and has_int:
        classes.append("IME_like")
        basis.append("ConjScan relaxase + integrase, no T4SS")
    if str(t.sv_class_catalogue) == "ICE_conjugative":
        classes.append("ICE_like_T4SS")
        basis.append(f"original annotation sv_class ICE_conjugative: integrase + {t.get('orig_n_t4ss')} T4SS components, relaxase {t.get('orig_n_relaxase')} (none of the 180 has a relaxase)")
    # SatelliteFinder systems of 3-5 components and one-marker module calls are NOT a class: the satellite screen (satellites/2026-11-09) made no
    # satellite call on any CPR element >= 5 kb; the strong call (satellite / satellite_with_cargo / helper_composite) would be class A
    if t.rec_satellitefinder == 1:
        basis.append(f"weak: SatelliteFinder {t.sat_finder} (minimal system, no satellite call in the screen)")
    if t.rec_satellite_call == 1 and str(t.sat_call).startswith(("satellite_with", "satellite_helper", "satellite;")) or str(t.sat_call) == "satellite":
        classes.append("satellite")
        basis.append(f"satellite screen call {t.sat_call}")
    elif t.rec_satellite_call == 1:
        basis.append(f"weak: satellite module rule {t.sat_call} (one marker, unproven)")
    if str(t.sv_class_catalogue) == "IS_transposon":
        classes.append("IS_transposon")
        basis.append("original annotation sv_class IS_transposon")
    elif t.rec_IS == 1:
        basis.append(f"IS transposase present ({t.is_pfam}{';' + str(t.is_bakta_product) if str(t.is_bakta_product) not in ('', 'nan') else ''})")
    if t.rec_tycheposon == 1:
        classes.append("tycheposon")
    if str(t.sv_class_catalogue) == "prophage" and "prophage_like" not in classes:
        basis.append("original annotation sv_class prophage (not reproduced by the geNomad re-run)")
    rec_kind = []
    if t.n_LSR:
        rec_kind.append(f"LSR x{int(t.n_LSR)}")
    if t.n_serine_other:
        rec_kind.append(f"other serine x{int(t.n_serine_other)}")
    if t.n_tyrosine:
        rec_kind.append(f"tyrosine x{int(t.n_tyrosine)}")
    cls = sorted(set(classes))
    verdict = "A_known_class" if cls else ("B_known_machinery_unrecognised_cargo" if has_int else "C_recognised_by_no_tool")
    rel = []
    if t.get("rec_imgvr", 0) == 1:
        rel.append(f"IMG/VR v5 {t.get('imgvr_top_target_id50')} ({int(t.imgvr_top_target_nprot_id50)} prot >= 50 %)")
    if t.get("rec_imgpr", 0) == 1:
        rel.append(f"IMG/PR {t.get('imgpr_top_target_id50')} ({int(t.imgpr_top_target_nprot_id50)} prot >= 50 %)")
    grp = ("batch_EG:" + str(E.loc[el, "batch_EG"])) if pd.notna(E.loc[el, "batch_EG"]) else \
        ("curated:" + str(E.loc[el, "curated_element"])) if pd.notna(E.loc[el, "curated_element"]) else "new:" + el
    rows.append(dict(group=grp, element_id=el, length=t.length, n_genomes=t.n_genomes, environments=t.environments,
                     host_genera=t.host_genera, rep_type=t.rep_type, verdict=verdict, known_class=";".join(cls),
                     recombinases=";".join(rec_kind), signature_SFs=",".join(sorted(sig.get(el, []))), mobility_edge=E.loc[el, "mobility_edge"], loot=E.loc[el, "loot"],
                     integration_site=E.loc[el, "integration_site"], basis=" | ".join(basis), relatives_outside_CPR=" | ".join(rel)))
V = pd.DataFrame(rows)
# outside-CPR signature proteins of the 54-IE set: which element groups carry an SF with a non-CPR contig hit is added by the report
V.to_csv(f"{ND}/work/verdict_by_element.tsv", sep="\t", index=False)


def agg(g):
    order = ["A_known_class", "B_known_machinery_unrecognised_cargo", "C_recognised_by_no_tool"]
    v = sorted(set(g.verdict), key=order.index)[0]
    return pd.Series(dict(n_elements=len(g), elements=";".join(g.element_id), max_length=g.length.max(), min_length=g.length.min(),
                          n_genomes=g.n_genomes.max(), environments=";".join(sorted(set(";".join(g.environments.astype(str)).split(";")))),
                          host_genera=";".join(sorted(set(";".join(g.host_genera.fillna("").astype(str)).split(";")) - {""})),
                          verdict=v, known_class=";".join(sorted(set(";".join(g.known_class.fillna("")).split(";")) - {""})),
                          recombinases=";".join(sorted(set(";".join(g.recombinases.fillna("")).split(";")) - {""})),
                          signature_SFs=",".join(sorted(set(",".join(g.signature_SFs.fillna("")).split(",")) - {""})),
                          mobility_edge=";".join(sorted(set(g.mobility_edge.dropna().astype(str)))),
                          integration_site=";".join(sorted(set(g.integration_site.dropna().astype(str)))),
                          basis=" || ".join(b for b in g.basis.fillna("") if b),
                          relatives_outside_CPR=" || ".join(b for b in g.relatives_outside_CPR.fillna("") if b)))


G = V.groupby("group").apply(agg).reset_index()
G["group_type"] = G.group.str.split(":").str[0]
G.to_csv(f"{ND}/verdict.tsv", sep="\t", index=False)
print("elements:", len(V), " groups:", len(G))
print(V.verdict.value_counts().to_string())
print(G.groupby(["group_type", "verdict"]).size().unstack(fill_value=0).to_string())
print(V.known_class.value_counts().to_string())
