"""Source data of the figure cpr_ie_families (Finddel/bench/plot_cpr_ie_families.py).
Raw points = one row per (element, superfamily) membership for the superfamilies in >= 3 element groups, with the
element group, host lineage, host order, sample and the superfamily's functional category (assigned below from its Pfam 36 /
HHpred annotation in master_superfamilies.tsv; written explicitly so the call is auditable).
-> <OUT>/cpr_ie_families_source_data.csv (+ _superfamilies.csv: the per-SF table drawn in panel b).
usage: OUT=<dir> python fig_data.py"""
import os, pandas as pd
OUT = os.environ.get("OUT", "/groups/banfield/projects/multienv/findel/bench/figures/cpr_ie_families"); os.makedirs(OUT, exist_ok=True)
CAT = {  # superfamily -> category (evidence in master_superfamilies.tsv: pfam / hhpred_hit)
    "SF001": "recombinase", "SF011": "recombinase", "SF029": "recombinase",                      # Resolvase / Recombinase; A118 integrase
    "SF002": "RDF / regulator", "SF003": "RDF / regulator", "SF008": "RDF / regulator",         # TorI-like RDF; Cro/C1 HTH; HTH
    "SF015": "RDF / regulator", "SF017": "RDF / regulator", "SF018": "RDF / regulator",         # XRE (ImmR); AtxA-like; ArsR
    "SF023": "unknown", "SF028": "RDF / regulator", "SF014": "RDF / regulator",                # SWIM / zinc ribbon (AFDB); response regulator; ImmA
    "SF005": "transposase / RT", "SF007": "transposase / RT", "SF024": "transposase / RT",                   # Y1_Tnp IS200; rve; DGR RT (foldseek TM 0.81 to 8ubb)
    "SF009": "DNA modification / defense", "SF012": "DNA modification / defense", "SF020": "DNA modification / defense",
    "SF021": "DNA modification / defense",                                                     # Apea-like HEPN (full-AFDB foldseek TM 0.92)
    "SF019": "phage / replication / transfer", "SF031": "phage / replication / transfer", "SF032": "phage / replication / transfer",
    "SF016": "phage / replication / transfer", "SF030": "phage / replication / transfer",       # terminase; helicase; Rep; Replic_Relax; VirD4
    "SF010": "transport / surface", "SF013": "transport / surface", "SF026": "transport / surface", "SF027": "transport / surface",
    "SF004": "unknown", "SF006": "unknown", "SF022": "unknown", "SF025": "unknown"}
LABEL = {  # short display names (Pfam 36 / HHpred / foldseek evidence, master_superfamilies.tsv; "?" = weak annotation)
    "SF001": "serine recombinase", "SF011": "resolvase", "SF029": "LSR-like integrase", "SF002": "RDF (TorI-like HTH)",
    "SF003": "Cro/C1 HTH", "SF008": "HTH", "SF015": "XRE (ImmR-like)", "SF017": "AtxA-like regulator?", "SF018": "ArsR HTH",
    "SF023": "zinc ribbon (SWIM-like)?", "SF028": "response regulator", "SF014": "ImmA/IrrE protease", "SF005": "IS200 TnpA",
    "SF007": "DDE transposase (rve)", "SF024": "DGR RT", "SF009": "N6 MTase", "SF012": "N6 MTase + ParB", "SF020": "Cas4-like nuclease",
    "SF019": "terminase large", "SF031": "helicase", "SF032": "Rep (Phage_CRI)", "SF016": "Replic_Relax", "SF030": "VirD4 / TraG",
    "SF010": "ABC ATPase", "SF013": "fn3 / surface?", "SF026": "fn3 / surface?", "SF027": "MacB/FtsX permease",
    "SF004": "DUF5659", "SF006": "unknown 63 aa", "SF021": "Apea-like HEPN", "SF022": "unknown 61 aa", "SF025": "FGE-like (SUMF) fold"}
P = pd.read_csv("proteins_annotated.tsv", sep="\t"); E = pd.read_csv("elements.tsv", sep="\t").set_index("element")
M = pd.read_csv("master_superfamilies.tsv", sep="\t").set_index("sf")
keep = M[M.n_element_groups >= 3].index
missing = set(keep) - set(CAT)
assert not missing, f"no category for {missing}"
R = P[P.superfamily_id.isin(keep)][["element", "protein", "superfamily_id", "aa_len"]].copy()
for c in ("element_group", "host_lineage", "host_order", "sample", "size_bp", "genome"): R[c] = R.element.map(E[c])
R["category"] = R.superfamily_id.map(CAT); R = R.rename(columns={"superfamily_id": "superfamily"})
# elements with no member of these superfamilies still get one row (superfamily = none) so every element group is drawn
z = E[~E.index.isin(R.element)].reset_index()
R = pd.concat([R, pd.DataFrame(dict(element=z.element, protein="", superfamily="none", aa_len="", element_group=z.element_group,
                                    host_lineage=z.host_lineage, host_order=z.host_order, sample=z["sample"], size_bp=z.size_bp,
                                    genome=z.genome, category=""))])
R.to_csv(f"{OUT}/cpr_ie_families_source_data.csv", index=False)
S = M.loc[keep, ["n_element_groups", "n_host_lineages", "n_host_orders", "median_aa", "pfam", "hhpred_prob", "hhpred_hit",
                 "uniprot_frac_hit", "uniprot_frac_cpr_best", "imgvr_frac_hit", "imgpr_frac_hit", "dark"]].copy()
S["category"] = S.index.map(CAT); S["label"] = S.index.map(LABEL)
S["cpr_restricted"] = S.uniprot_frac_cpr_best == 1.0; S.index.name = "superfamily"
S.to_csv(f"{OUT}/cpr_ie_families_source_data_superfamilies.csv")
print(f"{len(R)} memberships, {R.element.nunique()} elements, {R.element_group.nunique()} element groups, {len(S)} superfamilies -> {OUT}")
