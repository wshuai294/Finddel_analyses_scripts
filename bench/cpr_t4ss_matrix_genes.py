#!/home/shuaiw/miniconda3/envs/sv_bench/bin/python
"""The eight conjugation genes of the T4SS matrix of the CPR LSR elements (shuai 2026-11-20: the genes MOB, B2, B6, prgI, trsD,
B4, B1, D4), one row per LSR element, for bench/plot_fig_cpr_t4ss_matrix.R (panel b of the CPR LSR profile figure).

The gene names follow the legend of shuai's slide (2026-11-20: "be careful about the gene name, B6 can also contains Trbl-type"):
  MOB  = relaxase: a MOB relaxase (CONJScan MOB*, a Pfam relaxase family), a relaxase-family homolog (Pfam Replic_Relax alone), or a
         relaxase recovered by family alignment: a protein without such a hit that aligns over its whole length with a relaxase gene
         of another LSR element (phmmer, E <= 1e-10, >= 0.8 of both proteins aligned; column MOB_alignment)
  B2   = VirB2, pilin (TrbC-type): CONJScan T_virB2, Pfam TrbC, or Pfam T4SS_pilin alone
  B6   = VirB6, inner-membrane channel (TrbL-type): CONJScan T_virB6 or a Pfam TrbL family
  prgI = PrgI / VirB3-like: Pfam PrgI (PF12666) or VirB3, or CONJScan T_virB3
  trsD = trsD / prgF / orf17a, the MPF_FATA accessory genes: CONJScan FATA_trsD or Pfam TraC_F_IV, CONJScan FA_orf17a, FATA_prgF
  B4   = VirB4 ATPase;  D4 = VirD4 / T4CP
  B1   = VirB1-like peptidoglycan hydrolase (CHAP / M23): Pfam CHAP (PF05257) or Peptidase_M23 (PF01551), or CONJScan T_virB1,
         FATA_trsG, FATA_prgK. These domains are not specific to conjugation, so the gene counts only when it stands in the T4SS
         locus: at most LOCUS_GAP genes from a T4SS gene of the element (the locus rule of bench/cpr_t4ss_lsr.py, GAP = 10).
A gene that stands in the locus but falls just under a calling threshold is rescued (see "Rescue inside the locus" in the code; column
rescued_genes). MOB, B2, B4, D4 and the first evidence of B6 and trsD are the gene kinds of bench/fig_cpr_lsr_profile_data.py
(profile_carry_elements.csv: has_relaxase / has_relaxase_like, has_virb2 / has_pilin_like, has_virb4, has_t4cp, has_virb6 + has_trbl,
has_trsd + has_fa_orf17a). The others are searched here (Pfam 36 at --cut_ga; CONJScan >= the profile's GA and profile coverage >= 0.5,
the rule of bench/cpr_t4ss_lsr.py search()) in the in-element proteins of the element's chosen record (element_rep)
(cpr_t4ss_lsr work/element_proteins.faa, protein id = <rec>_<nnn>), the record the gene kinds come from. The extra Pfam families are
NOT added to PF_NAMES of bench/cpr_t4ss_lsr.py: there every CHAP / M23 gene would become a mating-pair-formation gene and move
has_any_t4ss; an element whose only gene of the eight is searched here is not a T4SS element (their number is printed).

system (shuai 2026-11-20, third form: "only these with all genes (except for MOB) should be self-sufficient, otherwise machine-less"):
self-sufficient = every gene of the machine is there, B2, B6, prgI, trsD, B1, B4 and D4 (a weak cell counts); MOB is not asked.
machine-less = any other element that holds a T4SS gene. (First form: MOB + D4 + B4 + at least one MPF gene.)

Writes into <fig dir>/t4ss_matrix:
  t4ss_matrix_genes.csv        all LSR elements; the eight 0/1 columns, n_genes, system, the gene kinds behind MOB / B6 / trsD, and the searched proteins as
                               "protein[evidence(bit score)]"
  t4ss_matrix_source_data.csv  the drawn elements (those with a T4SS gene) in the order of the figure, with the GTDB taxonomy of the
                               genome (release genomes.tsv): by class (Saccharimonadia and Microgenomatia first, shuai 2026-11-20:
                               "把sacchari 和 microgeno 放在前面", the others by name), inside a class the self-sufficient elements first, then by the
                               number of genes, then order, family, genus, genome, record
usage: python bench/cpr_t4ss_matrix_genes.py [fig dir] [cpr_t4ss_lsr dir] [release dir]
"""
import hashlib
import collections
import json
import os
import re
import subprocess
import sys

import pandas as pd

F = "/groups/banfield/projects/multienv/findel"
D = sys.argv[1] if len(sys.argv) > 1 else f"{F}/bench/figures/fig_cpr_lsr_profile_2026-11-20"
T4 = sys.argv[2] if len(sys.argv) > 2 else f"{F}/cpr_t4ss_lsr/2026-11-16"
PFAM, BAK = "/shared/db/pfam/36/Pfam-A.hmm", "/home/shuaiw/miniconda3/envs/bakta_env/bin"
REL = sys.argv[3] if len(sys.argv) > 3 else f"{F}/release/complete_indels_2026-11-20"
OUT = f"{D}/t4ss_matrix"
GENES = ["MOB", "B2", "B6", "prgI", "trsD", "B4", "B1", "D4"]
MPF = ["B2", "B6", "prgI", "trsD", "B1"]
PF_GENE = {"PrgI": "prgI", "VirB3": "prgI", "CHAP": "B1", "Peptidase_M23": "B1"}
CJ_GENE = {"T_virB3": "prgI", "T_virB1": "B1", "FATA_trsG": "B1", "FATA_prgK": "B1", "FATA_prgF": "trsD"}
SEARCHED = ["prgI", "B1", "trsD", "B2", "B6"]
# rescue inside the locus: profiles whose hit below the calling threshold names a gene next to a called T4SS gene
SUB_PF = {"TrbC": "B2", "TrbL": "B6", "TrbL_2": "B6", "TrbL_3": "B6", "TrbL_4": "B6", "TrbL_5": "B6", "PrgI": "prgI", "VirB3": "prgI", "TraC_F_IV": "trsD"}
SUB_CJ = {"T_virB2": "B2", "T_virB6": "B6", "T_virB3": "prgI", "FATA_trsD": "trsD", "FA_orf17a": "trsD", "FATA_prgF": "trsD"}
RESCUE_GAP = 3                            # genes between the rescued gene and the nearest called T4SS gene
LOCUS_GAP = 10                            # B1: genes between the hydrolase gene and the nearest T4SS gene of the element
os.makedirs(f"{OUT}/work", exist_ok=True)
# the fixed database size of the E-value searches (SEARCH_Z of bench/cpr_t4ss_lsr.py, where the mechanism is named): the one
# the element search of T4 was run with, so that no call depends on which other proteins are in the searched set
Z = str(json.load(open(f"{T4}/summary.json"))["search_z"])

def made_from(out, *inputs):
    """True when `out` exists and was made from these inputs (paths are read, other strings taken as they are): the key
    stands in `out`.key. A work folder made for another record set or another option is searched again, not reused
    (2026-12-28: the element set went from the cluster seeds to the chosen records, and the E-value searches got -Z)."""
    h = hashlib.sha1()
    for x in inputs:
        h.update(open(x, "rb").read() if os.path.exists(x) else x.encode())
    made_from.key = h.hexdigest()
    return os.path.exists(out) and os.path.exists(out + ".key") and open(out + ".key").read().strip() == made_from.key


def mark(out):
    open(out + ".key", "w").write(made_from.key + "\n")


EP = f"{T4}/work/element_proteins.faa"      # the proteins of the chosen records (bench/cpr_t4ss_lsr.py)
hmm, dom = f"{OUT}/work/pfam_matrix.hmm", f"{OUT}/work/elements_pfam_matrix.domtbl"
if not made_from(dom, EP, " ".join(PF_GENE)):
    open(f"{OUT}/work/pfam_matrix.names", "w").write("\n".join(PF_GENE) + "\n")
    with open(hmm, "w") as o:
        subprocess.run([f"{BAK}/hmmfetch", "-f", PFAM, f"{OUT}/work/pfam_matrix.names"], check=True, stdout=o)
    subprocess.run([f"{BAK}/hmmsearch", "--cut_ga", "--cpu", "4", "--domtblout", dom + ".tmp", "-o", "/dev/null", hmm,
                    f"{T4}/work/element_proteins.faa"], check=True)
    os.rename(dom + ".tmp", dom)
    mark(dom)

ev = {g: collections.defaultdict(dict) for g in SEARCHED}      # gene -> protein -> {evidence: score}
for line in open(dom):
    if line[0] != "#":
        f = line.split()
        d = ev[PF_GENE[f[3]]][f[0]]
        d[f"Pfam:{f[3]}"] = max(d.get(f"Pfam:{f[3]}", 0.0), float(f[7]))
GA, nm = {}, None
for line in open(f"{T4}/work/conjscan.hmm"):
    if line.startswith("NAME"):
        nm = line.split()[1]
    elif line.startswith("GA"):
        GA[nm] = float(line.split()[1])
assert set(CJ_GENE) <= set(GA), set(CJ_GENE) - set(GA)
cov, sc = collections.defaultdict(float), {}
for line in open(f"{T4}/elements_conjscan.domtbl"):
    if line[0] != "#":
        f = line.split()
        if f[3] in CJ_GENE and float(f[7]) >= GA[f[3]]:
            cov[(f[0], f[3])] = max(cov[(f[0], f[3])], (int(f[16]) - int(f[15]) + 1) / int(f[5]))
            sc[(f[0], f[3])] = float(f[7])
for (p, k), c in cov.items():
    if c >= 0.5:
        ev[CJ_GENE[k]][p][f"CONJScan:{k}"] = sc[(p, k)]

# the T4SS genes of every record (cpr_t4ss_lsr elements_t4ss.tsv, "protein[evidence]" joined by ";" between proteins): the locus of B1
t4 = pd.read_csv(f"{T4}/elements_t4ss.tsv", sep="\t", low_memory=False)
t4pos = {r.rec: [int(p.rsplit("_", 1)[1]) for p, _e in re.findall(r"([^;\[\]]+)\[([^\]]*)\]", r.t4ss_genes)] for r in t4.itertuples() if isinstance(r.t4ss_genes, str)}
far = {}
for p in list(ev["B1"]):
    rec, n = p.rsplit("_", 1)
    dist = min([abs(int(n) - x) for x in t4pos.get(rec, []) if x != int(n)], default=None)
    if dist is None or dist > LOCUS_GAP:
        far[p] = (dist, ev["B1"].pop(p))

# Rescue inside the locus. Mechanism of the genes missed above (shuai 2026-11-20: "你的注释和图里的不一致，比如prgI"): the CPR genes are
# divergent and a few fall just under a calling threshold although they stand in the conserved locus, e.g. R01589_028 (Pfam PrgI
# 26.2 bits, GA 27), R23108_032 (CONJScan FATA_trsD 28.6, GA 29), R23108_034 (CONJScan T_virB6 above GA but cut into four domains, the
# longest covering 0.46 of the profile, the rule asks 0.5). A protein that is no called T4SS gene (a Pfam T4SS_pilin hit alone is
# no call: VirB2 and VirB6 genes both carry the domain) and has a hit of E <= 1e-3 to a profile of SUB_PF / SUB_CJ counts as that gene
# when it stands at most RESCUE_GAP genes from a called T4SS gene of the element; the best-scoring profile names it.
rdom = f"{OUT}/work/elements_pfam_rescue.domtbl"
if not made_from(rdom, EP, " ".join(SUB_PF), Z):
    open(f"{OUT}/work/pfam_rescue.names", "w").write("\n".join(SUB_PF) + "\n")
    with open(f"{OUT}/work/pfam_rescue.hmm", "w") as o:
        subprocess.run([f"{BAK}/hmmfetch", "-f", PFAM, f"{OUT}/work/pfam_rescue.names"], check=True, stdout=o)
    subprocess.run([f"{BAK}/hmmsearch", "-E", "1e-3", "-Z", Z, "--cpu", "4", "--domtblout", rdom + ".tmp", "-o", "/dev/null", f"{OUT}/work/pfam_rescue.hmm",
                    f"{T4}/work/element_proteins.faa"], check=True)
    os.rename(rdom + ".tmp", rdom)
    mark(rdom)
sub = collections.defaultdict(dict)          # protein -> {(evidence, gene): full-sequence score}
for path, names, tag in ((rdom, SUB_PF, "Pfam"), (f"{T4}/elements_conjscan.domtbl", SUB_CJ, "CONJScan")):
    for line in open(path):
        if line[0] != "#":
            f = line.split()
            if f[3] in names and float(f[6]) <= 1e-3:
                sub[f[0]][(f"{tag}:{f[3]}", names[f[3]])] = float(f[7])
called = {p for r in t4.itertuples() if isinstance(r.t4ss_genes, str) for p, e in re.findall(r"([^;\[\]]+)\[([^\]]*)\]", r.t4ss_genes)
          if not all(x.startswith("Pfam:T4SS_pilin(") for x in e.split(";"))} | {p for g in ev for p in ev[g]}
rescued = []
for p in sorted(sub):
    rec, n = p.rsplit("_", 1)
    if p in called or not any(0 < abs(int(n) - x) <= RESCUE_GAP for x in t4pos.get(rec, [])):
        continue
    (e, g), sc_ = max(sub[p].items(), key=lambda x: x[1])
    ev[g][p][f"rescued:{e}"] = sc_
    rescued.append((p, g, e, sc_))

ce = pd.read_csv(f"{D}/profile_carry_elements.csv")
# every record of the matrix is one that was searched: a record without evidence rows would read as eight silent zeros
searched = {line[1:].split()[0].rsplit("_", 1)[0] for line in open(f"{T4}/work/element_proteins.faa") if line[0] == ">"}
lack = sorted(set(ce.rec) - (searched & set(t4.rec)))
assert not lack, f"chosen records without evidence in {T4} (elements_t4ss.tsv, work/element_proteins.faa): {lack}"
# relaxases recovered by family alignment: the relaxase / relaxase-like genes of the LSR elements against all element proteins
def is_relax(e):
    f = e.split(";")
    return f[0].startswith("CONJScan:MOB") or (not f[0].startswith("CONJScan:") and any(x.split("(")[0][5:] in RELAX_PF for x in f))
RELAX_PF = {"Relaxase", "MobA_MobL", "Mob_Pre", "TrwC", "TraI_2", "MobL", "T4SS_TraI", "Replic_Relax"}
lsr_recs = set(ce.rec)
relq = sorted(p for r in t4.itertuples() if r.rec in lsr_recs and isinstance(r.t4ss_genes, str)
              for p, e in re.findall(r"([^;\[\]]+)\[([^\]]*)\]", r.t4ss_genes) if is_relax(e))
assert len({p.rsplit("_", 1)[0] for p in relq}) == int(((ce.has_relaxase + ce.has_relaxase_like) > 0).sum()), "relaxase genes and the carry table disagree"
pdom = f"{OUT}/work/relaxase_phmmer.domtbl"
if not made_from(pdom, EP, " ".join(relq), Z):
    seq, n = {}, None
    for line in open(f"{T4}/work/element_proteins.faa"):
        if line[0] == ">":
            n = line[1:].split()[0]; seq[n] = ""
        else:
            seq[n] += line.strip()
    open(f"{OUT}/work/relaxase_queries.faa", "w").write("".join(f">{p}\n{seq[p]}\n" for p in relq))
    subprocess.run([f"{BAK}/phmmer", "-E", "1e-3", "-Z", Z, "--cpu", "4", "--domtblout", pdom + ".tmp", "-o", "/dev/null", f"{OUT}/work/relaxase_queries.faa",
                    f"{T4}/work/element_proteins.faa"], check=True)
    os.rename(pdom + ".tmp", pdom)
    mark(pdom)
ev["MOB"] = collections.defaultdict(dict)
for line in open(pdom):
    if line[0] != "#":
        f = line.split()                      # target, -, tlen, query, -, qlen, full E, full score, ..., hmm from / to (15, 16), ali from / to (17, 18)
        if f[0] not in relq and f[0].rsplit("_", 1)[0] in lsr_recs and float(f[6]) <= 1e-10 \
                and (int(f[16]) - int(f[15]) + 1) / int(f[5]) >= 0.8 and (int(f[18]) - int(f[17]) + 1) / int(f[2]) >= 0.8:
            ev["MOB"][f[0]][f"phmmer:{f[3]}"] = float(f[7])
by_rec = {g: collections.defaultdict(list) for g in ev}
for g in ev:
    for p in sorted(ev[g]):
        by_rec[g][p.rsplit("_", 1)[0]].append(p + "[" + ";".join(f"{k}({v:.0f})" for k, v in sorted(ev[g][p].items(), key=lambda x: -x[1])) + "]")
o = ce[["element", "rec", "record_uid", "side", "genome_id", "habitat", "element_bp", "has_any_t4ss", "has_conj_module_like", "has_relaxase",
        "has_relaxase_like", "has_virb6", "has_trbl", "has_trsd", "has_fa_orf17a"]].copy()
o["MOB_alignment"] = [int(r in by_rec["MOB"] and not k) for r, k in zip(ce.rec, (ce.has_relaxase + ce.has_relaxase_like) > 0)]
o["MOB"] = ((ce.has_relaxase + ce.has_relaxase_like + o.MOB_alignment) > 0).astype(int)
# B2: a pilin-like gene (Pfam T4SS_pilin alone) counts unless the rescue names that gene otherwise (a VirB6 gene with the pilin domain)
B6R, B2R = [int(r in by_rec["B6"]) for r in ce.rec], [int(r in by_rec["B2"]) for r in ce.rec]
pil_only = {r.rec for r in t4.itertuples() if isinstance(r.t4ss_genes, str) and any(
    all(x.startswith("Pfam:T4SS_pilin(") for x in e.split(";")) and not any(p in ev[g] for g in ev)
    for p, e in re.findall(r"([^;\[\]]+)\[([^\]]*)\]", r.t4ss_genes))}
o["B2"] = ((ce.has_virb2 + pd.Series([int(r in pil_only) for r in ce.rec]) + pd.Series(B2R)) > 0).astype(int)
o["B6"] = ((ce.has_virb6 + ce.has_trbl + pd.Series(B6R)) > 0).astype(int)
o["trsD"] = ((ce.has_trsd + ce.has_fa_orf17a + pd.Series([int(r in by_rec["trsD"]) for r in ce.rec])) > 0).astype(int)
o["B4"], o["D4"] = ce.has_virb4, ce.has_t4cp
o["prgI"] = [int(r in by_rec["prgI"]) for r in ce.rec]
o["B1"] = [int(r in by_rec["B1"]) for r in ce.rec]
o["n_genes"] = o[GENES].sum(axis=1)
# weak cells: the gene is in the element only by a rescued hit or (MOB) by the alignment; drawn paler
firm = {g: {p.rsplit("_", 1)[0] for p in ev[g] if any(not k.startswith("rescued:") for k in ev[g][p])} for g in SEARCHED}
base = {"B2": (ce.has_virb2 + pd.Series([int(r in pil_only) for r in ce.rec])) > 0, "B6": (ce.has_virb6 + ce.has_trbl) > 0,
        "trsD": (ce.has_trsd + ce.has_fa_orf17a) > 0, "prgI": pd.Series(False, index=ce.index), "B1": pd.Series(False, index=ce.index)}
weak = {g: (o[g] == 1) & ~base[g] & ~pd.Series([r in firm[g] for r in ce.rec]) for g in base}
weak["MOB"] = o.MOB_alignment == 1
o["weak_cells"] = [";".join(g for g in GENES if g in weak and weak[g][i]) for i in range(len(o))]
MACHINE = MPF + ["B4", "D4"]
full = o[MACHINE].sum(axis=1) == len(MACHINE)
o["system"] = ["self-sufficient" if s else "machine-less" if t else "" for s, t in zip(full, o.has_any_t4ss == 1)]
for g in SEARCHED + ["MOB"]:
    o[f"{g}_proteins"] = [";".join(by_rec[g].get(r, [])) for r in ce.rec]
inel = set(o.rec[o.has_any_t4ss == 1])
o["rescued_genes"] = [";".join(f"{g}:{p}[{e}({sc_:.0f})]" for p, g, e, sc_ in rescued if p.rsplit("_", 1)[0] == r) for r in ce.rec]
print("rescued inside the locus (LSR elements):", "; ".join(f"{p} {g} {e}({sc_:.1f})" for p, g, e, sc_ in rescued if p.rsplit("_", 1)[0] in set(ce.rec)) or "none")
print("B1 candidates outside the T4SS locus of a drawn element (not counted):",
      "; ".join(f"{p} {dist} genes {'/'.join(e)}" for p, (dist, e) in sorted(far.items()) if p.rsplit("_", 1)[0] in inel) or "none")
assert not (full & (o.has_any_t4ss == 0)).any()
print("MOB recovered by family alignment:", "; ".join(f"{r.rec} {r.MOB_proteins[:90]}" for r in o[o.MOB_alignment == 1].itertuples()) or "none")
o = o[["element", "rec", "record_uid", "side", "genome_id", "habitat", "element_bp"] + GENES + ["n_genes", "system", "has_any_t4ss",
       "has_conj_module_like", "has_relaxase", "has_relaxase_like", "MOB_alignment", "has_virb6", "has_trbl", "has_trsd", "has_fa_orf17a"] + [f"{g}_proteins" for g in SEARCHED + ["MOB"]] + ["rescued_genes", "weak_cells"]]
o.to_csv(f"{OUT}/t4ss_matrix_genes.csv", index=False)
t = o[o.has_any_t4ss == 1]
print(f"{len(o)} LSR elements, {len(t)} with a T4SS gene:", {g: int(t[g].sum()) for g in GENES}, dict(t.system.value_counts()))
print("elements without a T4SS gene that hold prgI / B1 (not drawn):", {g: int(o.loc[o.has_any_t4ss == 0, g].sum()) for g in ("prgI", "B1", "trsD")})
print("machine-less elements with B4 (a part of the machine):", "; ".join(f"{r.rec} lacks {'/'.join(g for g in MACHINE if getattr(r, g) == 0)}" for r in o[(o.B4 == 1) & ~full].itertuples()) or "none")
print("self-sufficient without MOB:", list(o.rec[full & (o.MOB == 0)]))
TAXC = ["tax_class", "tax_order", "tax_family", "tax_genus", "tax_species"]
tax = pd.read_csv(f"{REL}/genomes.tsv", sep="\t", dtype=str, usecols=["genome_id"] + TAXC).set_index("genome_id")
t = t.join(tax, on="genome_id")
assert t.tax_class.notna().all()
t = t.fillna({c: "" for c in TAXC})
t["machine_less"] = (t.system != "self-sufficient").astype(int)
# Since 2026-12-18 the CPR lineage of a column is its ggKbase group, not its GTDB class (shuai: "全都换成ggkbase name"; every CPR lineage
# name in figures and results is the ggKbase group). A GTDB class is not a group under another name: Saccharimonadia = Saccharibacteria and
# Microgenomatia = Microgenomates hold the same genomes (these two blocks stay first and keep their internal order), but Minisyncoccia =
# 16 groups. The group is drawn as bench/cpr_names.shown() says (the shown groups, else "other CPR"; the broad group since the levels table of 2026-12-18); the GTDB columns stay as the
# genome's GTDB taxonomy. The R script reads the drawn groups, their colours and order from t4ss_matrix_lineages.csv, written here.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpr_names
t["ggkbase_broad_group"] = [cpr_names.group(g) for g in t.genome_id]           # KeyError = no name: stop, never a GTDB fallback
t["ggkbase_subgroup"] = [cpr_names.subgroup(g) for g in t.genome_id]
t["lineage_drawn"] = [cpr_names.shown(g) for g in t.genome_id]
LINEAGE_ORDER = ["Saccharibacteria", "Microgenomates"] + [g for g in cpr_names.SHOWN if g not in ("Saccharibacteria", "Microgenomates")] + [cpr_names.OTHER]
t["lineage_rank"] = [LINEAGE_ORDER.index(g) for g in t.lineage_drawn]
t = t.sort_values(["lineage_rank", "machine_less", "n_genes", "tax_order", "tax_family", "tax_genus", "genome_id", "rec"],
                  ascending=[True, True, False, True, True, True, True, True]).reset_index(drop=True)
drawn = [g for g in LINEAGE_ORDER if g in set(t.lineage_drawn)]
pd.DataFrame(dict(lineage=drawn, colour=[cpr_names.GROUP_COLOR[g] for g in drawn], order=range(1, len(drawn) + 1))).to_csv(f"{OUT}/t4ss_matrix_lineages.csv", index=False)
src = t[["rec", "record_uid", "genome_id", "ggkbase_broad_group", "ggkbase_subgroup", "lineage_drawn"] + TAXC + ["habitat", "element_bp"] + GENES + ["n_genes", "system", "has_relaxase", "has_relaxase_like", "MOB_alignment",
         "has_virb6", "has_trbl", "has_trsd", "has_fa_orf17a"] + [f"{g}_proteins" for g in SEARCHED + ["MOB"]] + ["rescued_genes", "weak_cells"]].copy()
src.insert(0, "column", range(1, len(t) + 1))
src.to_csv(f"{OUT}/t4ss_matrix_source_data.csv", index=False)
print(pd.crosstab(t.lineage_drawn, t.system).to_string())
print("tables:", f"{OUT}/t4ss_matrix_genes.csv", f"{OUT}/t4ss_matrix_source_data.csv")
