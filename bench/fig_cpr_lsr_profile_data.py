#!/usr/bin/env python
"""Source data of two paper figures about the large serine recombinase (LSR) integrative elements of CPR bacteria
(shuai 2026-11-18). Release complete_indels_2026-11-16; unit = the non-redundant element (element_rep == 1 of
fig3_elements.csv, mobility_gene LSR, host group CPR or "bacteria (other)"; CPR 271, other bacteria 297).

Outputs
  FD/fig3_layout_elements.csv   one row per LSR element at a tRNA 3' end (CPR 215, other bacteria 110): where the LSR gene
                                sits relative to the tRNA-side end of the element (rank, distance, reading direction)
  FD/fig3_layout_summary.csv    per host group: n_elements, n_determined, n_proximal, n_toward, n_fixed, share_fixed, Wilson 95 %
  FD/fig3_layout_tests.tsv      Fisher exact, CPR against other bacteria (fixed / proximal / toward; denominators = determined)
  P/profile_carry_elements.csv  one row per CPR LSR element: T4CP / VirB4 / relaxase / conjugation module / LOOT RNA
  P/profile_carry.csv           function, label, n_with, n_elements, share, expected, log2_fold, p_value, note (cargo set, 281),
                                expected_271, p_271 (the same test on the non-redundant element set, 271 on release 2026-11-16, 358 on 2026-11-24; empty where no usable null). Functions: t4cp, virb4,
                                relaxase, conjugation_module (complete VirB4 + T4CP + relaxase), loot_rna
  P/profile_carry_271set_test.csv  the position test repeated on the 271-element set (see below)
  P/profile_lsr_count.csv        one row per LSR element (CPR 271, other bacteria 297): full-length LSR genes inside, neighbour LSR (see lsr_count)
  P/profile_lsr_count_summary.csv   per host group: elements with 1, 2, >= 3 LSR genes, with a neighbour LSR, Fisher CPR against other bacteria
  P/profile_lsr_count_genes.csv     the LSR genes (coordinates, domains, role) of the elements with >= 2 inside or a neighbour, for hand reading
  P/profile_carry_habitat.csv   T4CP / conjugation-module / LOOT elements per habitat, all sizes and >= 5 kb
Definitions
  Context coordinates (release/indel_mobility_gene_*_sides): the element is 1..element_len, flanks are <= 0 and > element_len.
  LSR gene = a gene of class in_element (>= 50 % inside) or flank_edge (<= 1 kb outside) that classify_protein() of
  bench/cpr_elements/pattern_common.py calls LSR / LSR_fragment from mob.domtbl (the rule of bench/release_ie_classify.py), and that
  overlaps the element or lies within 300 bp outside the tRNA-side end (the LSR stop codon is usually beyond the end).
  tRNA-side end = the element end next to the target tRNA of the empty-site window (empty_trna.tsv; the tRNA of the record's tRNA
  name nearest the junction, as bench/lsr_expansion_model.py). rank 1 = the first gene met from that end among the genes overlapping
  the element plus the LSR genes just outside. dist = gap (bp) between that end and the LSR gene end nearest to it (0 = abutting,
  < 0 = the gene overlaps the junction). toward = the gene's 3' end (stop) is its end nearest to the tRNA-side end.
  layout fixed = rank 1 and toward; other; undetermined (no LSR gene located or no tRNA-side end).
  Carry test (t4cp, virb4, relaxase, conjugation_module): the position test of bench/fig3_cpr_data.py panel_cargo (every element replaced by a window of
  as many consecutive genes at a uniform random start of its own genome, circular; expected number of elements with the feature; exact
  two-sided Poisson-binomial P). The cargo panel uses 281 LSR "elements" (family-content units of release/cpr_enrichment_*, events.csv
  with >= 1 complete gene); those 281 are used for the test rows; counts on the 271-element set are in the note and in
  profile_carry_271set_test.csv. Roles: cpr_t4ss_lsr/<date>/ (CONJScan + Pfam, --cut_ga); module = VirB4 + T4CP + relaxase in the
  window / element.
usage (env sv_bench): python bench/fig_cpr_lsr_profile_data.py [--fd DIR] [--p DIR] [--sides DIR] [--t4ss DIR] [--loot DIR] [--check]
"""
import argparse, collections, os, sys
import numpy as np
import pandas as pd
from scipy import stats

F = "/groups/banfield/projects/multienv/findel"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "cpr_elements"))
from pattern_common import classify_protein  # noqa: E402

GROUPS = ["CPR", "bacteria (other)"]
OUTSIDE = 300          # an LSR gene within this many bp outside the tRNA-side end still counts
W = 300                # empty-site window half width


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (c - h, c + h)


def lsr_set(a):
    el = pd.read_csv(f"{a.fd}/fig3_elements.csv")
    x = el[(el.mobility_gene == "LSR") & (el.element_rep == 1) & el.host_group.isin(GROUPS) & (el.cellular_tyrosine_only != 1)].copy()
    r = pd.read_csv(f"{a.sides}/records.tsv", sep="\t", low_memory=False)[["rec", "record_uid", "side"]]
    n0 = len(x)
    x = x.merge(r, on=["record_uid", "side"], how="left")
    assert len(x) == n0 and x.rec.notna().all() and x.rec.is_unique
    return x


# ---------------------------------------------------------------------------------------------------- layout
def layout(a, x):
    meta = pd.read_csv(f"{a.sides}/context_meta.tsv", sep="\t").set_index("rec")
    cg = pd.read_csv(f"{a.sides}/context_genes.tsv", sep="\t")
    cg = cg[cg["class"] != "flank"]
    cg = cg[cg.rec.isin(set(x.rec))]
    pf = collections.defaultdict(set)
    for line in open(f"{a.sides}/mob.domtbl"):
        if line[0] != "#":
            f = line.split()
            pf[f[0]].add(f[3])
    cg = cg.assign(is_lsr=[int(classify_protein(sorted(pf.get(p, ())), int(aa))[0] in ("LSR", "LSR_fragment"))
                           for p, aa in zip(cg.protein, cg.aa_len)])
    genes = {k: g for k, g in cg.groupby("rec")}
    et = pd.read_csv(f"{a.sides}/empty_trna.tsv", sep="\t")
    et["mid"] = (et.begin + et.end) / 2
    ets = {k: g for k, g in et.groupby("rec")}
    rows = []
    for r in x[x.at_trna == 1].itertuples():
        L = int(meta.loc[r.rec, "element_len"])
        J = min(W, int(meta.loc[r.rec, "left_flank"]))
        row = dict(element=r.element, rec=r.rec, record_uid=r.record_uid, side=r.side, host_group=r.host_group, genome_id=r.genome_id,
                   habitat=r.habitat, tRNA=r.tRNA, element_bp=L)
        t = None
        if r.rec in ets:
            g = ets[r.rec]
            if isinstance(r.tRNA, str) and "(" in r.tRNA:
                g2 = g[(g.type == r.tRNA.split("-")[1].split("(")[0]) & (g.anticodon == r.tRNA.split("(")[1].rstrip(")"))]
                g = g2 if len(g2) else g
            t = g.assign(d=(g.mid - (J + 0.5)).abs()).sort_values("d").iloc[0]
        gs = genes.get(r.rec)
        lg = None
        if t is None:
            row.update(lsr_found=0, layout="undetermined", note="no tRNA in the empty-site window")
            rows.append(row); continue
        end = "start" if t.mid <= J + 0.5 else "end"
        row.update(trna_side_end=end, trna_strand="+" if t.begin < t.end else "-")
        if gs is None or not gs.is_lsr.any():
            row.update(lsr_found=0, layout="undetermined", note="no LSR gene in the element or its edge")
            rows.append(row); continue
        gs = gs.copy()
        # signed gap (bp) between the tRNA-side element end and the gene end nearest to it: 0 = abutting, < 0 = the gene overlaps the
        # junction; a gene lying wholly outside gets its positive gap to the element end (flagged by note)
        if end == "start":
            gs["dist"] = np.where(gs.end < 1, 1 - gs.end, gs.start - 1)
            gs["outside"] = gs.end < 1
            gs["key"] = gs.start
        else:
            gs["dist"] = np.where(gs.start > L, gs.start - L, L - gs.end)
            gs["outside"] = gs.start > L
            gs["key"] = -gs.end
        overlaps = (gs.end >= 1) & (gs.start <= L)
        cand = gs[overlaps | ((gs.is_lsr == 1) & gs.outside & (gs.dist <= OUTSIDE))]
        cl = cand[cand.is_lsr == 1]
        if len(cl) == 0:
            row.update(lsr_found=0, layout="undetermined", note="LSR gene only on the far side")
            rows.append(row); continue
        best = cl.sort_values("key").iloc[0]
        rank = 1 + int((cand.key < best.key).sum())
        toward = int((best.strand == "-") if end == "start" else (best.strand == "+"))
        row.update(lsr_found=1, lsr_protein=best.protein, n_lsr_genes=len(cl), lsr_strand=best.strand, lsr_start=int(best.start),
                   lsr_end=int(best.end), lsr_aa=int(best.aa_len), lsr_rank_from_trna_end=rank, lsr_dist_to_trna_end_bp=int(best.dist),
                   lsr_reads_toward_trna=toward, lsr_strand_vs_trna="same" if best.strand == row["trna_strand"] else "opposite",
                   n_genes_candidate=len(cand), layout="fixed" if (rank == 1 and toward) else "other",
                   note="LSR gene wholly outside the element" if best.outside else "")
        rows.append(row)
    d = pd.DataFrame(rows)
    return d


def layout_outputs(a, d):
    cols = ["element", "rec", "record_uid", "side", "host_group", "genome_id", "habitat", "tRNA", "element_bp", "trna_side_end", "trna_strand",
            "lsr_found", "n_lsr_genes", "lsr_protein", "lsr_strand", "lsr_start", "lsr_end", "lsr_aa", "lsr_rank_from_trna_end",
            "lsr_dist_to_trna_end_bp", "lsr_reads_toward_trna", "lsr_strand_vs_trna", "n_genes_candidate", "layout", "note"]
    d = d.reindex(columns=cols)
    d.to_csv(f"{a.layout_out or a.fd}/fig3_layout_elements.csv", index=False)
    S = []
    for g in GROUPS:
        y = d[d.host_group == g]
        det = y[y.layout != "undetermined"]
        k = int((det.layout == "fixed").sum())
        lo, hi = wilson(k, len(det))
        S.append(dict(host_group=g, n_elements=len(y), n_determined=len(det), n_proximal=int((det.lsr_rank_from_trna_end == 1).sum()),
                      n_toward=int((det.lsr_reads_toward_trna == 1).sum()), n_fixed=k, share_fixed=k / max(1, len(det)),
                      wilson_lo=lo, wilson_hi=hi))
    S = pd.DataFrame(S)
    S.to_csv(f"{a.layout_out or a.fd}/fig3_layout_summary.csv", index=False)
    T = []
    c, o = S.iloc[0], S.iloc[1]
    for name, col in (("fixed (rank 1 and reading toward the tRNA end)", "n_fixed"), ("LSR gene first from the tRNA-side end (rank 1)", "n_proximal"),
                      ("LSR reads toward the tRNA-side end", "n_toward")):
        tab = [[int(c[col]), int(c.n_determined - c[col])], [int(o[col]), int(o.n_determined - o[col])]]
        odds, p = stats.fisher_exact(tab)
        T.append(dict(test=name, CPR=f"{tab[0][0]} / {sum(tab[0])}", other_bacteria=f"{tab[1][0]} / {sum(tab[1])}",
                      CPR_share=tab[0][0] / sum(tab[0]), other_bacteria_share=tab[1][0] / sum(tab[1]), odds_ratio=odds, p_fisher_two_sided=p))
    T = pd.DataFrame(T)
    T.to_csv(f"{a.layout_out or a.fd}/fig3_layout_tests.tsv", sep="\t", index=False)
    print("\n== layout\n", S.round(4).to_string(index=False)); print(T.to_string(index=False))
    print("layout by group:", d.groupby(["host_group", "layout"]).size().to_dict())
    print("undetermined notes:", d[d.layout == "undetermined"].groupby(["host_group", "note"]).size().to_dict())
    print("LSR strand vs tRNA strand (determined):", d[d.lsr_found == 1].groupby(["host_group", "lsr_strand_vs_trna"]).size().to_dict())
    print("distance to tRNA-side end, median / IQR (bp):",
          d[d.lsr_found == 1].groupby("host_group").lsr_dist_to_trna_end_bp.quantile([.25, .5, .75]).unstack().to_dict("index"))
    print("rank distribution:", d[d.lsr_found == 1].groupby("host_group").lsr_rank_from_trna_end.value_counts().sort_index().to_dict())
    return d


# ---------------------------------------------------------------------------------------------------- carry
def window_prob(is_marked, k):
    """P(a window of k consecutive genes at a uniform random start of the circular genome holds a marked gene);
    is_marked: (n_roles, n_genes) boolean, every role must be present in the window (1 role = the cargo-panel formula)."""
    n = is_marked.shape[1]
    k = int(min(k, n))
    ok = np.ones(n, bool)
    for m in is_marked:
        c = np.r_[0, np.cumsum(np.r_[m, m])]
        ok &= (c[np.arange(n) + k] - c[np.arange(n)]) > 0
    return ok.mean()


def position_test(probs, obs):
    pmf = np.zeros(len(probs) + 1)
    pmf[0] = 1.0
    for q in probs:
        pmf[1:] = pmf[1:] * (1 - q) + pmf[:-1] * q
        pmf[0] *= 1 - q
    return float(np.sum(probs)), float(min(1.0, 2 * min(pmf[obs:].sum(), pmf[:obs + 1].sum())))


# the gene kinds of bench/cpr_t4ss_lsr.py (role_of): the evidence of every T4SS gene of an element is in elements_t4ss.tsv column t4ss_genes
# as "protein[CONJScan:profile(score);Pfam:family(score)]". A gene's kind: top CONJScan profile (virb4 = VirB4; t4cp1 / t4cp2 = T4CP;
# MOB* = relaxase; T_virB2 = VirB2 pilin; T_virB6 = VirB6; FATA_trsD = TrsD, the VirB4-like ATPase of FATA systems; others by name); without
# CONJScan: Pfam TrwB_AAD_bind / T4SS-DNA_transf = T4CP, Pfam Relaxase / MobA_MobL / Mob_Pre / TrwC / TraI_2 / MobL / T4SS_TraI = relaxase,
# another Pfam of the conjugation set (TrbC = VirB2 / TrbC pilin, TrbL* = TrbL, TraC_F_IV = TrsD / TraC) = mating-pair-formation gene,
# Replic_Relax alone = relaxase-like, T4SS_pilin alone = pilin-like (support only, never a seed).
T4_KINDS = [("has_t4cp", "T4CP (VirD4 / TraG)"), ("has_virb4", "VirB4"), ("has_relaxase", "relaxase (MOB: CONJScan MOB, Pfam Relaxase family)"),
            ("has_relaxase_like", "relaxase-like (Pfam Replic_Relax only)"), ("has_virb2", "VirB2 / TrbC pilin"), ("has_virb6", "VirB6"),
            ("has_trbl", "TrbL"), ("has_trsd", "TrsD / TraC (VirB4-like ATPase)"), ("has_fa_orf17a", "FA orf17a (CONJScan)"),
            ("has_pilin_like", "pilin-like (Pfam T4SS_pilin only)")]
PF_T4CP_ = {"T4SS-DNA_transf", "TrwB_AAD_bind"}
PF_RELAX_ = {"Relaxase", "MobA_MobL", "Mob_Pre", "TrwC", "TraI_2", "MobL", "T4SS_TraI"}
PF_NOT_ = {"T2SSE", "FtsK_SpoIIIE", "AAA_10", "P-loop_TraG", "TraG-D_C", "SLT", "T4SS_pilin", "Replic_Relax", "TraD_N", "TraG_N", "MobC", "Relaxase_C",
           "Relaxase_M", "TraI_2_C", "TraI_2B", "TraI_C", "ssDNA_TraI_N", "Mobilization_B"} | PF_T4CP_ | PF_RELAX_


def gene_kind(ev):
    cj, pfm = [], []
    for x in ev.split(";"):
        nm, sc = x.split(":", 1)[1].rsplit("(", 1)
        (cj if x.startswith("CONJScan") else pfm).append((float(sc.rstrip(")")), nm))
    if cj:
        top = max(cj)[1]
        return {"virb4": "has_virb4", "t4cp1": "has_t4cp", "t4cp2": "has_t4cp", "T_virB2": "has_virb2", "T_virB6": "has_virb6",
                "FATA_trsD": "has_trsd", "FA_orf17a": "has_fa_orf17a"}.get("%s" % top, "has_relaxase" if top.startswith("MOB") else "has_other_mpf")
    names = {n for _, n in pfm}
    if names & PF_T4CP_:
        return "has_t4cp"
    if names & PF_RELAX_:
        return "has_relaxase"
    rest = names - PF_NOT_
    if rest:
        n0 = sorted(rest)[0]
        return "has_virb2" if n0.startswith("TrbC") else "has_trbl" if n0.startswith("TrbL") else "has_trsd" if n0 == "TraC_F_IV" else "has_other_mpf"
    if "Replic_Relax" in names:
        return "has_relaxase_like"
    if "T4SS_pilin" in names:
        return "has_pilin_like"
    return "has_other_mpf"


def carry(a, x):
    import re
    t4 = pd.read_csv(f"{a.t4ss}/elements_t4ss.tsv", sep="\t", low_memory=False)
    t4["has_t4cp"] = (t4.n_t4cp > 0).astype(int)
    t4["has_virb4"] = (t4.n_virb4 > 0).astype(int)
    t4["has_relaxase"] = (t4.n_relaxase > 0).astype(int)
    t4["has_conj_module"] = t4.has_t4cp * t4.has_virb4 * t4.has_relaxase
    # the further 0/1 columns, from the evidence of every gene (cross-checked against the n_* counts of the same file)
    kinds = [[gene_kind(ev) for _, ev in re.findall(r"([^;\[\]]+)\[([^\]]*)\]", g)] if isinstance(g, str) else [] for g in t4.t4ss_genes]
    for col in ("has_relaxase_like", "has_virb2", "has_virb6", "has_trbl", "has_trsd", "has_fa_orf17a", "has_pilin_like", "has_other_mpf"):
        t4[col] = [int(col in k) for k in kinds]
    for col, n in (("has_t4cp", "n_t4cp"), ("has_virb4", "n_virb4"), ("has_relaxase", "n_relaxase"), ("has_relaxase_like", "n_relaxase_like"), ("has_pilin_like", "n_pilin_like")):
        assert ((t4[col] > 0) == (t4[n] > 0)).all(), col
    assert (((t4[["has_virb2", "has_virb6", "has_trbl", "has_trsd", "has_fa_orf17a", "has_other_mpf"]].sum(axis=1)) > 0) == (t4.n_mpf > 0)).all(), "mpf"
    t4["has_any_t4ss"] = ((t4.n_virb4 + t4.n_t4cp + t4.n_relaxase + t4.n_relaxase_like + t4.n_mpf) > 0).astype(int)
    # the complete module in two definitions: strict (CONJScan / Pfam relaxase) and the pipeline's "conjugative_like" (relaxase or relaxase-like)
    t4["has_conj_module_like"] = t4.has_t4cp * t4.has_virb4 * ((t4.has_relaxase + t4.has_relaxase_like) > 0).astype(int)
    assert ((t4.has_conj_module_like == 1) == (t4.t4ss_content == "conjugative_like")).all()
    XC = ["has_any_t4ss", "has_relaxase_like", "has_virb2", "has_virb6", "has_trbl", "has_trsd", "has_fa_orf17a", "has_other_mpf", "has_pilin_like", "has_conj_module_like"]
    # elements_t4ss.tsv (bench/cpr_t4ss_lsr.py) holds the chosen record of every element, the record of x
    c = x[x.host_group == "CPR"].merge(t4[["rec", "has_t4cp", "has_virb4", "has_relaxase", "has_conj_module"] + XC], on="rec", how="left")
    assert c[["has_t4cp", "has_virb4", "has_relaxase"]].notna().all().all(), "CPR LSR elements without a T4SS row"
    lt = pd.read_csv(f"{a.loot}/supp_loot_a_elements.csv")[["record_uid", "side", "loot"]]
    c = c.merge(lt, on=["record_uid", "side"], how="left")
    assert c.loot.notna().all()
    c = c.rename(columns={"loot": "has_loot"})
    c["has_loot"] = c.has_loot.astype(int)
    out = c[["element", "rec", "record_uid", "side", "genome_id", "habitat", "element_bp", "n_genes_in", "has_t4cp", "has_virb4", "has_relaxase",
             "has_conj_module"] + XC + ["has_loot"]]
    out.to_csv(f"{a.p}/profile_carry_elements.csv", index=False)

    # ---- the position test: genome gene order and role flags
    E = f"{a.enrich}/work"
    gg = pd.read_csv(f"{E}/genome_genes.tsv", sep="\t")
    tg = pd.read_csv(f"{a.t4ss}/t4ss_genes.tsv", sep="\t")
    tg = tg.merge(gg[["genome_id", "start", "end", "index"]], left_on=["genome", "begin", "end"], right_on=["genome_id", "start", "end"], how="left")
    assert tg["index"].notna().all(), "T4SS genes not found in genome_genes.tsv"
    order = {g: x_.sort_values("index") for g, x_ in gg.groupby("genome_id")}
    flags = {}
    for gid, x_ in order.items():
        pos = pd.Series(np.arange(len(x_)), index=x_["index"].to_numpy())
        f = {r: np.zeros(len(x_), bool) for r in ("t4cp", "virb4", "relaxase")}
        for r in tg[tg.genome_id == gid].itertuples():
            if r.role in f:
                f[r.role][pos[r._asdict()["index"]]] = True
        flags[gid] = f
    ig = pd.read_csv(f"{E}/indel_genes.tsv", sep="\t")
    ig = ig[ig.used == 1].groupby(["record_uid", "side"]).size().rename("complete_genes").reset_index()
    cargo = pd.read_csv(f"{a.fd}/fig3_panel_e_cargo_elements{a.cargo_tag}.csv")
    cargo = cargo[cargo.set == "LSR"]
    # a record side of the two sets is looked up by itself (record_uid, side); elements_t4ss.tsv covers the chosen records only
    rr = pd.read_csv(f"{a.sides}/records.tsv", sep="\t", low_memory=False)[["rec", "record_uid", "side"]]
    t4m = rr.merge(t4[["rec", "has_t4cp", "has_virb4", "has_relaxase", "has_conj_module"]], on="rec")
    roles = {"t4cp": ["t4cp"], "virb4": ["virb4"], "relaxase": ["relaxase"], "conjugation_module": ["t4cp", "virb4", "relaxase"]}
    obs_col = {"t4cp": "has_t4cp", "virb4": "has_virb4", "relaxase": "has_relaxase", "conjugation_module": "has_conj_module"}
    TC = ["record_uid", "side", "has_t4cp", "has_virb4", "has_relaxase", "has_conj_module"]
    # the two element sets, named by their size (release 2026-11-16: 281 and 271, the numbers in the column and file names; 2026-11-24: 380 and 358)
    ncpr = int((x.host_group == "CPR").sum())
    S_CARGO, S_ELEM = f"{len(cargo)} cargo-panel set", f"{ncpr} element set"
    sets = {S_CARGO: cargo[["record_uid", "side", "genome_id", "complete_genes"]].merge(
                t4m[TC], on=["record_uid", "side"], how="left"),
            S_ELEM: x[x.host_group == "CPR"][["record_uid", "side", "genome_id"]].merge(ig, on=["record_uid", "side"], how="left").merge(
                t4m[TC], on=["record_uid", "side"], how="left")}
    res = {}
    for sname, s in sets.items():
        assert s.has_t4cp.notna().all(), (sname, int(s.has_t4cp.isna().sum()))
        s["complete_genes"] = s.complete_genes.fillna(0).astype(int)
        n_zero = int((s.complete_genes == 0).sum())
        for fn, rl in roles.items():
            P = [window_prob(np.vstack([flags[r.genome_id][q] for q in rl]), r.complete_genes) if r.complete_genes > 0 else 0.0 for r in s.itertuples()]
            k = int(s[obs_col[fn]].sum())
            e, p = position_test(np.array(P), k)
            res[(sname, fn)] = dict(n=len(s), k=k, expected=e, p=p, zero_gene_elements=n_zero, elements_with_null_prob_gt0=int((np.array(P) > 0).sum()))
    # ---- rows
    rows = []
    unit_txt = "non-redundant elements (cluster representatives; a representative without a complete gene counts, window 0)" if a.cargo_tag else "family-content units"
    lab = {"t4cp": "T4SS coupling protein (T4CP)", "virb4": "VirB4 ATPase", "relaxase": "MOB relaxase", "conjugation_module": "conjugation module (VirB4 + T4CP + relaxase)", "loot_rna": "LOOT RNA"}
    for fn in ("t4cp", "virb4", "relaxase", "conjugation_module"):
        r1, r2 = res[(S_CARGO, fn)], res[(S_ELEM, fn)]
        k271 = int(c[obs_col[fn]].sum())
        assert k271 == r2["k"]
        # expected_271 / p_271 = the same position test on the 271-element set (the count column n_with / n_elements of the figure's bars);
        # empty where that null is unusable (fewer elements can carry the function than do)
        ok271 = r2["elements_with_null_prob_gt0"] >= r2["k"]
        e271, p271 = (r2["expected"], r2["p"]) if ok271 else ("", "")
        if r1["elements_with_null_prob_gt0"] < r1["k"]:
            # No usable null: fewer elements can carry the function at a random position than carry it in fact (their genomes hold
            # no such gene set within a window of the element's size), so the exact P is 0 by construction and says nothing about
            # the size of the effect. The row gives the count on the 271-element set and no test.
            rows.append(dict(function=fn, label=lab[fn], n_with=k271, n_elements=len(c), share=k271 / len(c), expected="", log2_fold="", p_value="",
                             expected_271=e271, p_271=p271,
                             note=(f"{len(c)} CPR LSR elements; no position test: only {r1['elements_with_null_prob_gt0']} of {r1['n']} elements of the cargo-panel "
                                   f"set have a null probability > 0 (expected {r1['expected']:.3f}), fewer than the {r1['k']} that carry it")))
            continue
        rows.append(dict(function=fn, label=lab[fn], n_with=r1["k"], n_elements=r1["n"], share=r1["k"] / r1["n"], expected=r1["expected"],
                         log2_fold=float(np.log2((r1["k"] + 0.5) / (r1["expected"] + 0.5))), p_value=r1["p"], expected_271=e271, p_271=p271,
                         note=(f"n_with / n_elements and the position test use the {r1['n']} LSR elements of the cargo panel ({unit_txt}"
                               f"{'' if a.cargo_tag else ' with >= 1 complete gene'}); on the {len(c)}-element set: {k271} / {len(c)}, expected {r2['expected']:.3f}, "
                               f"P {r2['p']:.3g}; log2_fold = log2((k + 0.5) / (expected + 0.5)) as the cargo volcano; window = as many "
                               f"consecutive genes as the element's complete genes; {r1['elements_with_null_prob_gt0']} of {r1['n']} elements have a null "
                               f"probability > 0" + ("; P = 0 exactly because fewer elements than observed can carry the module under the null" if r1["p"] == 0 else ""))))
    k = int(c.has_loot.sum())
    rows.append(dict(function="loot_rna", label=lab["loot_rna"], n_with=k, n_elements=len(c), share=k / len(c), expected="", log2_fold="",
                     p_value="", expected_271="", p_271="", note=f"{len(c)} CPR LSR elements; supp_loot_a_elements.csv (Rfam RF03000 GA); no position test"))
    R = pd.DataFrame(rows, columns=["function", "label", "n_with", "n_elements", "share", "expected", "log2_fold", "p_value", "note",
                                  "expected_271", "p_271"])
    R.to_csv(f"{a.p}/profile_carry.csv", index=False)
    pd.DataFrame([dict(set=s, function=f, **v) for (s, f), v in res.items()]).to_csv(f"{a.p}/profile_carry_271set_test.csv", index=False)
    print("\n== carry\n", R.drop(columns="note").round(5).to_string(index=False)); print(pd.DataFrame([dict(set=s, function=f, **v) for (s, f), v in res.items()]).to_string(index=False))
    # ---- habitat
    H = []
    for lo_bp, nm in ((0, "all sizes"), (5000, ">= 5 kb")):
        y = c[c.element_bp >= lo_bp]
        for hb, g in list(y.groupby("habitat")) + [("all", y)]:
            H.append(dict(size=nm, habitat=hb, n_elements=len(g), t4cp=int(g.has_t4cp.sum()), virb4=int(g.has_virb4.sum()),
                          relaxase=int(g.has_relaxase.sum()), conjugation_module=int(g.has_conj_module.sum()), loot=int(g.has_loot.sum())))
    H = pd.DataFrame(H)
    H.to_csv(f"{a.p}/profile_carry_habitat.csv", index=False)
    print(H.to_string(index=False))
    return c, res


def check_merA(a):
    """Reproduce the merA row of the cargo panel (<fd>/fig3_panel_e_cargo.csv, set LSR, ko K00520) with window_prob / position_test
    (release 2026-11-16, 281 elements: expected 0.7535, P 1.57e-4; release 2026-11-24, 380 elements: 0.8577, 3.56e-4)."""
    E = f"{a.enrich}"
    fam = pd.read_csv(f"{E}/families.tsv", sep="\t").set_index("family")
    p2f = pd.read_csv(f"{E}/work/families.tsv", sep="\t").set_index("protein").family
    gg = pd.read_csv(f"{E}/work/genome_genes.tsv", sep="\t")
    gg["family"] = gg.protein.map(p2f)
    mer = set(fam.index[fam.ko == "K00520"])
    order = {g: x_.sort_values("index").family.isin(mer).to_numpy()[None, :] for g, x_ in gg.groupby("genome_id")}
    cargo = pd.read_csv(f"{a.fd}/fig3_panel_e_cargo_elements{a.cargo_tag}.csv")
    cargo = cargo[cargo.set == "LSR"]
    P = [window_prob(order[r.genome_id], r.complete_genes) for r in cargo.itertuples()]
    e, p = position_test(np.array(P), int(cargo.mercuric_reductase.sum()))
    row = pd.read_csv(f"{a.fd}/fig3_panel_e_cargo{a.cargo_tag}.csv").query("set == 'LSR' and definition == 'ko K00520'").iloc[0]
    print(f"check merA: expected {e:.4f} P {p:.3g} (cargo panel: {row.expected_elements:.4f}, {row.p_position:.3g})")
    assert abs(e - row.expected_elements) < 1e-6 and abs(p - row.p_position) <= 1e-6 * max(p, 1e-300) + 1e-12, "the window test and the cargo panel differ"



# ---------------------------------------------------------------------------------------------------- LSR genes per element
SR_DOM = ("Resolvase", "Recombinase", "Zn_ribbon_recom")


def lsr_count(a, x):
    """Full-length LSR genes of every non-redundant LSR element (CPR 271, other bacteria 297): the evidence for tandem arrays.
    A piece = a context protein (context_genes.tsv) with Pfam Resolvase / Recombinase / Zn_ribbon_recom in mob.domtbl (--cut_ga).
    A piece is complete when it has Resolvase AND (Recombinase or Zn_ribbon_recom), or the project call classify_protein() of
    bench/cpr_elements/pattern_common.py says LSR (the rule of bench/release_ie_classify.py: Recombinase + Resolvase, or >= 350 aa).
    Mechanism 1 (one LSR in two ORFs): consecutive same-strand pieces with a gap < 200 bp (overlaps allowed) are ONE gene when the
    running gene is not complete yet or the next piece is not complete by itself (Resolvase ORF + Recombinase ORF, a complete ORF
    + its Zn_ribbon fragment); a gene = the union of its pieces' domains (split_orf = 1 when it has > 1 piece). Mechanism 2: a piece
    or gene that is not complete (Resolvase only = small serine recombinase, Recombinase / Zn_ribbon only below 350 aa) is no LSR.
    Roles (element = 1..element_len, context coordinates): inside = >= 50 % of the gene inside the element; own_crossing = < 50 %
    inside, overlapping the element, reading OUT of it (3' end outside: the element's own LSR sticking over the junction);
    neighbour (mechanism 3) = < 50 % inside and reading TOWARD the element with its 3' end inside it or <= 300 bp outside (the
    LSR of the next element of a tandem array, 3' end crossing the junction at the far end). n_lsr_inside = inside + own_crossing;
    neighbour_lsr = 1 when at least one neighbour gene exists, neighbour_overlap_bp = its bp inside the element (0 when it ends
    outside). Amino-acid identity of the LSR pairs of an element with n_lsr_inside >= 2: Bio.Align.PairwiseAligner, global,
    BLOSUM62 (gap open -10, extend -0.5), identical aligned pairs / length of the shorter protein (pieces of a split gene joined
    5' to 3')."""
    from Bio.Align import PairwiseAligner, substitution_matrices
    cgx = pd.read_csv(f"{a.sides}/context_genes.tsv", sep="\t")
    cgx = cgx[cgx.rec.isin(set(x.rec))]
    pf = collections.defaultdict(set)
    for line in open(f"{a.sides}/mob.domtbl"):
        if line[0] != "#":
            f = line.split()
            pf[f[0]].add(f[3])
    meta = pd.read_csv(f"{a.sides}/context_meta.tsv", sep="\t").set_index("rec")
    cgx = cgx[cgx.protein.isin(pf.keys())].copy()
    cgx["dom"] = [pf[p] & set(SR_DOM) for p in cgx.protein]
    cgx = cgx[cgx.dom.map(len) > 0]
    cgx["ssr"] = [classify_protein(sorted(pf[p]), int(aa))[0] for p, aa in zip(cgx.protein, cgx.aa_len)]
    cgx["complete"] = [int(("Resolvase" in d and ("Recombinase" in d or "Zn_ribbon_recom" in d)) or s_ == "LSR") for d, s_ in zip(cgx.dom, cgx.ssr)]
    GAPMAX = 200
    genes = []                                     # rows of LSR genes
    for rec, g in cgx.groupby("rec"):
        g = g.sort_values("start")
        cur = None
        for r in g.itertuples():
            if (cur is not None and r.strand == cur["strand"] and r.start - cur["end"] - 1 < GAPMAX and (not cur["complete"] or not r.complete)):
                cur["pieces"].append(r.protein); cur["end"] = max(cur["end"], r.end); cur["aa"] += int(r.aa_len)
                cur["dom"] |= r.dom; cur["complete"] = int("Resolvase" in cur["dom"] and ("Recombinase" in cur["dom"] or "Zn_ribbon_recom" in cur["dom"])) or cur["complete"] or int(r.complete and False)
                continue
            if cur is not None:
                genes.append(cur)
            cur = dict(rec=rec, pieces=[r.protein], start=int(r.start), end=int(r.end), strand=r.strand, aa=int(r.aa_len), dom=set(r.dom), complete=int(r.complete))
        if cur is not None:
            genes.append(cur)
    for gn in genes:
        gn["complete"] = int(("Resolvase" in gn["dom"] and ("Recombinase" in gn["dom"] or "Zn_ribbon_recom" in gn["dom"])) or gn["complete"])
    genes = [gn for gn in genes if gn["complete"]]
    rows = []
    for gn in genes:
        L = int(meta.loc[gn["rec"], "element_len"])
        ins = max(0, min(gn["end"], L) - max(gn["start"], 1) + 1)
        ln = gn["end"] - gn["start"] + 1
        frac = ins / ln
        toward_start = gn["strand"] == "+" and gn["end"] < L / 2 + 0 and gn["start"] < 1        # left of the element, reading right
        toward_end = gn["strand"] == "-" and gn["start"] > L / 2 + 0 and gn["end"] > L           # right of the element, reading left
        end3 = gn["end"] if gn["strand"] == "+" else gn["start"]                                # the 3' end (stop) of the gene
        if frac >= 0.5:
            role = "inside"
        elif ins > 0 and ((gn["strand"] == "+" and gn["end"] > L) or (gn["strand"] == "-" and gn["start"] < 1)):
            role = "own_crossing"
        elif (toward_start and end3 >= 1 - 300) or (toward_end and end3 <= L + 300):
            role = "neighbour"
        else:
            role = "other"
        gn.update(role=role, bp_inside=ins, length=ln, element_len=L, split_orf=int(len(gn["pieces"]) > 1),
                  proteins=";".join(gn["pieces"]), domains=",".join(sorted(gn["dom"])))
        rows.append(gn)
    G = pd.DataFrame(rows)
    G["strand_vs_element"] = ""
    # amino-acid identity of the LSR pairs of an element with >= 2 inside genes
    need = set()
    two = []
    for rec, g in G[G.role.isin(["inside", "own_crossing"])].groupby("rec"):
        if len(g) >= 2:
            two.append(rec)
            for pcs in g.proteins:
                need |= set(pcs.split(";"))
    seqs, name = {}, None
    for line in open(f"{a.sides}/context_proteins.faa"):
        if line[0] == ">":
            name = line[1:].split()[0]
            if name not in need:
                name = None
            else:
                seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    al = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"), open_gap_score=-10, extend_gap_score=-0.5)
    ident = collections.defaultdict(list)
    for rec in two:
        g = G[(G.rec == rec) & G.role.isin(["inside", "own_crossing"])].sort_values("start")
        sq = []
        for r in g.itertuples():
            pcs = r.proteins.split(";")
            if r.strand == "-":
                pcs = pcs[::-1]
            sq.append("".join(seqs[p] for p in pcs))
        for i in range(len(sq)):
            for j in range(i + 1, len(sq)):
                aln = al.align(sq[i], sq[j])[0]
                same = sum(1 for (s0, e0), (s1, e1) in zip(*aln.aligned) for k in range(e0 - s0) if sq[i][s0 + k] == sq[j][s1 + k])
                ident[rec].append(100 * same / min(len(sq[i]), len(sq[j])))
    # per element
    base = x[["rec", "element", "record_uid", "side", "host_group", "habitat", "genome_id", "element_bp", "n_genes_in", "at_trna"]].copy()
    cnt = G.groupby(["rec", "role"]).size().unstack(fill_value=0).reindex(columns=["inside", "own_crossing", "neighbour", "other"], fill_value=0)
    base = base.merge(cnt, left_on="rec", right_index=True, how="left").fillna({"inside": 0, "own_crossing": 0, "neighbour": 0, "other": 0})
    base["n_lsr_inside"] = (base.inside + base.own_crossing).astype(int)
    base["n_lsr_genes_far"] = base.other.astype(int)
    base["neighbour_lsr"] = (base.neighbour > 0).astype(int)
    nb = G[G.role == "neighbour"].groupby("rec").bp_inside.max()
    base["neighbour_overlap_bp"] = base.rec.map(nb).fillna(0).astype(int)
    base["split_orf"] = base.rec.map(G[G.role.isin(["inside", "own_crossing"])].groupby("rec").split_orf.max()).fillna(0).astype(int)
    base["aa_identity_pairs"] = base.rec.map(lambda r: ";".join(f"{v:.1f}" for v in ident.get(r, [])))
    base["n_lsr_class"] = np.where(base.n_lsr_inside >= 2, "two or more", np.where(base.n_lsr_inside == 1, "one", "none"))
    lay = pd.read_csv(f"{a.layout_out or a.fd}/fig3_layout_elements.csv")[["element", "n_lsr_genes"]].rename(columns={"n_lsr_genes": "n_lsr_genes_loose_layout"})
    base = base.merge(lay, on="element", how="left")
    base = base.drop(columns=["inside", "own_crossing", "neighbour", "other"])
    base.to_csv(f"{a.p}/profile_lsr_count.csv", index=False)
    keep = set(base[(base.n_lsr_inside >= 2) | (base.neighbour_lsr == 1)].rec) | {"R15259"}
    G2 = G[G.rec.isin(keep)].drop(columns=["dom", "pieces", "strand_vs_element"]).rename(columns={"aa": "aa_total"})
    G2 = G2.merge(x[["rec", "host_group", "genome_id", "tRNA"]], on="rec", how="left")
    G2.sort_values(["host_group", "rec", "start"]).to_csv(f"{a.p}/profile_lsr_count_genes.csv", index=False)
    # summary per group
    S = []
    for gname, y in base.groupby("host_group"):
        n = len(y)
        S.append(dict(host_group=gname, n_elements=n, no_lsr_gene=int((y.n_lsr_inside == 0).sum()), one=int((y.n_lsr_inside == 1).sum()),
                      two=int((y.n_lsr_inside == 2).sum()), three_or_more=int((y.n_lsr_inside >= 3).sum()), two_or_more=int((y.n_lsr_inside >= 2).sum()),
                      neighbour_lsr=int(y.neighbour_lsr.sum()), two_or_more_or_neighbour=int(((y.n_lsr_inside >= 2) | (y.neighbour_lsr == 1)).sum()),
                      two_or_more_and_neighbour=int(((y.n_lsr_inside >= 2) & (y.neighbour_lsr == 1)).sum()), split_orf_elements=int(y.split_orf.sum()),
                      loose_layout_2plus=int((y.n_lsr_genes_loose_layout >= 2).sum()), loose_layout_n=int(y.n_lsr_genes_loose_layout.notna().sum())))
    S = pd.DataFrame(S).set_index("host_group").loc[GROUPS].reset_index()
    c, o = S.iloc[0], S.iloc[1]
    tab = [[int(c.two_or_more_or_neighbour), int(c.n_elements - c.two_or_more_or_neighbour)], [int(o.two_or_more_or_neighbour), int(o.n_elements - o.two_or_more_or_neighbour)]]
    odds, pf_ = stats.fisher_exact(tab)
    S["fisher_p_two_or_more_or_neighbour_cpr_vs_other"] = [pf_, pf_]
    # The two classes are different things and go in opposite directions (two or more LSR genes in one element: fewer in CPR;
    # an LSR element directly behind it: more in CPR), so each gets its own test; the pooled one above hides both.
    for col in ("two_or_more", "neighbour_lsr"):
        pc = stats.fisher_exact([[int(c[col]), int(c.n_elements - c[col])], [int(o[col]), int(o.n_elements - o[col])]])[1]
        S[f"fisher_p_{col}_cpr_vs_other"] = [pc, pc]
    S.to_csv(f"{a.p}/profile_lsr_count_summary.csv", index=False)
    print("\n== LSR genes per element\n", S.T.to_string())
    idv = [v for vs in ident.values() for v in vs]
    print("aa identity of the LSR pairs (n = %d, elements %d): %s" % (len(idv), len(ident), (f"min {min(idv):.1f} median {np.median(idv):.1f} max {max(idv):.1f}" if idv else "none")))
    print("R15259:", base[base.rec == "R15259"][["n_lsr_inside", "neighbour_lsr", "neighbour_overlap_bp"]].to_dict("records"))
    return base, G


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fd", default=f"{F}/bench/figures/fig3_cpr_indels_2026-11-16")
    ap.add_argument("--p", default=f"{F}/bench/figures/fig_cpr_lsr_profile_2026-11-18")
    ap.add_argument("--sides", default=f"{F}/release/indel_mobility_gene_2026-11-16_sides")
    ap.add_argument("--t4ss", default=f"{F}/cpr_t4ss_lsr/2026-11-16")
    ap.add_argument("--loot", default=f"{HERE}/figures/paper_final_v2/fig_loot/source_data")
    ap.add_argument("--enrich", default=f"{F}/release/cpr_enrichment_2026-11-16")
    ap.add_argument("--cargo-tag", default="", help="read fig3_panel_e_cargo<tag>.csv / fig3_panel_e_cargo_elements<tag>.csv of --fd (e.g. _358: the cargo set = the "
                    "non-redundant elements, bench/fig3_cpr_data.py --cargo-unit cluster)")
    ap.add_argument("--layout-out", default="", help="folder of fig3_layout_*.csv (default: --fd)")
    ap.add_argument("--check", action="store_true", help="also reproduce the merA row of the cargo panel with the window test")
    a = ap.parse_args()
    os.makedirs(a.p, exist_ok=True)
    x = lsr_set(a)
    print("LSR elements:", x.groupby("host_group").size().to_dict(), "| at a tRNA 3' end:", x.groupby("host_group").at_trna.sum().to_dict())
    layout_outputs(a, layout(a, x))
    carry(a, x)
    lsr_count(a, x)
    if a.check:
        check_merA(a)


if __name__ == "__main__":
    main()
