#!/usr/bin/env python
"""Source data of the supplementary figure on the LOOT RNA (Rfam RF03000; shuai 2026-11-15: "一张独立的大图，作为附图").
Nothing is searched or mapped here: every input is a table of the earlier LOOT work.

  a  LOOT on the InDels: the LOOT-carrying InDel segments of release/loot_lsr_indels_2026-11-13 (cmsearch --cut_ga on
     every release InDel sequence, bench/loot_lsr_gbk.py: manifest.txt + not_included.txt) joined to the events and the
     non-redundant elements of Figure 2 / Figure 3 (an element carries a LOOT when its chosen record side does, the record
     of fig3_elements.csv; bench/element_filter.py);
     and the genome scan of loot_release/2026-11-11 (bench/loot_release_stats.py): genomes with a LOOT per host group
  b, c  the distinct LOOT loci of the 95 release CPR genomes with their nearest LSR and flanking genes, and the nulls
     (bench/figures/loot_slide_release, bench/loot_release_stats.py); here with Wilson intervals and binomial tests
  d  the consensus structure table of the same folder
  e  strand-resolved RNA-seq depth of the LOOT loci with reads, public metatranscriptomes (bench/loot_rna_quant.py;
     NZ groundwater, Gios 2023, six runs pooled; the digester locus of Kuroda 2024), and the enrichment test
  f  the ends of the sense fragments at the best covered locus (bench/loot_rna_ends.py) and the sequence behind LOOT

usage (env sv_bench): python bench/supp_loot_data.py [--out DIR]
"""
import argparse, os, shutil
import numpy as np
import pandas as pd
from scipy import stats
import cpr_names

F = "/groups/banfield/projects/multienv/findel"
GROUPS = ["CPR", "DPANN", "bacteria (other)", "archaea (other)", "virus"]
WIN = (-300, 500)                     # nt around the LOOT 5' end drawn in panel e
WIDE = (-2000, 2000)                                    # the example locus of panel e with its neighbouring genes


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, c - h), min(1.0, c + h)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=f"{F}/bench/figures/supp_loot_rna")
    ap.add_argument("--loot-indels", default=f"{F}/release/loot_lsr_indels_2026-11-13")
    ap.add_argument("--loot-release", default=f"{F}/loot_release/2026-11-11")
    ap.add_argument("--slide", default=f"{F}/bench/figures/loot_slide_release")
    ap.add_argument("--fig2", default=f"{F}/bench/figures/indel_landscape")
    ap.add_argument("--fig3", default=f"{F}/bench/figures/fig3_cpr_indels")
    ap.add_argument("--rna", default=f"{F}/loot_rna/2026-11-13/study")
    ap.add_argument("--example", default="LOOT_35")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    # ------------------------------------------------------------------ a: LOOT on the InDels and in the genomes
    m = pd.read_csv(f"{a.loot_indels}/manifest.txt", sep="\t")
    ni = pd.read_csv(f"{a.loot_indels}/not_included.txt", sep="\t")
    rel = lambda d: d[d.source.str.startswith("release")]          # noqa: E731  (the curated round is not a release record)
    seg = pd.concat([rel(m).assign(lsr_in_segment=1)[["record_uid", "segment", "loot_bits", "lsr_in_segment"]],
                     rel(ni).assign(lsr_in_segment=0)[["record_uid", "segment", "loot_bits", "lsr_in_segment"]]])
    seg = seg.groupby(["record_uid", "segment"], as_index=False).agg(n_loot=("loot_bits", "size"), loot_bits=("loot_bits", "max"),
                                                                      lsr_in_segment=("lsr_in_segment", "max"))
    # the search table names a REP sequence <record_uid>|removed or |inserted; every hit must be a segment of the manifest
    tbl = {tuple(t.rsplit("|", 1)) if t.rsplit("|", 1)[-1] in ("removed", "inserted") else (t, None)
           for t in (l.split()[0] for l in open(f"{a.loot_indels}/release_indels_RF03000.tbl") if l[0] != "#")}
    have = set(zip(seg.record_uid, seg.segment))
    assert all((u, sd) in have if sd else u in set(seg.record_uid) for u, sd in tbl) and len(tbl) == len(seg), \
        "the cmsearch table and the manifest hold different segments"
    ev = pd.read_csv(f"{a.fig2}/panel_b_events.csv", low_memory=False, dtype={"sample": str})
    ev = ev[ev.set == "survey"]
    seg = seg.merge(ev[["record_uid", "side", "element", "host_group", "mobility_gene"]].rename(columns={"side": "segment"}),
                    on=["record_uid", "segment"], how="left")
    seg["figure2_event"] = seg.element.notna().astype(int)
    seg.to_csv(f"{a.out}/supp_loot_a_segments.csv", index=False)
    el = pd.read_csv(f"{a.fig3}/fig3_elements.csv", low_memory=False)
    el = el[["element", "record_uid", "side", "host_group", "habitat", "genome_id", "mobility_gene", "event_bp", "tax_phylum",
             "cellular_tyrosine_only", "at_trna"]].merge(
        seg[["record_uid", "segment", "loot_bits"]].assign(loot_segments=1).rename(columns={"segment": "side"}),
        on=["record_uid", "side"], how="left")
    el.insert(el.columns.get_loc("loot_bits"), "loot_segments", el.pop("loot_segments"))
    el["loot"] = el.loot_segments.notna().astype(int)
    other = sorted(set(seg[seg.figure2_event == 1].element) & set(el[el.loot == 0].element))
    print("elements with a LOOT on another record side only (not counted):", other)
    el.to_csv(f"{a.out}/supp_loot_a_elements.csv", index=False)
    rows = []
    for g, c, lab in (("CPR", "LSR", "CPR, LSR elements"), ("bacteria (other)", "LSR", "other bacteria, LSR elements"),
                      ("CPR", "DDE_IS_transposase", "CPR, transposase-only elements")):
        x = el[(el.host_group == g) & (el.mobility_gene == c)]
        lo, hi = wilson(int(x.loot.sum()), len(x))
        rows.append(dict(block="elements", group=lab, host_group=g, mobility_gene=c, with_loot=int(x.loot.sum()), n=len(x),
                         share=x.loot.mean(), ci_lo=lo, ci_hi=hi))
    gs = pd.read_csv(f"{a.loot_release}/genomes_scanned.tsv", sep="\t")
    hits = []
    for i in sorted(gs.chunk.unique()):
        hits += [l.split()[0] for l in open(f"{a.loot_release}/chunks/chunk_{i}.tbl") if l[0] != "#"]
    gs["loot_hits"] = gs.genome_id.map(pd.Series(hits).value_counts()).fillna(0).astype(int)
    gs.to_csv(f"{a.out}/supp_loot_a_genomes.csv", index=False)
    for g in GROUPS:
        x = gs[gs.host_group == g]
        k = int((x.loot_hits > 0).sum())
        lo, hi = wilson(k, len(x))
        rows.append(dict(block="genomes", group=g, host_group=g, mobility_gene="", with_loot=k, n=len(x), share=k / len(x), ci_lo=lo,
                         ci_hi=hi, loot_hits=int(x.loot_hits.sum())))
    sa = pd.DataFrame(rows)
    sa.to_csv(f"{a.out}/supp_loot_a_summary.csv", index=False)
    cl, ob = sa.iloc[0], sa.iloc[1]
    p_el = stats.fisher_exact([[cl.with_loot, cl.n - cl.with_loot], [ob.with_loot, ob.n - ob.with_loot]])[1]
    print(sa.to_string(index=False))
    print(f"a: LOOT segments of the release {len(seg)} ({int(seg.n_loot.sum())} LOOT), events of Figure 2: {int(seg.figure2_event.sum())}; "
          f"not an event: {seg[seg.figure2_event == 0][['record_uid', 'segment']].values.tolist()}; LOOT elements {int(el.loot.sum())}; "
          f"by class {el[el.loot == 1].groupby(['host_group', 'mobility_gene']).size().to_dict()}; CPR LSR vs other bacteria LSR, Fisher P = {p_el:.2g}")

    # ------------------------------------------------------------------ b, c: the loci and the nulls
    lo_ = pd.read_csv(f"{a.slide}/loot_slide_loci_source_data.csv")
    nu = pd.read_csv(f"{a.slide}/loot_slide_null_source_data.csv")
    # ggKbase group of the genome next to its GTDB class (shuai 2026-12-18: the CPR lineage name of every figure; tax_class stays = GTDB class); the loci of
    # this table are CPR genomes (loot_release_stats.py), a genome without a name raises KeyError
    lo_.insert(list(lo_.columns).index("tax_class") + 1, "ggkbase_broad_group", lo_.genome.map(cpr_names.group))
    lo_.to_csv(f"{a.out}/supp_loot_bc_loci.csv", index=False)
    t = []
    for r in nu.itertuples():
        l, h = wilson(r.observed_k, r.observed_n)
        p0 = r.null_k / r.null_n
        t.append(dict(test=r.test, parameter=r.parameter, observed_k=r.observed_k, observed_n=r.observed_n, share=r.observed_k / r.observed_n,
                      ci_lo=l, ci_hi=h, null_k=r.null_k, null_n=r.null_n, null_share=p0,
                      p_binomial_greater=stats.binomtest(int(r.observed_k), int(r.observed_n), p0, alternative="greater").pvalue,
                      null_definition=r.null_definition))
    n15 = lo_[lo_.nearest_LSR_distance_bp.notna() & (lo_.nearest_LSR_distance_bp <= 15000)]
    cnt = dict(loci=len(lo_), lsr_within_15kb=len(n15), lsr_other_strand=int((n15.LSR_strand_relative_to_LOOT == "opposite").sum()),
               gene_before_other_strand=int((lo_.upstream_gene_strand_relative_to_LOOT == "-").sum()),
               gene_after_loot_strand=int((lo_.downstream_gene_strand_relative_to_LOOT == "+").sum()),
               divergent=int((lo_.arrangement == "divergent").sum()),
               median_gap_before_bp=float(lo_.upstream_gap_bp.median()), median_gap_after_bp=float(lo_.downstream_gap_bp.median()),
               median_lsr_distance_bp=float(n15.nearest_LSR_distance_bp.median()))
    # loci of the genome scan that lie on an InDel: a member hit inside a removed segment of the release
    rem = rel(m)[rel(m).segment == "removed"][["genome_id", "start", "end"]].drop_duplicates()
    on = 0
    for r in lo_.itertuples():
        hit = False
        for h_ in str(r.member_hits).split(";"):
            g_, p_ = h_.rsplit(":", 1)
            hit |= ((rem.genome_id == g_) & (rem.start <= int(p_)) & (rem.end >= int(p_))).any()
        on += hit
    cnt["loci_inside_a_deletion_of_the_release"] = int(on)
    cnt["loot_segments_inserted_only"] = int((seg.segment == "inserted").sum())
    pd.DataFrame(t).to_csv(f"{a.out}/supp_loot_bc_tests.csv", index=False)
    pd.DataFrame([cnt]).to_csv(f"{a.out}/supp_loot_c_counts.csv", index=False)
    print(pd.DataFrame(t)[["test", "parameter", "observed_k", "observed_n", "null_share", "p_binomial_greater"]].to_string(index=False))
    print("c:", cnt)

    # ------------------------------------------------------------------ d: structure
    shutil.copy(f"{a.slide}/loot_slide_structure_source_data.csv", f"{a.out}/supp_loot_d_structure.csv")
    shutil.copy(f"{a.slide}/loot_slide_meta.json", f"{a.out}/supp_loot_meta.json")

    # ------------------------------------------------------------------ e: transcription
    prof, loci_e, enr = [], [], []
    for study, label in (("nz_groundwater", "groundwater"), ("kuroda_digester", "digester")):
        S = f"{a.rna}/{study}"
        ll = pd.read_csv(f"{S}/annot/loot_loci.tsv", sep="\t")
        calls = pd.read_csv(f"{S}/quant/loot_calls.tsv", sep="\t").set_index("locus")
        q = pd.read_csv(f"{S}/quant/quant.tsv", sep="\t")
        q = q[(q["sample"] == "POOLED") & (q.tier == "q20")]
        ctrl = q[q.type.isin(["ncRNA"]) & ~q.name.str.startswith("LOOT")].groupby("genome").sense_depth.max()
        e = pd.read_csv(f"{S}/quant/loot_enrichment.tsv", sep="\t")
        enr.append(e[e["sample"] == "POOLED"].assign(study=label))
        keep = [r for r in ll.itertuples() if calls.pooled_sense_depth[r.locus] > 0 or calls.pooled_antisense_depth[r.locus] > 0]
        for r in ll.itertuples():
            loci_e.append(dict(study=label, locus=r.locus, genome=r.genome, contig=r.contig, start=r.start, end=r.end, strand=r.strand,
                               bits=r.score, pooled_sense_depth=calls.pooled_sense_depth[r.locus],
                               pooled_antisense_depth=calls.pooled_antisense_depth[r.locus],
                               genome_max_control_rna_depth=float(ctrl.get(r.genome, np.nan)), lsr_within_15kb=r.lsr_within_15kb,
                               lsr_orientation=r.lsr_orientation, downstream_gap=r.downstream_gap))
        want = {r.locus: r for r in keep}
        for chunk in pd.read_csv(f"{S}/quant/profiles.tsv", sep="\t", chunksize=400000):
            c = chunk[(chunk["sample"] == "POOLED") & chunk.locus.isin(want)]
            for lc, x in c.groupby("locus"):
                r = want[lc]
                relp = (x.pos - r.start) if r.strand == "+" else (r.end - x.pos)
                ok = (relp >= WIN[0]) & (relp <= WIN[1])
                prof.append(pd.DataFrame(dict(study=label, locus=lc, rel_pos=relp[ok], sense=x.sense[ok], antisense=x.antisense[ok])))
    prof = pd.concat(prof).sort_values(["study", "locus", "rel_pos"])
    prof.to_csv(f"{a.out}/supp_loot_e_profiles.csv", index=False)
    le = pd.DataFrame(loci_e)
    le["loot_length"] = le.end - le.start + 1
    le.to_csv(f"{a.out}/supp_loot_e_loci.csv", index=False)
    enr = pd.concat(enr)
    enr.to_csv(f"{a.out}/supp_loot_e_enrichment.csv", index=False)
    gw = le[le.study == "groundwater"]
    det = gw[gw.genome_max_control_rna_depth >= 1]
    print(enr.to_string(index=False))
    print(f"e: groundwater loci {len(gw)}, with sense reads {int((gw.pooled_sense_depth > 0).sum())}, with antisense reads "
          f"{int((gw.pooled_antisense_depth > 0).sum())}; loci in a genome whose control RNA (tmRNA / RNase P / SRP) is at >= 1x: {len(det)}, "
          f"of them with sense reads {int((det.pooled_sense_depth > 0).sum())}; loci with a profile: {prof.groupby('study').locus.nunique().to_dict()}")
    # the genes of the example window, in LOOT coordinates
    S = f"{a.rna}/nz_groundwater"
    ex = le[le.locus == a.example].iloc[0]
    ft = pd.read_csv(f"{S}/annot/features.tsv", sep="\t").fillna("")
    ft = ft[ft.contig == ex.contig]
    g = []
    for r in ft.itertuples():
        s, e_ = ((r.start - ex.start, r.end - ex.start) if ex.strand == "+" else (ex.end - r.end, ex.end - r.start))
        if e_ >= WIN[0] and s <= WIN[1]:
            g.append(dict(locus=a.example, type=r.type, name=r.name, note=r.note, rel_start=s, rel_end=e_,
                          strand_relative_to_LOOT="+" if r.strand == ex.strand else "-"))
    pd.DataFrame(g).to_csv(f"{a.out}/supp_loot_e_genes.csv", index=False)

    # the example locus in a wider window (shuai 2026-11-15: "LOOT 附近其他基因有表达的吗？可以也画进去，作为参考"): the pooled depth by
    # strand over WIDE, every gene of the window with its mean depth on its own strand, and the reference RNAs of the same
    # genome (control ncRNAs, the LSR of the locus) from the pooled q20 quantification
    wide = []
    for chunk in pd.read_csv(f"{S}/quant/profiles.tsv", sep="\t", chunksize=400000):
        c = chunk[(chunk["sample"] == "POOLED") & (chunk.locus == a.example)]
        relp = ex.end - c.pos if ex.strand == "-" else c.pos - ex.start
        ok = (relp >= WIDE[0]) & (relp <= WIDE[1])
        wide.append(pd.DataFrame(dict(locus=a.example, rel_pos=relp[ok], sense=c.sense[ok], antisense=c.antisense[ok])))
    wide = pd.concat(wide).sort_values("rel_pos")
    assert len(wide) == WIDE[1] - WIDE[0] + 1, "the stored profile does not cover the wide window"
    wide.to_csv(f"{a.out}/supp_loot_e_wide_profile.csv", index=False)
    dep = wide.set_index("rel_pos")
    gw_ = []
    for r in ft.itertuples():
        s, e_ = ((r.start - ex.start, r.end - ex.start) if ex.strand == "+" else (ex.end - r.end, ex.end - r.start))
        if e_ >= WIDE[0] and s <= WIDE[1]:
            own = "sense" if r.strand == ex.strand else "antisense"
            x = dep.loc[max(s, WIDE[0]):min(e_, WIDE[1])]
            gw_.append(dict(locus=a.example, type=r.type, name=r.name, note=r.note, rel_start=s, rel_end=e_,
                            strand_relative_to_LOOT="+" if r.strand == ex.strand else "-", positions_in_window=len(x),
                            mean_depth_own_strand=round(float(x[own].mean()), 3), mean_depth_other_strand=round(float(x["antisense" if own == "sense" else "sense"].mean()), 3)))
    gw_ = pd.DataFrame(gw_)
    gw_.to_csv(f"{a.out}/supp_loot_e_wide_genes.csv", index=False)
    q = pd.read_csv(f"{S}/quant/quant.tsv", sep="\t")
    q = q[(q["sample"] == "POOLED") & (q.tier == "q20") & (q.genome == ex.genome)]
    ref = q[(q.type == "ncRNA") | (q.name == a.example) | (q.role == f"LSR of {a.example}")].copy()
    ref["distance_to_example_bp"] = [max(r.start - ex.end, ex.start - r.end, 0) if r.contig == ex.contig else np.nan for r in ref.itertuples()]
    ref[["genome", "contig", "type", "name", "role", "start", "end", "strand", "length", "sense_depth", "antisense_depth", "distance_to_example_bp",
         "genome_cds_fraction_expressed", "note"]].to_csv(f"{a.out}/supp_loot_e_reference.csv", index=False)
    print(f"e, wide window {WIDE}: genes\n{gw_[['type', 'name', 'rel_start', 'rel_end', 'strand_relative_to_LOOT', 'mean_depth_own_strand', 'mean_depth_other_strand']].to_string(index=False)}")
    print(ref[["type", "name", "role", "sense_depth", "antisense_depth", "distance_to_example_bp", "genome_cds_fraction_expressed"]].to_string(index=False))

    # ------------------------------------------------------------------ f: fragment ends and the sequence behind LOOT
    fe = pd.read_csv(f"{S}/quant/fragment_ends.tsv", sep="\t")
    fe = fe[fe.locus == a.example]
    fe.to_csv(f"{a.out}/supp_loot_f_fragments.csv", index=False)
    seq, on_ = [], False
    for l in open(f"{S}/annot/loot_genomes.fna"):
        if l[0] == ">":
            if on_:
                break
            on_ = l[1:].split()[0] == ex.contig
        elif on_:
            seq.append(l.strip())
    seq = "".join(seq).upper()
    assert seq, "the contig of the example locus is not in loot_genomes.fna"
    comp = str.maketrans("ACGT", "UGCA")
    L = int(ex.loot_length)
    if ex.strand == "+":
        s = seq[ex.end - 20:ex.end + 60].replace("T", "U")
    else:
        s = seq[ex.start - 1 - 60:ex.start - 1 + 20].translate(comp)[::-1]
    pd.DataFrame(dict(locus=a.example, pos_vs_loot_3p=np.arange(-19, 61), nt=list(s))).to_csv(f"{a.out}/supp_loot_f_sequence.csv", index=False)
    n = int(fe.pairs.sum())
    wm = lambda c: float(np.average(fe[c], weights=fe.pairs))       # noqa: E731
    print(f"f: {a.example} {n} sense fragments ({len(fe)} distinct, PCR duplicates not removed); 5' end vs LOOT 5' end: median "
          f"{np.median(np.repeat(fe.start_vs_loot_5p, fe.pairs)):.0f}, range {fe.start_vs_loot_5p.min()} .. {fe.start_vs_loot_5p.max()}; 3' end vs LOOT "
          f"3' end: median {np.median(np.repeat(fe.end_vs_loot_3p, fe.pairs)):.0f}, range {fe.end_vs_loot_3p.min()} .. {fe.end_vs_loot_3p.max()}; "
          f"fragment length median {np.median(np.repeat(fe.length, fe.pairs)):.0f}; mean start {wm('start_vs_loot_5p'):.1f}, LOOT length {L}")
    print("sequence around the LOOT 3' end (-19 .. +60):", s)
    print("source data:", a.out)


if __name__ == "__main__":
    main()
