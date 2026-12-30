"""Complete LOOT (Rfam RF03000) calls for every gene of the CPR LSR tree (genes.tsv).

genes.tsv has loot_n only for genes inside InDels. Genome genes (source = genome) get LOOT from the genome-wide stock
cmsearch hits at or above the Rfam gathering threshold (46.4 bits; 96 hits, rows below GA are sub-threshold cmsearch
hits kept in the same file and are NOT used): a gene has LOOT when a GA hit lies within WINDOW bp (distance between the
nearest ends). A hit within the window of several genes is assigned to the nearest gene only. indel_only genes keep
their element-based loot_n > 0.

usage: python bench/cpr_all_lsr_loot_complete.py <W = cpr_all_lsr/2026-11-16> <stock_hits_cpr.tsv> <out dir>
Writes gene_loot.tsv (gene, loot, rule, nearest hit, distance, ...), loot_checks.txt.
"""
import sys, os
import pandas as pd
GA = 46.4; WINDOW = int(sys.argv[4]) if len(sys.argv) > 4 else 10000   # bp; default 10 kb (shuai 2026-11-17, was 15 kb)

def main():
    W, hits, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    g = pd.read_csv(W + "/genes.tsv", sep="\t", keep_default_na=False)
    h = pd.read_csv(hits, sep="\t", keep_default_na=False)
    log = []
    log.append(f"hit rows {len(h)}; bits >= {GA} (GA): {(h.bits >= GA).sum()}; below GA (sub-threshold, unused): {(h.bits < GA).sum()}")
    h = h[h.bits >= GA].reset_index(drop=True)
    h["hit_id"] = [f"{r.target}:{r.b}-{r.e}{r.strand}" for r in h.itertuples()]
    gg = g[g.source == "genome"].copy()
    gg["b"] = gg.begin.astype(int); gg["e"] = gg.end.astype(int)
    # distance of every (hit, gene) pair in the same genome
    pairs = []
    for r in h.itertuples():
        for q in gg[gg.genome == r.target].itertuples():
            d = max(0, max(q.b, int(r.b)) - min(q.e, int(r.e)))
            pairs.append((r.hit_id, q.gene, d))
    pr = pd.DataFrame(pairs, columns=["hit_id", "gene", "dist"])
    near = pr[pr.dist <= WINDOW]
    best = near.sort_values(["hit_id", "dist", "gene"]).groupby("hit_id").first().reset_index()
    multi = near.groupby("hit_id").size()
    n_multi = int((multi > 1).sum())
    n_no = int((~h.hit_id.isin(near.hit_id)).sum())
    log.append(f"GA hits in genomes with no LSR gene within {WINDOW} bp: {n_no}; GA hits within the window of >= 2 LSR genes: {n_multi} (assigned to the nearest only)")
    log.append(f"GA hits whose target genome has no gene in genes.tsv: {int((~h.target.isin(g.genome)).sum())}")
    assigned = best.groupby("gene").agg(n_hits=("hit_id", "size"), nearest_hit=("hit_id", "first"), distance=("dist", "min"))
    bits = h.set_index("hit_id").bits
    rows = []
    for r in g.itertuples():
        if r.source == "genome":
            if r.gene in assigned.index:
                a = assigned.loc[r.gene]; loot, nh, d = 1, a.nearest_hit, int(a.distance)
            else:
                loot, nh, d = 0, "", ""
            rule = f"genome GA hit within {WINDOW // 1000} kb"
            # nearest GA hit of any distance in the same genome, for the record
        else:
            loot = int(r.loot_n != "" and float(r.loot_n) > 0); nh, d, rule = "", "", "element loot_n > 0"
        rows.append((r.gene, r.source, r.genome, int(r.in_indel), loot, rule, nh, d,
                     bits.get(nh, "") if nh else "", r.loot_n))
    o = pd.DataFrame(rows, columns=["gene", "source", "genome", "in_indel", "loot", "rule", "nearest_hit", "distance_bp", "hit_bits", "loot_n_element"])
    o.to_csv(out + "/gene_loot.tsv", sep="\t", index=False)
    # agreement for genome genes that are also in an InDel
    b = o[(o.source == "genome") & (o.in_indel == 1)].copy()
    b["el"] = b.loot_n_element.map(lambda x: int(x != "" and float(x) > 0))
    ct = pd.crosstab(b.loot, b.el)
    log.append(f"genome genes also in an InDel: {len(b)}; genome-rule vs element-rule agree: {(b.loot == b.el).sum()} ({(b.loot == b.el).mean():.3f})")
    log.append("crosstab rows genome rule (0/1), cols element rule (0/1):\n" + ct.to_string())
    log.append(f"LOOT genes total {int(o.loot.sum())} of {len(o)}; genome genes {int(o[o.source=='genome'].loot.sum())}; indel_only {int(o[o.source=='indel_only'].loot.sum())}")
    open(out + "/loot_checks.txt", "w").write("\n".join(log) + "\n")
    print("\n".join(log))

if __name__ == "__main__":
    main()
