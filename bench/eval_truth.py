"""Score caller VCFs and a Finddel candidate table against a simulated truth.tsv (0-based).

Detection rule: a truth event is detected by a caller if a call of the same class lies within `tol` bp of
the truth breakpoint. Class DEL matches DEL; class INS matches INS, DUP or BND. For Finddel, DEL matches
BIG_*_DEL rows and INS matches BIG_CIGAR_INS, BIG_SPLIT_INS, INS_PAIR or CLIP_* rows. The reported size
(or size lower bound) is printed next to each detection.
Usage: python bench/eval_truth.py --truth truth.tsv --finddel sim.big1k.tsv --vcf name=path ... [--tol 1000]
"""
import argparse
import pandas as pd
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from compare_calls import read_vcf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True); ap.add_argument("--finddel"); ap.add_argument("--vcf", action="append", default=[])
    ap.add_argument("--tol", type=int, default=1000); ap.add_argument("--min-support", type=int, default=2)
    ap.add_argument("--csv", help="also write a machine-readable per-event table here")
    a = ap.parse_args()
    truth = pd.read_csv(a.truth, sep="\t")
    callers = {}
    for spec in a.vcf:
        n, p = spec.split("=", 1); callers[n] = read_vcf(p, 50)
    fd = None
    if a.finddel:
        fd = pd.read_csv(a.finddel, sep="\t"); fd = fd[(fd.edge == 0) & (fd.support >= a.min_support)]
    rows = []
    for t in truth.itertuples():
        t_ins = int(getattr(t, "ins_size", 0) or 0)
        row = dict(type=t.type, start=int(t.start), end=int(t.end), size=int(t.size))
        if t.type == "REP":
            row["size"] = f"{int(t.size)}d/{t_ins}i"
        if fd is not None:
            if t.type == "DEL":
                hit = fd[fd["type"].str.contains("DEL") & ((fd.start - t.start).abs() <= a.tol)]
            elif t.type == "REP":
                hit = fd[fd["type"].isin(["REP", "REP_PAIR", "INS", "INS_PAIR", "BIG_CIGAR_DEL", "BIG_SPLIT_DEL", "CLIP_R_ONLY"]) & ((fd.start - t.start).abs() <= a.tol)]
            elif t.type == "INV":
                hit = fd[fd["type"].isin(["INV", "INV_JUNCTION", "INV_REPEAT"]) & ((fd.start - t.start).abs() <= a.tol)]
            else:
                hit = fd[fd["type"].isin(["INS", "BIG_CIGAR_INS", "BIG_SPLIT_INS", "INS_PAIR", "CLIP_L_ONLY", "CLIP_R_ONLY"]) & ((fd.start - t.start).abs() <= a.tol)]
            if len(hit):
                pref = hit[hit["type"] == "REP"] if t.type == "REP" and (hit["type"] == "REP").any() else hit
                best = pref.sort_values("support", ascending=False).iloc[0]
                if t.type == "INV":
                    pure = hit[hit["type"] == "INV"]
                    if len(pure):
                        b0 = pure.iloc[0]; ok = abs(b0["size"] - t.size) <= 0.1 * t.size
                        row["Finddel"] = f"yes (INV, size {int(b0['size'])}{'' if ok else ' (inexact)'}, {int(b0.support)} reads)"
                    else:
                        row["Finddel"] = f"yes ({best['type']} only, {int(hit.support.max())} reads)"
                elif t.type == "REP":
                    if best["type"] == "REP":
                        sz = f"{int(best['size'])}d/{int(best['ins_size'])}i"
                        ok = abs(best["size"] - t.size) <= 0.1 * t.size and abs(best["ins_size"] - t_ins) <= 0.1 * max(t_ins, 1)
                        sz += "" if ok else " (inexact)"
                    else:
                        sz = f"{best['type']} only, >={int(best['size'])}"
                    row["Finddel"] = f"yes ({best['type']}, {sz}, {int(hit.support.max())} reads)"
                elif isinstance(getattr(t, "allele", ""), str) and getattr(t, "allele", ""):
                    # multi-allelic site: this truth row is ONE allele; it is found when a row of the site has the
                    # allele's size (exact rows +-10 %) or, for unbridged rows, a lower bound not above it
                    exact = hit[hit["type"].isin(["INS", "BIG_CIGAR_INS", "BIG_SPLIT_INS"]) & ((hit["size"] - t.size).abs() <= 0.1 * t.size)]
                    lower = hit[hit["type"].isin(["INS_PAIR"]) & (hit["size"] <= 1.05 * t.size)]
                    if len(exact):
                        b0 = exact.sort_values("support", ascending=False).iloc[0]
                        row["Finddel"] = f"yes (INS allele, size {int(b0['size'])}, {int(b0.support)} reads)"
                    elif len(lower):
                        b0 = lower.sort_values("support", ascending=False).iloc[0]
                        row["Finddel"] = f"yes (INS_PAIR, size >={int(b0['size'])}, {int(b0.support)} reads)"
                    else:
                        sizes = ",".join(str(int(x)) for x in hit["size"].head(3))
                        row["Finddel"] = f"site only (rows of size {sizes}, no row matches this allele)"
                    row["allele"] = t.allele
                else:
                    exact = hit[hit["type"].isin(["INS", "BIG_CIGAR_INS", "BIG_CIGAR_DEL", "BIG_SPLIT_DEL"])]
                    sz = f"{int(exact.iloc[0]['size'])}" if len(exact) else f">={int(best['size'])}"
                    row["Finddel"] = f"yes ({best['type'].replace('BIG_', '')}, size {sz}, {int(hit.support.max())} reads)"
            else:
                row["Finddel"] = "no"
        for n, df in callers.items():
            cls = ["DEL"] if t.type == "DEL" else (["DEL", "INS", "DUP", "BND"] if t.type == "REP" else (["INV", "BND"] if t.type == "INV" else ["INS", "DUP", "BND"]))
            hit = df[(df.contig == t.contig) & df.type.isin(cls) & ((df.start - t.start).abs() <= a.tol)]
            row[n] = ", ".join(f"{h.type} {h.size}" + (f" [{h.filter}]" if h.filter not in ("PASS", ".") else "") for h in hit.itertuples()) if len(hit) else "no"
        rows.append(row)
    res = pd.DataFrame(rows)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(res.to_string(index=False))
    if a.csv:
        flat = res.copy()
        for c in flat.columns:
            if c in ("type", "start", "end", "size"):
                continue
            flat[c + "_detected"] = flat[c] != "no"
            if c == "Finddel":
                flat["Finddel_exact_size"] = flat[c].str.startswith("yes") & ~flat[c].str.contains(">=") & ~flat[c].str.contains("inexact")
        flat.to_csv(a.csv, index=False)
    print("\nrecall:", {c: f"{(res[c] != 'no').sum()}/{len(res)}" for c in res.columns if c not in ("type", "start", "end", "size", "allele")})
    if "allele" in res.columns and res["allele"].notna().any() and "Finddel" in res.columns:
        al = res[res["allele"].notna()]
        found = al["Finddel"].str.startswith("yes")
        exact = al["Finddel"].str.contains("INS allele")
        sites = al.groupby("start")["Finddel"].apply(lambda v: v.str.startswith("yes").any())
        print(f"multi-allelic sites: {int(sites.sum())}/{len(sites)} sites with >= 1 allele found; alleles found {int(found.sum())}/{len(al)}, "
              f"exact size {int(exact.sum())}/{len(al)}, collapsed (site seen but allele missing) {int((~found & al['Finddel'].str.startswith('site only')).sum())}")
    # false positives: caller calls >= 1 kb not within tol of any truth event
    for n, df in callers.items():
        big = df[df["size"] >= 1000]
        fp = [c for c in big.itertuples() if not ((truth.start - c.start).abs() <= a.tol).any()]
        print(f"{n}: {len(fp)} calls >= 1 kb not matching truth", [(c.type, c.start, c.size, c.filter) for c in fp][:6])
    if fd is not None:
        big = fd[(fd["size"] >= 1000) & ~fd["type"].str.startswith("CLIP")]
        fp = [c for c in big.itertuples() if not ((truth.start - c.start).abs() <= a.tol).any()]
        print(f"Finddel: {len(fp)} INS_PAIR/BIG rows >= 1 kb not matching truth", [(c.type, c.start, c.size, c.support) for c in fp][:6])


if __name__ == "__main__":
    main()
