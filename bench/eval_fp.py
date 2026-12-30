"""False-positive evaluation on a repeat-laden simulation.

Every call that is not within --tol of a truth event is a false positive. Calls are read from VCFs (Finddel's own
VCF included, so what is scored is the deliverable). For each caller the FPs are broken down by SVTYPE, by size
class (50 bp-1 kb / >= 1 kb) and by the repeat feature they fall in (repeats.tsv from add_repeats.py).
Finddel FPs are additionally broken down by SUPPORT so the effect of a support filter is visible.

usage: eval_fp.py --truth truth.tsv --repeats repeats.tsv --vcf finddel=x.vcf --vcf sniffles=y.vcf ... [--csv out.csv]
"""
import argparse, os, re, sys
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402


def read_vcf(path, min_size=50):
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
        vt = info.get("SVTYPE", "")
        if not vt:
            continue
        if vt == "BND":
            size = int(info.get("PARTIAL_R", info.get("PARTIAL_L", "0")).split(",")[0] or 0)
        else:
            try:
                size = abs(int(str(info.get("SVLEN", "0")).split(",")[0]))
            except ValueError:
                size = 0
            if size == 0 and "END" in info:
                size = abs(int(info["END"]) - int(f[1]))
        sup = info.get("SUPPORT", info.get("RE", info.get("SUPPORT_READS", "")))
        try:
            sup = int(str(sup).split(",")[0])
        except ValueError:
            sup = None
        rows.append(dict(contig=f[0], pos=int(f[1]), type=vt, size=size, filter=f[6], support=sup))
    df = pd.DataFrame(rows, columns=["contig", "pos", "type", "size", "filter", "support"])
    return df[df["size"] >= min_size] if len(df) else df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True); ap.add_argument("--repeats", required=True)
    ap.add_argument("--vcf", action="append", default=[]); ap.add_argument("--tol", type=int, default=1000)
    ap.add_argument("--csv")
    a = ap.parse_args()
    truth = pd.read_csv(a.truth, sep="\t")
    rep = pd.read_csv(a.repeats, sep="\t")

    def feature(pos):
        hit = rep[(rep.start - a.tol <= pos) & (pos <= rep.end + a.tol)]
        return hit.iloc[0].family if len(hit) else "outside repeats"

    all_rows = []
    for spec in a.vcf:
        name, path = spec.split("=", 1)
        df = read_vcf(naming.resolve_vcf(path))   # either spelling of a Finddel VCF
        df["is_fp"] = pd.Series([not ((truth.start - p).abs() <= a.tol).any() for p in df.pos] if len(truth) else [True] * len(df), index=df.index, dtype=bool)
        df["feature"] = df.pos.map(feature)
        df["kind"] = df.feature.map(lambda f: "outside repeats" if f == "outside repeats" else f.split("_")[0])
        df["size_class"] = pd.cut(df["size"], [0, 999, 10**9], labels=["50bp-1kb", ">=1kb"])
        df.insert(0, "caller", name)
        all_rows.append(df)
        fp = df[df.is_fp.astype(bool)]
        print(f"== {name}: {len(df)} calls >= 50 bp, {len(fp)} false positives ({(fp['size'] >= 1000).sum()} >= 1 kb), "
              f"{len(df) - len(fp)} matching truth")
        if len(fp):
            print(pd.crosstab(fp.type, fp.size_class).to_string())
            print("by repeat kind:", fp.kind.value_counts().to_dict())
            if naming.normalize_tool(name).lower().startswith("finddel") and fp.support.notna().any():
                s = fp.support.fillna(0).astype(int)
                print("Finddel FP by support:", {f">={k}": int((s >= k).sum()) for k in (1, 2, 3, 5)},
                      "| PASS only:", int((fp["filter"] == "PASS").sum()))
    if a.csv and all_rows:
        pd.concat(all_rows).to_csv(a.csv, index=False)


if __name__ == "__main__":
    main()
