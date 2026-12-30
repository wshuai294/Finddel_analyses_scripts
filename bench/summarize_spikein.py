"""Summarize the spike-in grid (bench/run_spikein_grid.sh) from evaluate.py's tables and the BACKGROUND arm.

Usage: python bench/summarize_spikein.py <outroot> <run> <manifest.tsv>

The host's reads are real, so the host's own real records appear in every case. A non-TP record of a spike-in case
is classed:
  background   the background arm (cases/background, af 0: the unedited reads) has a record of the same caller and
               the same type within max(500, 0.1 x size) bp (DEL / REP / INV: both breakpoints; a one-sided record
               by its one breakpoint, any type). Real intra-population variation of the host or a stable artefact
               of the caller on these reads: not a consequence of the spike-in, not scored.
  novel        everything else: a record the spike-in created (a false record, a duplicate of a spiked event, a
               mistyped / imprecise call of one) - the only records that count against the spike-in precision.
Reports, per caller: recall by AF x type x size, partial (LOWER_BOUND / BND at a spiked event), the realised AF of
every spiked event (truth.tsv af_l / af_r), the non-TP census (background vs novel by status), spike-in precision
= TP / (TP + novel non-TP), and the ALT-size error of every Finddel TP (size ratio) - with real reads the polished ALT
need not be the exact donor length.
"""
import os
import sys
from collections import defaultdict

import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402


def read_vcf(path):
    rows = []
    if not os.path.exists(path):
        return rows
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
        t = info.get("SVTYPE", "").split(":")[0]          # SVIM writes DUP:TANDEM / DUP:INT; evaluate.py scores the family
        pos = int(f[1])
        end = int(info["END"]) if "END" in info and info["END"].lstrip("-").isdigit() else pos
        size = abs(int(info["SVLEN"].split(",")[0])) if "SVLEN" in info and info["SVLEN"].split(",")[0].lstrip("-").isdigit() else 0
        rows.append((f[0], pos, end, t, size, f[6]))
    return rows


CALLER_VCF = {
    "Finddel": "sim.finddel.vcf",
    "sniffles2": "tools/sniffles/sniffles_default.vcf",
    "sniffles2_besteffort": "tools/sniffles/sniffles_besteffort.vcf",
    "cuteSV": "tools/cutesv/cutesv.vcf",
    "SVIM": "tools/svim/variants.vcf",
}


def background_index(bg_dir):
    idx = {}
    for caller, rel in CALLER_VCF.items():
        idx[caller] = read_vcf(naming.resolve_vcf(os.path.join(bg_dir, rel)))
    return idx


def is_background(call, bg_rows):
    contig, pos, end, t, size, has_size = call
    tol = max(500, 0.1 * (size or 0))
    for c, bpos, bend, bt, bsize, _ in bg_rows:
        if c != contig:
            continue
        if not has_size or t == "BND" or bt == "BND":
            if min(abs(pos - bpos), abs(pos - bend), abs(end - bpos), abs(end - bend)) <= tol:
                return True
            continue
        if t != bt:
            continue
        if t == "INS":
            if abs(pos - bpos) <= tol:
                return True
        elif abs(pos - bpos) <= tol and abs(end - bend) <= tol:
            return True
    return False


def main():
    root, run, man_path = sys.argv[1:4]
    man = pd.read_csv(man_path, sep="\t")
    calls = naming.normalize_frame(pd.read_csv(os.path.join(root, f"{run}_calls.tsv"), sep="\t", keep_default_na=False))
    matches = naming.normalize_frame(pd.read_csv(os.path.join(root, f"{run}_matches.tsv"), sep="\t", keep_default_na=False))
    bg = background_index(os.path.join(root, "cases", "background"))
    bg_n = {k: len(v) for k, v in bg.items()}

    # ---- recall
    m = matches.copy()
    m["tp"] = (m["status"] == "TP").astype(int)
    m["partial"] = (m["status"] == "partial").astype(int)
    print(f"== spike-in grid {run}: {len(man)} cases, {m['case'].nunique()} scored, background records per caller: {bg_n}\n")
    print("recall (TP / truth) and partial by caller x type:")
    g = m.groupby(["caller", "type"]).agg(n=("tp", "size"), tp=("tp", "sum"), partial=("partial", "sum"))
    g["recall"] = (g.tp / g.n).round(3)
    print(g.to_string(), "\n")
    print("recall by caller x AF:")
    g = m.groupby(["caller", "af"]).agg(n=("tp", "size"), tp=("tp", "sum"), partial=("partial", "sum"))
    g["recall"] = (g.tp / g.n).round(3)
    print(g.unstack("af")["recall"].to_string(), "\n")
    print("recall by caller x type x size:")
    g = m.groupby(["caller", "type", "size"]).agg(n=("tp", "size"), tp=("tp", "sum"), partial=("partial", "sum"))
    g["recall"] = (g.tp / g.n).round(3)
    print(g.to_string(), "\n")

    # ---- non-TP census, background vs novel
    rows = []
    for r in calls.itertuples():
        if r.status == "TP":
            continue
        has = bool(r.has_size) and str(r.has_size) not in ("0", "False", "")
        call = (str(r.contig), int(r.pos), int(r.end) if str(r.end).lstrip("-").isdigit() else int(r.pos), str(r.type), int(float(r.size)) if str(r.size) not in ("", "nan") else 0, has)
        if r.status == "partial":
            cls = "partial_at_truth"                      # a LOWER_BOUND / one-sided record AT a spiked event: detected, unresolved
        elif r.status == "duplicate":
            cls = "duplicate_of_tp"
        else:
            cls = "background" if is_background(call, bg.get(r.caller, [])) else "novel"
        rows.append((r.caller, r.case, r.af, r.status, r.type, call[4], cls, r.id, r.pos))
    nt = pd.DataFrame(rows, columns=["caller", "case", "af", "status", "type", "size", "cls", "id", "pos"])
    tp_n = m.groupby("caller")["tp"].sum()
    print("non-TP records: background (present in the unedited arm) vs novel (made by the spike-in), by status:")
    if len(nt):
        print(nt.groupby(["caller", "cls", "status"]).size().unstack(["cls", "status"]).fillna(0).astype(int).to_string(), "\n")
    print("spike-in precision: strict = TP / (TP + novel + duplicate), dedup = TP / (TP + novel); partial-at-truth and background not charged:")
    for caller in sorted(tp_n.index):
        cnt = lambda c: int(((nt.caller == caller) & (nt.cls == c)).sum()) if len(nt) else 0
        novel, dup, bgn, part = cnt("novel"), cnt("duplicate_of_tp"), cnt("background"), cnt("partial_at_truth")
        tp = int(tp_n[caller])
        print(f"  {caller:22s} TP {tp:4d}  novel {novel:4d}  duplicate {dup:3d}  partial_at_truth {part:3d}  background {bgn:4d}  "
              f"precision_strict {tp / max(1, tp + novel + dup):.3f}  dedup {tp / max(1, tp + novel):.3f}")
    print()
    if len(nt):
        nov = nt[nt.cls == "novel"].sort_values(["caller", "case", "pos"])
        if len(nov):
            print("novel non-TP records (the spike-in's own price), one line each:")
            print(nov[["caller", "case", "status", "type", "size", "id", "pos"]].to_string(index=False), "\n")

    # ---- realised AF and the ALT-size error of Finddel's TPs
    afs = []
    for cd in man.case_dir:
        tp_ = os.path.join(cd, "truth.tsv")
        if os.path.exists(tp_):
            t = pd.read_csv(tp_, sep="\t", keep_default_na=False)
            t["case"] = os.path.basename(cd)
            afs.append(t)
    if afs:
        t = pd.concat(afs)
        t["af_l"] = pd.to_numeric(t["af_l"], errors="coerce")
        print("realised AF of the spiked events (carriers / reads crossing the left breakpoint), by nominal AF:")
        print(t.groupby("af")["af_l"].describe()[["count", "mean", "min", "max"]].round(3).to_string(), "\n")
        print("donor-read rate (AF x host depth / donor depth; 1.0 = the donor could not supply the interior depth):")
        ins = t[t.type == "INS"]
        print(ins.groupby("af")["donor_rate"].apply(lambda s: pd.to_numeric(s, errors="coerce").describe()[["mean", "max"]].round(3).to_dict()).to_string(), "\n")
    f = m[(m.caller == "Finddel") & (m.status == "TP")].copy()
    if len(f):
        f["size_ratio"] = pd.to_numeric(f["size_ratio"], errors="coerce")
        f["size_err"] = (pd.to_numeric(f["call_size"], errors="coerce") - f["size"]).astype(int)
        print("Finddel TP size error (called - truth, bp) by type x size:")
        print(f.groupby(["type", "size"])["size_err"].describe()[["count", "mean", "min", "max"]].round(1).to_string(), "\n")
    # partial detail: Finddel's lower bounds at spiked insertions
    p = m[(m.caller == "Finddel") & (m.status == "partial")]
    if len(p):
        print("Finddel partial (LOWER_BOUND / one-sided) at spiked events:")
        print(p[["case", "type", "start", "size", "call_id", "call_size"]].to_string(index=False), "\n")


if __name__ == "__main__":
    main()
