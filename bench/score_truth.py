#!/usr/bin/env python
"""Score Finddel and the competitors against the curated susan truth (bench/build_truth.py).

TP matching is bench/evaluate.py's (match_case: breakpoints within --tp-tol, size ratio >= 0.7, global assignment).
A REP (truth or call) is scored as its two operations, DEL of the interval + INS of the insert at POS, because no
competitor writes replacements; a DUP call is the insertion of its segment at END (the haplotype hl S S hr).

Every call that is not TP is adjudicated by the audited hypothesis it describes (same type, breakpoints within 20 bp,
size within 2 %; a call without sequence: within --tp-tol and size ratio >= 0.7):
  * its hypothesis FALSE, or tier 1 / 2 (a truth event written twice, or with the wrong breakpoint / size)
                                                                              -> error (counts against precision);
  * its hypothesis UNPROVEN / WRONG_DETAIL / NO_HAPLOTYPE                      -> ignored (unproven is not false);
  * no hypothesis: the status of the site it lies in (truth site -> error, false site -> error, unevaluable -> ignored).
precision = TP / (TP + errors); recall = TP / truth events (tier 1, and tier 1 + 2).

Calls scored: Finddel PASS / WEAK_CLOSURE / LOW_IDENTITY complete records (LOWER_BOUND and BND are not complete
events); competitors FILTER PASS or '.', at min support 2 (SVIM: one run, SUPPORT >= 2). Size 50 bp - 100 kb.
"""
import argparse
import os
import sys

import edlib
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate as ev  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

CALLERS = {
    "Finddel": "{c}.finddel.vcf",
    "sniffles2": "tools2/ms2/sniffles_default.vcf",
    "sniffles2_besteffort": "tools2/ms2/sniffles_besteffort.vcf",
    "cuteSV": "tools2/ms2/cutesv.vcf",
    "SVIM": "tools2/ms1/svim/variants.vcf",
}
UNEVALUABLE = {"UNPROVEN", "WRONG_DETAIL", "NO_HAPLOTYPE", "NOT_AUDITED"}
RANK = {"RELIABLE": 0, "CREDIBLE": 1, "UNPROVEN": 2, "WRONG_DETAIL": 2, "NO_HAPLOTYPE": 3, "NOT_AUDITED": 3, "FALSE": 4}
MAX_SIZE = 100_000


def alt_seqs(path):
    """record id -> inserted sequence (ALT minus its anchor base; '' for a symbolic or deletion ALT)."""
    out = {}
    for line in open(path):
        if not line.startswith("#"):
            f = line.split("\t", 6)
            alt = f[4].split(",")[0]
            out[f[2]] = alt[1:].upper() if len(alt) > 1 and not alt.startswith("<") and "[" not in alt and "]" not in alt else ""
    return out


def load_calls(path, caller, min_support, all_filters=False, tmpdir=None):
    if all_filters:
        # sensitivity reading: every record whatever its FILTER (a germline genotyper hides low-AF events behind its
        # own FILTER: cuteSV q5 / SVIM hom_ref on 1019_L INS 75784, AF 0.12); LOWER_BOUND stays out (not complete)
        tmp = os.path.join(tmpdir, f"{caller}.{abs(hash(path))}.vcf")
        with open(tmp, "w") as fh:
            for line in open(path):
                if not line.startswith("#"):
                    f = line.split("\t")
                    if len(f) > 7 and "LOWER_BOUND" not in f[6]:
                        f[6] = "PASS"
                        line = "\t".join(f)
                fh.write(line)
        path_read = tmp
    else:
        path_read = path
    df = ev.read_vcf(path_read, caller)
    seqs = alt_seqs(path)
    df["seq"] = [seqs.get(i, "") for i in df["id"]]
    if caller == "SVIM":
        df = df[df.support.fillna(0) >= min_support]
    df = df[df.has_size & df.type.isin(["INS", "DEL", "REP", "DUP"])].copy()
    # DUP -> INS of the segment at END
    dup = df.type == "DUP"
    df.loc[dup, "size"] = df.loc[dup, "end"] - df.loc[dup, "pos"]
    df.loc[dup, "pos"] = df.loc[dup, "end"]
    df.loc[dup, "type"] = "INS"
    return df[(df["size"] >= 50) & (df["size"] <= MAX_SIZE)].reset_index(drop=True)


def seq_dist(a, b):
    """edit distance of two inserted sequences when within 2 % of the longer (bench/truth_candidates.py same_edit),
    else None; 0 when either side has no sequence (a symbolic ALT is compared by position and size only)."""
    if not a or not b:
        return 0
    k = int(0.02 * max(len(a), len(b)))
    d = edlib.align(a, b, mode="NW", task="distance", k=k)["editDistance"]
    return None if d == -1 else d


def find_hyp(c, hyps, tol):
    """The audited hypothesis a call describes. Same type, breakpoints within 20 bp, size within 2 % and - when both
    carry an inserted sequence - that sequence within 2 % (the candidate merge's rule): two alleles of one length
    are different hypotheses (4911_L, three 1.1 kb insertion alleles 550-600 edits apart, two of them 1,134 bp).
    A call matching no hypothesis that way takes the nearest one within tol at size ratio >= 0.7."""
    h = hyps[(hyps.contig == c["contig"]) & (hyps.type == c["type"])]
    if not len(h):
        return None
    end = c["end"] if c["type"] != "INS" else c["pos"]
    d = (h.pos - c["pos"]).abs() + (h.end - end).abs()
    # a REP is compared by its replaced interval (the scorer's REP size, END - POS) and its insert sequence;
    # hypotheses.tsv's REP size is max(insert, interval)
    hsize = (h.end - h.pos) if c["type"] == "REP" else h["size"]
    ratio = [min(s, c["size"]) / max(s, c["size"]) if s and c["size"] else 0 for s in hsize]
    sd = [seq_dist(c.get("seq", ""), s) for s in h["seq"]]
    h = h.assign(d=d, ratio=ratio, sd=[x if x is not None else -1 for x in sd])
    exact = h[(h.d <= 40) & (h.ratio >= 0.98) & (h.sd >= 0)]
    if len(exact):
        # a record is an operation: the same operation audited alone and inside a compound haplotype (bench/
        # truth_compounds.py) takes the best verdict (2832_L DEL 146 bp: FALSE alone, its reads carry it with an
        # INS 40 bp away)
        exact = exact.assign(rank=exact.verdict.map(RANK).fillna(9))
        return exact.sort_values(["rank", "sd", "d"]).iloc[0]
    near = h[((h.pos - c["pos"]).abs() <= tol) & (h.ratio >= 0.7)]
    if len(near):
        return near.sort_values(["d", "ratio"], ascending=[True, False]).iloc[0]
    return None


def split_rep_calls(df):
    rows = []
    for _, c in df.iterrows():
        if c["type"] == "REP":
            rows.append({**c, "type": "DEL", "size": int(c["end"]) - int(c["pos"]), "id": f"{c['id']}.del"})
            if c["ins_size"] and int(c["ins_size"]) >= 50:
                rows.append({**c, "type": "INS", "end": c["pos"], "size": int(c["ins_size"]), "id": f"{c['id']}.ins"})
        else:
            rows.append(dict(c))
    return pd.DataFrame(rows, columns=df.columns)


def split_rep_truth(t):
    rows = []
    for _, r in t.iterrows():
        if r["type"] == "REP":
            rows.append({**r, "type": "DEL"})
            if pd.notna(r["ins_size"]) and str(r["ins_size"]) != "" and int(float(r["ins_size"])) >= 50:
                rows.append({**r, "type": "INS", "start": int(r["start"]) - 1, "end": int(r["start"]) - 1, "size": int(float(r["ins_size"])),
                             "ins_size": ""})
        else:
            rows.append(dict(r))
    out = pd.DataFrame(rows, columns=t.columns)
    out["ins_size"] = 0
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", required=True, help="results/mac_truth_v1 (out/<c>/ with each caller's VCFs)")
    ap.add_argument("--truth-dir", required=True, help="bench/build_truth.py output")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-support", type=int, default=2)
    ap.add_argument("--tp-tol", type=int, default=50)
    ap.add_argument("--all-filters", action="store_true", help="score every record whatever its FILTER (sensitivity reading)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ev.KEEP_EXTRA.update({"LOW_IDENTITY"})          # the susan / run2 reporting convention for Finddel
    truth0 = pd.read_csv(os.path.join(a.truth_dir, "truth.tsv"), sep="\t", dtype={"contig": str}, keep_default_na=False)
    sites = pd.read_csv(os.path.join(a.truth_dir, "sites.tsv"), sep="\t", dtype={"contig": str})
    hyps = pd.read_csv(os.path.join(a.truth_dir, "hypotheses.tsv"), sep="\t", dtype={"contig": str, "hyp": str})
    hseq = {}
    for c in hyps.contig.unique():
        for fn in ("neutral.vcf", "compound.vcf"):
            p = os.path.join(a.root, "cand", c, fn)
            if not os.path.exists(p):
                continue
            for line in open(p):
                if not line.startswith("#"):
                    f = line.split("\t", 6)
                    hseq[(c, f[2])] = f[4][1:].upper() if len(f[4]) > 1 else ""
    hyps["seq"] = [hseq.get((c, h), "") for c, h in zip(hyps.contig, hyps.hyp)]
    contigs = sorted(sites.contig.unique())
    full = {c: f"CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_{c}" for c in contigs}
    truth0 = truth0.assign(contig=truth0.contig.map(full))
    sites = sites.assign(contig=sites.contig.map(full))
    hyps = hyps.assign(contig=hyps.contig.map(full))
    truth = split_rep_truth(truth0)
    tpath = os.path.join(a.out, "truth_split.tsv")
    truth.to_csv(tpath, sep="\t", index=False)
    truth = ev.read_truth(tpath)
    truth["af"] = 0.0
    all_rows, all_calls = [], []
    for caller, rel in CALLERS.items():
        calls = []
        for c in contigs:
            p = naming.resolve_vcf(os.path.join(a.root, "out", c, rel.format(c=c)))   # either spelling of the Finddel VCF
            if os.path.exists(p):
                calls.append(load_calls(p, caller, a.min_support, a.all_filters, a.out))
        calls = pd.concat(calls, ignore_index=True) if calls else pd.DataFrame(columns=["contig", "pos", "end", "type", "size", "ins_size",
                                                                                         "has_size", "filter", "support", "id", "side"])
        # the hypothesis each call describes, decided before the REP split
        verdicts = []
        for _, c in calls.iterrows():
            h = find_hyp(c, hyps, a.tp_tol)
            verdicts.append((h["hyp"], h["verdict"]) if h is not None else ("", ""))
        calls["hyp"] = [v[0] for v in verdicts]
        calls["verdict"] = [v[1] for v in verdicts]
        calls = split_rep_calls(calls).reset_index(drop=True)
        rows, status = ev.match_case(truth, calls, caller, tp_tol=a.tp_tol)
        final = []
        for (_, c), s in zip(calls.iterrows(), status):
            if s == "TP":
                final.append("TP")
                continue
            v = c["verdict"]
            if s == "duplicate":
                # a second record near an event the caller already has as TP: the same event written twice when its
                # hypothesis is that event's (tier 1 / 2) or none / FALSE; a record of ANOTHER, unproven allele of
                # the site is not shown to be wrong (first pass of the set counted every such record as an error,
                # which only a per-allele writer meets: 12608_L INS_4_a2, 2524_L INS_4_a2)
                final.append("ignored_unproven" if v in UNEVALUABLE else "error_duplicate")
                continue
            if v == "FALSE":
                final.append("error_false")
            elif v in ("RELIABLE", "CREDIBLE"):
                final.append(f"error_{s}")
            elif v in UNEVALUABLE:
                final.append("ignored_unproven")
            else:
                st = sites[(sites.contig == c["contig"]) & (sites.start - 500 <= c["pos"]) & (sites.end + 500 >= c["pos"])]
                if not len(st):
                    final.append("ignored_nosite")
                elif (st.status == "unevaluable").any() and not (st.status == "truth").any():
                    final.append("ignored_unevaluable_site")
                else:
                    final.append(f"error_{s}")
        calls["status"], calls["status_eval"], calls["caller"] = final, status, caller
        all_calls.append(calls)
        r = pd.DataFrame(rows)
        tier = dict(zip(zip(truth.contig, truth.start, truth.type), truth.tier))
        r["tier"] = [tier.get((x, s, t)) for x, s, t in zip(r.contig, r.start, r.type)]
        all_rows.append(r)
    calls = pd.concat(all_calls, ignore_index=True)
    rows = pd.concat(all_rows, ignore_index=True)
    calls.to_csv(os.path.join(a.out, "calls.tsv"), sep="\t", index=False)
    rows.to_csv(os.path.join(a.out, "truth_matches.tsv"), sep="\t", index=False)
    out = []
    for caller in CALLERS:
        cc, rr = calls[calls.caller == caller], rows[rows.caller == caller]
        tp = int((cc.status == "TP").sum())
        err = int(cc.status.str.startswith("error").sum())
        ign = int(cc.status.str.startswith("ignored").sum())
        r1 = rr[rr.tier == 1]
        rec = dict(caller=caller, calls=len(cc), TP=tp, errors=err, ignored=ign,
                   precision=round(tp / (tp + err), 4) if tp + err else "",
                   recall_tier1=round((r1.status == "TP").sum() / len(r1), 4) if len(r1) else "",
                   recall_all=round((rr.status == "TP").sum() / len(rr), 4) if len(rr) else "",
                   n_truth_tier1=len(r1), n_truth=len(rr))
        for k in ("error_false", "error_duplicate", "error_mistyped", "error_imprecise", "error_FP"):
            rec[k] = int((cc.status == k).sum())
        out.append(rec)
    summ = pd.DataFrame(out)
    summ.to_csv(os.path.join(a.out, "summary.tsv"), sep="\t", index=False)
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
