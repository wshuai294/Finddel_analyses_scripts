#!/usr/bin/env python
"""Curated truth of the held-out susan contigs (results/mac_truth_v1) from the audited candidate union.

Inputs: per contig cand/<contig>/sites.tsv, neutral.vcf, caller_map.tsv (bench/truth_candidates.py) and the
audit.tsv of bench/audit_records.py over the neutral hypotheses (--audit). The rubric of bench/audit_records.py is the only judge; nothing here
looks at which caller made a hypothesis except the `rawscan_only` information column.

Per site:
  * truth events = hypotheses with verdict RELIABLE (tier 1) or CREDIBLE (tier 2), best first (tier, reads spanning
    the allele end to end, this-strain junction reads); a later hypothesis describing the same event as an accepted
    one (same type, breakpoints within --tp-tol, size ratio >= 0.7: the scorer's TP rule) is not a second event;
  * status `truth` (>= 1 truth event), `false` (every hypothesis FALSE), else `unevaluable` (UNPROVEN /
    WRONG_DETAIL / NO_HAPLOTYPE hypotheses, or markers only: one-sided / lower-bound records, symbolic
    insertions without a sequence, clip piles). Unproven is not false (CLAUDE.md step 2).

Outputs (--out): truth.tsv (bench/evaluate.py columns contig type start end size ins_size + tier site hyp
illumina spanning rawscan_only; 1-based: DEL / REP start = first affected base), sites.tsv (status per site with
its span), hypotheses.tsv (every hypothesis with verdict, flags, callers) and README.md (counts + code hashes).
"""
import argparse
import ast
import csv
import hashlib
import json
import os
import subprocess

import edlib
import pandas as pd
import pysam

TIER = {"RELIABLE": 1, "CREDIBLE": 2}


def lst(x):
    if isinstance(x, list):
        return x
    try:
        v = ast.literal_eval(str(x))
        return v if isinstance(v, list) else []
    except (ValueError, SyntaxError):
        return []


def num(x, d=0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def local_hap(h, R, w0, w1):
    """The haplotype a hypothesis writes over the reference window [w0, w1) (0-based; VCF POS = base before)."""
    return R[w0:h["pos"]] + h.get("seq", "") + R[(h["end"] if h["type"] != "INS" else h["pos"]):w1]


def same_event(a, b, tol, R=None):
    """Two accepted hypotheses describe ONE event when the scorer would match either to the other (same type,
    breakpoints within tol, size ratio >= 0.7), or when they write the same haplotype: a deletion inside a repeat or
    a junction homology has several equivalent placements (1019_L 516 bp at 126404 and at 126464, 60 bp apart in the
    pilot of the whole set), which are one event whatever their distance."""
    if a["type"] == b["type"] and abs(a["pos"] - b["pos"]) <= tol and abs(a["end"] - b["end"]) <= tol \
            and min(a["size"], b["size"]) / max(a["size"], b["size"]) >= 0.7:
        sa, sb = a.get("seq", ""), b.get("seq", "")
        if not (sa and sb):
            return True
        # two inserted sequences are one allele within the candidate merge's 2 %; alleles of one length but another
        # sequence are two events (4911_L: three 1.1 kb insertion alleles 550-600 edits apart, two of them 1,134 bp)
        k = int(0.02 * max(len(sa), len(sb)))
        if edlib.align(sa, sb, mode="NW", task="distance", k=k)["editDistance"] != -1:
            return True
    if R is None:
        return False
    w0 = max(0, min(a["pos"], b["pos"]) - 500)
    w1 = min(len(R), max(a["end"], b["end"]) + 500)
    ha, hb = local_hap(a, R, w0, w1), local_hap(b, R, w0, w1)
    if abs(len(ha) - len(hb)) > max(2, 0.01 * max(a["size"], b["size"])):
        return False
    k = int(max(2, 0.01 * max(a["size"], b["size"])))
    return edlib.align(ha, hb, mode="NW", task="distance", k=k)["editDistance"] != -1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--root", required=True, help="results/mac_truth_v1 (cand/<c>/)")
    ap.add_argument("--audit", required=True, nargs="+", help="audit.tsv table(s) of bench/audit_records.py over the neutral hypotheses")
    ap.add_argument("--contigs", required=True, help="contigs.tsv (column contig)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tp-tol", type=int, default=50)
    ap.add_argument("--ref", required=True, help="the assembly FASTA (for the haplotype test of same_event)")
    ap.add_argument("--prefix", default="CoronaMine_BoilerAditFilter_100nm_15_12_2024_PB_")
    ap.add_argument("--min-reads", type=int, default=2, help="own junction reads an event must keep after the competition")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    contigs = pd.read_csv(a.contigs, sep="\t", dtype=str).contig.tolist()
    truth_rows, site_rows, hyp_rows, missing = [], [], [], []
    fasta = pysam.FastaFile(a.ref)
    audit_all = pd.concat([pd.read_csv(p, sep="\t", dtype={"id": str, "contig": str}, keep_default_na=False) for p in a.audit])
    # per-read junction identities of every hypothesis (audit.json is written in audit.tsv's row order)
    read_id = {}
    for p in a.audit:
        tab = pd.read_csv(p, sep="\t", dtype={"id": str, "contig": str}, keep_default_na=False)
        det = json.load(open(os.path.join(os.path.dirname(p), "audit.json")))
        for (_, row), d in zip(tab.iterrows(), det):
            assert row["id"] == d["id"], f"audit.json out of order at {row['contig']} {row['id']}"
            rm = d.get("remap", {}).get(row["hap"]) if row["hap"] else None
            ids = {}
            for j in (rm or {}).get("junctions", []):
                for rn, x in j.get("reads", {}).items():
                    ids.setdefault(rn, []).append(float(x))
            read_id[(row["contig"], row["id"])] = {rn: sum(v) / len(v) for rn, v in ids.items()}
    for c in contigs:
        cd = os.path.join(a.root, "cand", c)
        if not os.path.exists(os.path.join(cd, "sites.tsv")):
            missing.append(c)
            continue
        sites = pd.read_csv(os.path.join(cd, "sites.tsv"), sep="\t", dtype=str, keep_default_na=False)
        cmap = pd.read_csv(os.path.join(cd, "caller_map.tsv"), sep="\t", dtype={"id": str}, keep_default_na=False)
        aud = audit_all[audit_all.contig == c]
        if len(cmap) and not len(aud):
            missing.append(c)
            continue
        aud = aud.set_index("id")
        R = fasta.fetch(a.prefix + c)
        seqs = {}
        for fn in ("neutral.vcf", "compound.vcf"):
            if os.path.exists(os.path.join(cd, fn)):
                for line in open(os.path.join(cd, fn)):
                    if not line.startswith("#"):
                        f = line.split("\t")
                        seqs[f[2]] = f[4][1:] if len(f[4]) > 1 else ""
        # compound-haplotype hypotheses (bench/truth_compounds.py): members of a linked group, audited together
        comp = os.path.join(cd, "compound_map.tsv")
        comp = pd.read_csv(comp, sep="\t", dtype=str, keep_default_na=False) if os.path.exists(comp) else pd.DataFrame(columns=["id", "site"])
        if len(comp):
            cmap = pd.concat([cmap, comp[["id", "type", "pos", "end", "size", "callers"]]], ignore_index=True)
        for _, s in sites.iterrows():
            hyps = []
            for hid in [x.split(":")[0] for x in s.hypotheses.split(",") if x] + comp[comp.site == s.site].id.tolist():
                m = cmap[cmap.id == hid].iloc[0]
                r = aud.loc[hid] if hid in aud.index else None
                v = r["verdict"] if r is not None else "NOT_AUDITED"
                h = dict(contig=c, site=s.site, hyp=hid, compound=int("_c" in hid), type=m.type, pos=int(m.pos), end=int(m.end), size=int(m["size"]),
                         callers=m.callers, verdict=v, flags=(r["flags"] if r is not None else ""),
                         alt_full=num(r["alt_full"]) if r is not None else 0,
                         j995=sum(lst(r["junction_n995"])) if r is not None else 0,
                         illumina=int(num(r["illumina_match_L"]) + num(r["illumina_match_R"]) > 0) if r is not None else 0,
                         inslen=int(num(r["inslen"])) if r is not None else 0, seq=seqs.get(hid, ""))
                hyps.append(h)
                hyp_rows.append(h)
            ok = sorted([h for h in hyps if h["verdict"] in TIER],
                        key=lambda h: (TIER[h["verdict"]], -h["alt_full"], -h["j995"], h["hyp"]))
            acc = []
            for h in ok:
                if not any(same_event(h, x, a.tp_tol, R) for x in acc):
                    acc.append(h)
            # one read supports one allele: every hypothesis of the site competes for the junction reads, a read
            # counts for the event it fits best (ties count for nobody); hypotheses describing an accepted event
            # (same_event) are that event. An accepted event keeping fewer than --min-reads own reads is not shown
            # by the reads to be the allele they carry (1019_L: a 516 bp deletion written 60 bp off over a near
            # repeat fits the same 5 reads at 0.9953 against 0.9996) and leaves the truth, unevaluable, not false.
            groups = [[x] for x in acc]
            for h in hyps:
                if h in acc:
                    continue
                g = next((g for g in groups if same_event(h, g[0], a.tp_tol, R)), None)
                (g.append(h) if g is not None else groups.append([h]))
            best = {}
            for gi, g in enumerate(groups):
                for h in g:
                    for rn, x in read_id.get((c, h["hyp"]), {}).items():
                        cur = best.get(rn, {})
                        cur[gi] = max(cur.get(gi, 0.0), x)
                        best[rn] = cur
            # only alleles that exclude each other compete: hypotheses whose intervals (+ the 200 bp junction window)
            # overlap. Two events a read carries together (1499_L INS 276960 and DEL 277596, 636 bp apart) do not:
            # a read's identity on either single-event haplotype is lowered by the other event, not by a better allele
            span = [(min(h["pos"] for h in g) - 200, max(h["end"] for h in g) + 200) for g in groups]

            # members of one compound haplotype (bench/truth_compounds.py ids <site>_c<k><member>) are operations of
            # the same molecules and share its reads: never rivals
            ckey = [{h["hyp"][:-1] for h in g if h.get("compound")} for g in groups]

            def conflict(i, j):
                if ckey[i] & ckey[j]:
                    return False
                return span[i][0] <= span[j][1] and span[j][0] <= span[i][1]
            own = [0] * len(groups)
            for rn, sc in best.items():
                for gi, x in sc.items():
                    rivals = [y for gj, y in sc.items() if gj != gi and conflict(gi, gj)]
                    if all(x > y + 1e-9 for y in rivals):
                        own[gi] += 1
            kept = []
            for gi, g in enumerate(groups[:len(acc)]):
                g[0]["own_reads"] = own[gi]
                if own[gi] >= a.min_reads:
                    kept.append(g[0])
                else:
                    g[0]["verdict_note"] = f"lost_competition({own[gi]})"
            acc = kept
            if acc:
                status = "truth"
            elif hyps and all(h["verdict"] == "FALSE" for h in hyps):
                status = "false"
            else:
                status = "unevaluable"
            site_rows.append(dict(contig=c, site=s.site, start=int(s.start), end=int(s.end), status=status,
                                  n_hyp=len(hyps), markers=s.markers, verdicts=",".join(h["verdict"] for h in hyps)))
            for h in acc:
                t = h["type"]
                if t == "INS":
                    start, end, size, ins = h["pos"], h["pos"], h["size"], ""
                else:  # DEL / REP: start = first affected base
                    start, end, size = h["pos"] + 1, h["end"], h["end"] - h["pos"]
                    ins = h["inslen"] if t == "REP" else ""
                truth_rows.append(dict(contig=c, type=t, start=start, end=end, size=size, ins_size=ins, tier=TIER[h["verdict"]],
                                       site=h["site"], hyp=h["hyp"], illumina=h["illumina"], spanning=int(h["alt_full"]), own_reads=h["own_reads"],
                                       rawscan_only=int(h["callers"] == "rawscan")))
    truth = pd.DataFrame(truth_rows, columns=["contig", "type", "start", "end", "size", "ins_size", "tier", "site", "hyp", "illumina",
                                              "spanning", "own_reads", "rawscan_only"])
    truth.to_csv(os.path.join(a.out, "truth.tsv"), sep="\t", index=False)
    sites = pd.DataFrame(site_rows)
    sites.to_csv(os.path.join(a.out, "sites.tsv"), sep="\t", index=False)
    pd.DataFrame(hyp_rows).drop(columns=["seq"], errors="ignore").to_csv(os.path.join(a.out, "hypotheses.tsv"), sep="\t", index=False)
    root = os.path.dirname(os.path.abspath(__file__))

    def h(p):
        return hashlib.sha1(open(os.path.join(root, p), "rb").read()).hexdigest()[:12]
    try:
        head = subprocess.run(["git", "-C", root, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    except OSError:
        head = "?"
    with open(os.path.join(a.out, "README.md"), "w") as fh:
        fh.write("# susan curated truth (held-out contigs)\n\n")
        fh.write(f"git HEAD {head}; sha1[:12] audit_records.py {h('audit_records.py')}, truth_candidates.py {h('truth_candidates.py')}, "
                 f"raw_signal_scan.py {h('raw_signal_scan.py')}, build_truth.py {h('build_truth.py')}\n\n")
        fh.write(f"contigs {len(contigs) - len(missing)} of {len(contigs)} (missing: {','.join(missing) or 'none'})\n\n")
        if len(sites):
            fh.write("sites by status: " + ", ".join(f"{k} {v}" for k, v in sites.status.value_counts().items()) + "\n\n")
        if len(truth):
            fh.write("truth events by type x tier:\n\n" + truth.groupby(["type", "tier"]).size().to_string() + "\n\n")
            fh.write(f"with Illumina junction support {int(truth.illumina.sum())} of {len(truth)}; "
                     f"found only by the caller-free scan {int(truth.rawscan_only.sum())}\n")
    print(open(os.path.join(a.out, "README.md")).read())


if __name__ == "__main__":
    main()
