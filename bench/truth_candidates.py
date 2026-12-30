#!/usr/bin/env python
"""Candidate union of the curated truth set (results/mac_truth_v1), one contig at a time.

Every complete INS / DEL / REP / DUP call of every caller (Finddel and the competitors at min support 1, whatever
their FILTER) and every hypothesis of the caller-free scan (bench/raw_signal_scan.py) becomes an allele
HYPOTHESIS; hypotheses that are the same edit (same type, breakpoints within --same-bp, sizes within 2 %, inserted
sequences >= 0.98 identical) are one hypothesis. Hypotheses, the one-sided / lower-bound records and the clip piles
of the scan are grouped into SITES by their breakpoints (within max(--site-tol, 0.1 x size)).

Written per contig (blind to the callers):
  neutral.vcf      every hypothesis with a neutral id T<site>_<k>, read names of the reads that wrote it (READS),
                   Finddel's compound-haplotype link (HAP) only when every member is a hypothesis - the audit tests
                   the compound haplotype on the reads, and a single-operation haplotype of a linked record is
                   carried by no read (258_L, M78);
  records.tsv      contig / id / vcf for bench/audit_records.py (all hypotheses of the contig in one VCF);
  sites.tsv        site id, span, hypotheses, markers (one-sided records, clip piles), in_scope;
and kept apart until scoring:
  caller_map.tsv   hypothesis -> the callers whose records it merged.

A DUP is written as the insertion of its segment at END (the haplotype hl S S hr), the form every caller can be
scored against. Scope: 50 bp <= size <= 100 kb; a symbolic <INS> without sequence is a hypothesis only when the scan
or another caller supplies the sequence, else it is a marker (the site stays unresolvable).
"""
import argparse
import collections
import hashlib
import os

import edlib
import pysam
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # bench/_naming.py finds finddel/naming.py
import _naming as naming  # noqa: E402

CALLERS = {
    "finddel": "{c}.finddel.vcf",
    "sniffles2": "tools2/ms1/sniffles_default.vcf",
    "sniffles2_besteffort": "tools2/ms1/sniffles_besteffort.vcf",
    "cuteSV": "tools2/ms1/cutesv.vcf",
    "SVIM": "tools2/ms1/svim/variants.vcf",
    "rawscan": "raw/raw.vcf",
}
MAX_SIZE = 100_000


def parse_info(s):
    d = {}
    for it in s.split(";"):
        if "=" in it:
            k, v = it.split("=", 1)
            d[k] = v
        elif it:
            d[it] = True
    return d


def read_calls(path, caller, R, contig):
    """-> (hypotheses, markers). Hypothesis: dict(type, pos, end, seq, size, reads, hap, callers). Coordinates: VCF
    POS (base before), DEL END = last deleted base, INS END = POS."""
    hyps, marks = [], []
    if not os.path.exists(path):
        return hyps, marks
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if f[0] != contig:      # a BND mate record written on the partner contig
            continue
        info = parse_info(f[7])
        t = str(info.get("SVTYPE", "")).split(":")[0]
        pos = int(f[1])
        alt = f[4].split(",")[0]
        reads = info.get("READS") or info.get("RNAMES") or ""
        reads = [x for x in str(reads).replace(",", "|").split("|") if x and x is not True]
        lb = "LOWER_BOUND" in f[6] or "LOWER_BOUND" in info
        if t in ("BND", "INV") or lb:
            marks.append(dict(type=t or "BND", pos=pos, end=int(info.get("END", pos)) if t == "INV" else pos, caller=caller))
            continue
        if t == "DEL":
            end = int(info.get("END", 0) or 0)
            svlen = abs(int(str(info.get("SVLEN", "0")).split(",")[0] or 0))
            if not end:
                end = pos + svlen
            size = end - pos
            if size < 50 or size > MAX_SIZE:
                continue
            hyps.append(dict(type="DEL", pos=pos, end=end, seq="", size=size, reads=reads, hap=info.get("HAP"), callers={caller}))
        elif t in ("INS", "REP"):
            end = int(info.get("END", pos)) if t == "REP" else pos
            seq = alt[1:].upper() if not alt.startswith("<") and len(alt) > 1 else ""
            if not seq:
                svlen = abs(int(str(info.get("SVLEN", "0")).split(",")[0] or 0))
                marks.append(dict(type="INS_SYMBOLIC", pos=pos, end=pos, size=svlen, caller=caller))
                continue
            size = max(len(seq), end - pos)
            if len(seq) < 50 and (end - pos) < 50:
                continue
            if size > MAX_SIZE:
                continue
            hyps.append(dict(type=t, pos=pos, end=end, seq=seq, size=size, reads=reads, hap=info.get("HAP"), callers={caller}))
        elif t == "DUP":
            end = int(info.get("END", 0) or 0)
            if end <= pos or end - pos > MAX_SIZE or end - pos < 50:
                continue
            hyps.append(dict(type="INS", pos=end, end=end, seq=R[pos:end].upper(), size=end - pos, reads=reads, hap=None, callers={caller}))
    return hyps, marks


def same_edit(a, b, bp):
    if a["type"] != b["type"] or abs(a["pos"] - b["pos"]) > bp or abs(a["end"] - b["end"]) > bp:
        return False
    if min(a["size"], b["size"]) / max(a["size"], b["size"]) < 0.98:
        return False
    if a["seq"] or b["seq"]:
        if not (a["seq"] and b["seq"]):
            return False
        L = max(len(a["seq"]), len(b["seq"]))
        k = int(0.02 * L)
        r = edlib.align(a["seq"], b["seq"], mode="NW", task="distance", k=k)
        return r["editDistance"] != -1
    return True


def merge_hyps(hyps, bp):
    """Union-find over same-edit pairs; representative = the member whose size is the median (caller-blind)."""
    hyps = sorted(hyps, key=lambda h: (h["type"], h["pos"]))
    parent = list(range(len(hyps)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(len(hyps)):
        for j in range(i + 1, len(hyps)):
            if hyps[j]["type"] != hyps[i]["type"] or hyps[j]["pos"] - hyps[i]["pos"] > bp:
                break
            if same_edit(hyps[i], hyps[j], bp):
                parent[find(i)] = find(j)
    groups = collections.defaultdict(list)
    for i, h in enumerate(hyps):
        groups[find(i)].append(h)
    out = []
    for g in groups.values():
        g = sorted(g, key=lambda h: (h["size"], h["pos"], h["seq"]))
        rep = dict(g[len(g) // 2])
        rep["callers"] = set().union(*(h["callers"] for h in g))
        rep["reads"] = sorted(set().union(*(set(h["reads"]) for h in g)))
        rep["haps"] = {h["hap"] for h in g if h.get("hap")}
        out.append(rep)
    return out


def bps(x):
    return [x["pos"]] if x["type"] in ("INS", "INS_SYMBOLIC", "BND", "PILE") else [x["pos"], x["end"]]


def group_sites(items, tol):
    items = sorted(items, key=lambda x: x["pos"])
    parent = list(range(len(items)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            t = max(tol, 0.1 * max(items[i].get("size", 0) or 0, items[j].get("size", 0) or 0))
            if any(abs(p - q) <= t for p in bps(items[i]) for q in bps(items[j])):
                parent[find(i)] = find(j)
    groups = collections.defaultdict(list)
    for i, x in enumerate(items):
        groups[find(i)].append(x)
    return sorted(groups.values(), key=lambda g: min(x["pos"] for x in g))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--contig-dir", required=True, help="results/mac_truth_v1/out/<contig>")
    ap.add_argument("--short", required=True)
    ap.add_argument("--full", required=True, help="the contig's assembly name")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--same-bp", type=int, default=20)
    ap.add_argument("--site-tol", type=int, default=500)
    ap.add_argument("--edge", type=int, default=1000, help="clip piles this close to a contig end are ignored (circular / assembly ends)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    R = pysam.FastaFile(a.ref).fetch(a.full)
    hyps, marks = [], []
    for caller, rel in CALLERS.items():
        h, m = read_calls(naming.resolve_vcf(os.path.join(a.contig_dir, rel.format(c=a.short))), caller, R, a.full)   # either spelling
        hyps += h
        marks += m
    clips = os.path.join(a.contig_dir, "raw/raw.vcf.clips.tsv")
    if os.path.exists(clips):
        for line in list(open(clips))[1:]:
            side, pos, n = line.split()
            pos = int(pos)
            if a.edge <= pos <= len(R) - a.edge:
                marks.append(dict(type="PILE", pos=pos, end=pos, caller="rawscan", side=side, n=int(n)))
    merged = merge_hyps(hyps, a.same_bp)
    for h in merged:
        h["kind"] = "hyp"
    for m in marks:
        m["kind"] = "mark"
    sites = group_sites(merged + marks, a.site_tol)
    vcf_rows, rec_rows, map_rows, site_rows = [], [], [], []
    for si, g in enumerate(sites, 1):
        hs = sorted([x for x in g if x["kind"] == "hyp"], key=lambda x: (x["type"], x["pos"], x["size"]))
        ms = [x for x in g if x["kind"] == "mark"]
        ids = []
        for k, h in enumerate(hs, 1):
            hid = f"T{si}_{k}"
            h["id"] = hid
            ids.append(hid)
        site_rows.append(dict(site=f"T{si}", start=min(x["pos"] for x in g), end=max(max(bps(x)) for x in g),
                              hypotheses=",".join(f"{h['id']}:{h['type']}:{h['size']}" for h in hs),
                              markers=",".join(sorted({m["type"] for m in ms})), n_markers=len(ms)))
    # Finddel's HAP groups: kept only when every member record became a hypothesis
    hap_members = collections.defaultdict(list)
    for h in merged:
        for hp in h.get("haps", ()):
            hap_members[hp].append(h)
    for h in merged:
        hap = ""
        for hp in sorted(h.get("haps", ())):
            if len(hap_members[hp]) >= 2:
                hap = "H" + hashlib.sha1(hp.encode()).hexdigest()[:8]
                break
        h["hapo"] = hap
    for h in sorted(merged, key=lambda x: (x["pos"], x["id"])):
        p, t = h["pos"], h["type"]
        if t == "DEL":
            ref, alt, info = R[p - 1:h["end"]], R[p - 1], f"SVTYPE=DEL;END={h['end']};SVLEN={-(h['end'] - p)}"
        elif t == "INS":
            ref, alt, info = R[p - 1], R[p - 1] + h["seq"], f"SVTYPE=INS;END={p};SVLEN={len(h['seq'])};INSLEN={len(h['seq'])}"
        else:  # REP
            ref, alt = R[p - 1:h["end"]], R[p - 1] + h["seq"]
            info = f"SVTYPE=REP;END={h['end']};SVLEN={len(h['seq']) - (h['end'] - p)};INSLEN={len(h['seq'])}"
        if h["reads"]:
            info += f";SUPPORT={len(h['reads'])};READS={'|'.join(h['reads'][:200])}"
        if h["hapo"]:
            info += f";HAP={h['hapo']}"
        vcf_rows.append(f"{a.full}\t{p}\t{h['id']}\t{ref}\t{alt}\t.\tPASS\t{info}")
        rec_rows.append(f"{a.short}\t{h['id']}\t{os.path.abspath(os.path.join(a.out, 'neutral.vcf'))}")
        map_rows.append(f"{h['id']}\t{t}\t{p}\t{h['end']}\t{h['size']}\t{','.join(sorted(h['callers']))}")
    with open(os.path.join(a.out, "neutral.vcf"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={a.full},length={len(R)}>\n")
        for k in ("SVTYPE", "END", "SVLEN", "INSLEN", "SUPPORT", "READS", "HAP"):
            fh.write(f"##INFO=<ID={k},Number=1,Type=String,Description=\"{k}\">\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write("\n".join(vcf_rows) + ("\n" if vcf_rows else ""))
    with open(os.path.join(a.out, "records.tsv"), "w") as fh:
        fh.write("contig\tid\tvcf\n" + "".join(r + "\n" for r in rec_rows))
    with open(os.path.join(a.out, "caller_map.tsv"), "w") as fh:
        fh.write("id\ttype\tpos\tend\tsize\tcallers\n" + "".join(r + "\n" for r in map_rows))
    with open(os.path.join(a.out, "sites.tsv"), "w") as fh:
        cols = ["site", "start", "end", "hypotheses", "markers", "n_markers"]
        fh.write("\t".join(cols) + "\n")
        for s in site_rows:
            fh.write("\t".join(str(s[c]) for c in cols) + "\n")
    n_h = sum(1 for s in site_rows if s["hypotheses"])
    print(f"{a.short}: {len(hyps)} calls -> {len(merged)} hypotheses at {n_h} sites; {len(site_rows) - n_h} marker-only sites")


if __name__ == "__main__":
    main()
