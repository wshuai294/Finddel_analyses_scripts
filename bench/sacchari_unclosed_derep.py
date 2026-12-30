#!/usr/bin/env python
"""Dereplicate the unclosed (LOWER_BOUND) insertions of the six curated Saccharibacteria genomes by SEQUENCE.

Why: several unclosed INS records pile up at one breakpoint (Sacchari_8 638.5 kb: four records of one 26.5 kb element).
They are one insertion seen through reads of different length when the known sequence of one record is contained in
another's. Runs in env finddel (mappy), the figure script (bench/plot_rice_sacchari_indels.py, env sv_bench) only reads the
table this script writes.

Input per genome (table curated_cpr/genomes.tsv): the single-sample min-support-1 VCF
  curated_cpr/Sacchari/<gid>/<gid>.<source>.ms1.findel.vcf   (a copy of runs/2026-11-07_ms1/<gid>/<source>/<source>.findel.vcf)
and the companion FASTAs of that run folder (extended.fa, ins.fa, refined.tsv.ins.fa).

Which tails belong to a record: the INFO fields PARTIAL_R / PARTIAL_L are NOT per record (vcf_out._partial_lens takes
the PARTIAL records CLOSEST to the position, so every record at one breakpoint prints the same values). The record's own
tail lengths are the seeds of its STATUS text, "(seeds_<R>+<L>)", and the PARTIAL records (header "<contig>:<pos>-<pos>
INS_PAIR PARTIAL side=R|L ... len=<n> read=<read>") of that side, length and position (+- 50 bp, else +- 1000 bp) give
the sequence; two candidates of the same length are resolved by the read name shared by the R and the L record.

Containment (record A in record B, both at one breakpoint = POS within 20 bp, single linkage; B unclosed or complete):
  R tail of A aligns to the R tail of B (complete B: its inserted sequence) on the + strand, A's first base within 50 bp
  of the start of A's tail and of B's tail; L tail of A aligns to the END of B's L tail (inserted sequence), A's last base
  within 50 bp of the end of both. Each tested tail: aligned >= 95 % of A's tail at identity >= 0.99 (mappy, preset
  asm10 on the two sequences; hits of one strand are merged: identity = matches / alignment columns, fraction = union of
  the aligned query bases / tail length). A tail A lacks is not tested; if one tail is contained and the other is not,
  A is NOT contained (another allele on one side). A record with no tail at all cannot be contained.
Representative of a contained record: the complete record that contains it if there is one (the longest, then lower
id), else the maximal unclosed record of its containment group with most known sequence (R + L tail bases; ties: more
support, then lower record id). Mutual containment (equal tails) is resolved by the same order.

Report-only columns: A.4a every unclosed record against the population's complete INS elements of
<gid>.inserts.fa within 50 bp (same criteria; also whether a tail is anchored at the element's junction end with >= 500
bp aligned), A.4b R tail vs L tail of one record (suffix of R = prefix of L, >= 200 bp at >= 0.99), A.4c INSLEN larger
than the element that contains both tails.

Usage (env finddel):
  /home/shuaiw/miniconda3/envs/finddel/bin/python bench/sacchari_unclosed_derep.py \
      [--folder /groups/banfield/projects/multienv/findel/curated_cpr/Sacchari] [--out table.csv] [--report report.md]
"""
import argparse
import csv
import glob
import os
import re
import sys

import mappy
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import vcf_globs

CPR = "/groups/banfield/projects/multienv/findel/curated_cpr"
OUT_REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures", "paper_final_v2", "fig2_indel_landscape", "rice_sacchari_indels")   # in the paper folder since 2026-12-04 (bench/figures holds paper_final_v2 only)
OUT_DATA = "/groups/banfield/projects/multienv/findel/bench/figures/rice_sacchari_indels"
ORDER = ["Sacchari_1", "Sacchari_2", "Sacchari_3", "Sacchari_4", "Sacchari_8", "Sacchari_B"]
GROUP_BP, END_TOL, MIN_FRAC, MIN_ID = 20, 50, 0.95, 0.99
OV_MIN, ANCHOR_MIN = 200, 500


def read_fasta(path):
    out, name, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(seq).upper()))
                name, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if name is not None:
        out.append((name, "".join(seq).upper()))
    return out


def vcf_records(path):
    recs = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "1") for kv in f[7].split(";"))
            if info.get("SVTYPE") != "INS":
                continue
            lower = "LOWER_BOUND" in f[6].split(";") or "LOWER_BOUND" in info
            m = re.search(r"seeds_(\d+)\+(\d+)", info.get("STATUS", ""))
            recs.append(dict(contig=f[0], pos=int(f[1]), id=f[2], filt=f[6], lower=lower, alt=f[4],
                             inslen=int(info.get("INSLEN", 0)), support=int(info.get("SUPPORT", 0) or 0),
                             seeds=(int(m.group(1)), int(m.group(2))) if m else None,
                             info_r=info.get("PARTIAL_R", ""), info_l=info.get("PARTIAL_L", ""),
                             status=info.get("STATUS", "")))
    return recs


def partial_records(folder):
    """(source file, pos, side, len, read, sequence) of every PARTIAL record, extended.fa first."""
    out = []
    for fn in ("extended.fa", "ins.fa", "refined.tsv.ins.fa"):
        for p in glob.glob(os.path.join(folder, "*." + fn)):
            for name, seq in read_fasta(p):
                if "PARTIAL" not in name or "REFUSED" in name:
                    continue
                key = name.split()[0]
                try:
                    pos = int(key.rsplit(":", 1)[1].split("-")[0])
                except (IndexError, ValueError):
                    continue
                side = "R" if "side=R" in name else "L"
                m = re.search(r" read=(\S+)", name)
                out.append(dict(src=os.path.basename(p).split(".", 1)[1], pos=pos, side=side, len=len(seq),
                                read=m.group(1) if m else "", seq=seq))
    return out


def assign_tails(rec, partials):
    """The R and L tail sequences of an unclosed record (STATUS seeds length + side + position)."""
    rec["R"] = rec["L"] = None
    rec["R_src"] = rec["L_src"] = ""
    rec["tail_note"] = ""
    if not rec["seeds"]:
        rec["tail_note"] = "no seeds in STATUS"
        return
    cand = {}
    for side, n in zip("RL", rec["seeds"]):
        if n == 0:
            continue
        for tol in (50, 1000):
            c = [p for p in partials if p["side"] == side and p["len"] == n and abs(p["pos"] - rec["pos"]) <= tol]
            if c:
                break
        cand[side] = c
    reads_r = {p["read"] for p in cand.get("R", [])}
    reads_l = {p["read"] for p in cand.get("L", [])}
    shared = reads_r & reads_l
    for side in "RL":
        c = cand.get(side, [])
        if not c:
            continue
        if len(c) > 1 and shared:
            c2 = [p for p in c if p["read"] in shared]
            c = c2 or c
        seqs = {p["seq"] for p in c}
        if len(seqs) > 1:
            rec["tail_note"] += f"{side}: {len(seqs)} distinct sequences of this length (first used); "
        rec[side] = c[0]["seq"]
        rec[side + "_src"] = c[0]["src"] + ":" + c[0]["read"]


def merged_hits(query, target, preset="asm10"):
    """mappy hits of query on target, + strand merged: dict or None."""
    if not query or not target:
        return None
    al = mappy.Aligner(seq=target, preset=preset)
    hs = [h for h in al.map(query) if h.strand == 1]
    if not hs:
        return None
    cov = bytearray(len(query))
    mlen = blen = 0
    for h in hs:
        for i in range(h.q_st, h.q_en):
            cov[i] = 1
        mlen += h.mlen
        blen += h.blen
    first = min(hs, key=lambda h: h.q_st)
    last = max(hs, key=lambda h: h.q_en)
    return dict(qs=first.q_st, ts=first.r_st, qe=last.q_en, te=last.r_en, frac=sum(cov) / len(query),
                ident=mlen / blen if blen else 0.0, aligned=sum(cov), tlen=len(target), qlen=len(query))


def tail_in(side, q, t):
    """Is query tail q contained in target tail / insert t at the junction end of side? (dict, ok)"""
    h = merged_hits(q, t)
    if h is None:
        return dict(ok=False, frac=0.0, ident=0.0, qs="", ts="", note="no alignment"), False
    if side == "R":
        junc = h["qs"] <= END_TOL and h["ts"] <= END_TOL
        h["qd"], h["td"] = h["qs"], h["ts"]
    else:
        h["qd"], h["td"] = h["qlen"] - h["qe"], h["tlen"] - h["te"]
        junc = h["qd"] <= END_TOL and h["td"] <= END_TOL
    ok = junc and h["frac"] >= MIN_FRAC and h["ident"] >= MIN_ID
    h["ok"], h["junc"] = ok, junc
    return h, ok


def fmt(side, h):
    if h is None or "qd" not in h:
        return f"{side}:no_aln"
    return f"{side}:{'ok' if h['ok'] else 'no'}(frac={h['frac']:.3f},id={h['ident']:.4f},dq={h['qd']},dt={h['td']})"


def contains(a, b):
    """Is unclosed record a contained in record b (unclosed or complete)? -> (bool, detail str)"""
    tested, oks, det = 0, 0, []
    for side in "RL":
        q = a[side]
        if not q:
            continue
        t = b["seq"] if b["complete"] else b[side]
        if not t:
            det.append(f"{side}:B_lacks_tail")
            tested += 1
            continue
        h, ok = tail_in(side, q, t)
        tested += 1
        oks += ok
        det.append(fmt(side, h))
    return (tested > 0 and oks == tested), ";".join(det)


def overlap_rl(r, l):
    """suffix of R == prefix of L? -> (overlap bp, identity) or (0, 0)"""
    if not r or not l:
        return 0, 0.0
    al = mappy.Aligner(seq=l, preset="asm20", k=15, w=5)
    best = (0, 0.0)
    for h in al.map(r):
        if h.strand != 1:
            continue
        if len(r) - h.q_en <= END_TOL and h.r_st <= END_TOL and h.blen >= OV_MIN:
            ident = h.mlen / h.blen
            if ident >= MIN_ID and h.blen > best[0]:
                best = (h.q_en - h.q_st, ident)
    return best


def overlap_loose(r, l):
    """report only: the best + strand alignment of the R tail on the L tail whatever its place or identity
    (>= 200 bp): 'R[a-b]~L[c-d] id=0.958' or ''."""
    if not r or not l:
        return ""
    al = mappy.Aligner(seq=l, preset="asm20", k=15, w=5)
    hs = [h for h in al.map(r) if h.strand == 1 and h.blen >= OV_MIN]
    if not hs:
        return ""
    h = max(hs, key=lambda x: x.blen)
    return f"R[{h.q_st + 1}-{h.q_en}]~L[{h.r_st + 1}-{h.r_en}] id={h.mlen / h.blen:.3f}"


def run_genome(g, folder):
    gid, src = g["genome_id"], g["source_sample"]
    vcf = [v for p in vcf_globs(os.path.join(folder, gid, gid + ".*.ms1")) for v in glob.glob(p)]
    assert len(vcf) == 1, (gid, vcf)
    rundir = os.path.join(CPR, "runs", "2026-11-07_ms1", gid, src)
    recs = vcf_records(vcf[0])
    partials = partial_records(rundir)
    for r in recs:
        r["complete"] = not r["lower"]
        if r["complete"]:
            r["seq"] = r["alt"][1:].upper() if len(r["alt"]) > 5 else ""
            r["R"] = r["L"] = None
            r["R_src"] = r["L_src"] = ""
            r["tail_note"] = "" if r["seq"] else "complete record without ALT sequence"
        else:
            assign_tails(r, partials)
            r["seq"] = ""
        r["known"] = len(r["R"] or "") + len(r["L"] or "") if not r["complete"] else len(r["seq"])
    # breakpoint groups: single linkage, POS within 20 bp
    recs.sort(key=lambda r: r["pos"])
    gnum, last = 0, None
    for r in recs:
        if last is None or r["pos"] - last > GROUP_BP:
            gnum += 1
        r["group"] = f"{gid}:{gnum}"
        last = r["pos"]
    members = {}
    for r in recs:
        members.setdefault(r["group"], []).append(r)
    # containment matrix inside a group
    for grp in members.values():
        for a in grp:
            a["cont"] = {}
            a["cont_detail"] = {}
            if a["complete"] or not (a["R"] or a["L"]):
                continue
            for b in grp:
                if b is a:
                    continue
                ok, det = contains(a, b)
                a["cont"][b["id"]] = ok
                a["cont_detail"][b["id"]] = det

    def better(x, y):
        """x outranks y as representative (complete first, then known bp, support, lower id)."""
        kx = (x["complete"], x["known"], x["support"])
        ky = (y["complete"], y["known"], y["support"])
        if kx != ky:
            return kx > ky
        return int(re.sub(r"\D", "", x["id"].split("_a")[0]) or 0) < int(re.sub(r"\D", "", y["id"].split("_a")[0]) or 0)

    for grp in members.values():
        byid = {r["id"]: r for r in grp}
        for a in grp:
            a["contained_in"] = ""
            a["rep_reason"] = ""
            if a["complete"] or not a["cont"]:
                continue
            # containers: records B with A in B, not themselves dominated by a mutual partner of lower rank
            cs = [byid[k] for k, v in a["cont"].items() if v]
            # transitive closure: whatever contains a container also contains A
            seen, stack = {c["id"] for c in cs}, list(cs)
            while stack:
                c = stack.pop()
                for k, v in c.get("cont", {}).items():
                    if v and k not in seen and k != a["id"]:
                        seen.add(k)
                        stack.append(byid[k])
            cands = [byid[k] for k in seen]
            # mutual containment: drop a candidate that A outranks (equal tails; A is then the representative)
            cands = [c for c in cands if not (a["cont"].get(c["id"]) and c["cont"].get(a["id"]) and better(a, c))]
            if not cands:
                continue
            # maximal ones only: a candidate contained in another candidate is not a representative
            maximal = [c for c in cands
                       if not any(o is not c and c["cont"].get(o["id"]) and not (o["cont"].get(c["id"]) and better(c, o))
                                  for o in cands)]
            maximal = maximal or cands
            rep = maximal[0]
            for c in maximal[1:]:
                if better(c, rep):
                    rep = c
            a["contained_in"] = rep["id"]
            a["rep_reason"] = ("complete record contains it" if rep["complete"] else
                               "unclosed record with the most known sequence (%d bp, support %d)" % (rep["known"], rep["support"]))
    n_cont = {}
    for r in recs:
        if r["contained_in"]:
            n_cont[r["contained_in"]] = n_cont.get(r["contained_in"], 0) + 1
    # A.4 against the population's complete elements
    elems = []
    ins_fa = os.path.join(folder, gid, gid + ".inserts.fa")
    if os.path.exists(ins_fa):
        for name, seq in read_fasta(ins_fa):
            m = re.match(r"(\S+?)_INS_(\d+)\.insert", name)
            if m:
                elems.append(dict(id=m.group(1) + "_INS_" + m.group(2), pos=int(m.group(2)), seq=seq))
    for r in recs:
        r["n_contained"] = n_cont.get(r["id"], 0)
        r["elem"] = ""
        r["elem_len"] = ""
        r["elem_R"] = r["elem_L"] = ""
        r["elem_R_anch"] = r["elem_L_anch"] = ""
        r["elem_view"] = ""
        r["rl_overlap"] = ""
        r["rl_loose"] = ""
        r["rl_ident"] = ""
        r["insert_est"] = ""
        r["inslen_gt_elem"] = ""
        if r["complete"]:
            continue
        ovl, idn = overlap_rl(r["R"], r["L"]) if (r["R"] and r["L"]) else (0, 0.0)
        r["rl_overlap"] = ovl if (r["R"] and r["L"]) else ""
        r["rl_ident"] = f"{idn:.4f}" if ovl else ""
        r["rl_loose"] = overlap_loose(r["R"], r["L"]) if (r["R"] and r["L"]) else ""
        if ovl:
            r["insert_est"] = len(r["R"]) + len(r["L"]) - ovl
        views = []
        for e in elems:
            if abs(e["pos"] - r["pos"]) > END_TOL:
                continue
            parts = {}
            for side in "RL":
                q = r[side]
                if not q:
                    parts[side] = None
                    continue
                h, ok = tail_in(side, q, e["seq"])
                anch = ("qd" in h) and h["junc"] and h["aligned"] >= ANCHOR_MIN and h["ident"] >= MIN_ID
                parts[side] = (h, ok, anch)
            r.setdefault("elem_list", []).append((e, parts))
            sides_strict = [p[1] for p in parts.values() if p]
            sides_anch = [p[2] for p in parts.values() if p]
            views.append((e, parts, all(sides_strict) and bool(sides_strict), all(sides_anch) and bool(sides_anch)))
        if views:
            # the element whose view is best: strict both > anchored both > anything
            views.sort(key=lambda v: (-v[2], -v[3], -sum(1 for p in v[1].values() if p and p[2]), len(v[0]["seq"])))
            e, parts, strict, anch = views[0]
            r["elem"] = e["id"]
            r["elem_len"] = len(e["seq"])
            r["elem_R"] = fmt("R", parts["R"][0]) if parts.get("R") else ""
            r["elem_L"] = fmt("L", parts["L"][0]) if parts.get("L") else ""
            r["elem_R_anch"] = int(bool(parts.get("R") and parts["R"][2])) if parts.get("R") else ""
            r["elem_L_anch"] = int(bool(parts.get("L") and parts["L"][2])) if parts.get("L") else ""
            r["elem_view"] = "strict" if strict else ("anchored" if anch else
                                                       ("one_side_anchored" if any(p and p[2] for p in parts.values()) else "no"))
            if anch or strict:
                r["inslen_gt_elem"] = int(r["inslen"] > len(e["seq"]))
        elif elems:
            r["elem_view"] = "no_element_at_breakpoint"
        else:
            r["elem_view"] = "no_inserts_fa"
    return recs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--folder", default=os.path.join(CPR, "Sacchari"))
    ap.add_argument("--out", default=os.path.join(OUT_REPO, "rice_sacchari_indels_curated_ms1_unclosed_derep.csv"))
    ap.add_argument("--report", default="", help="also write the per-genome group tables (markdown) to this file")
    a = ap.parse_args()
    genomes = []
    with open(os.path.join(CPR, "genomes.tsv")) as fh:
        genomes = {g["genome_id"]: g for g in csv.DictReader(fh, delimiter="\t")}
    rows, md = [], []
    for gid in ORDER:
        recs = run_genome(genomes[gid], a.folder)
        grp_of = {}
        for r in recs:
            grp_of.setdefault(r["group"], []).append(r)
        n_un = sum(1 for r in recs if r["lower"])
        n_drop = sum(1 for r in recs if r["contained_in"])
        md.append(f"\n### {gid}: unclosed INS {n_un} -> {n_un - n_drop} drawn\n")
        for k, grp in grp_of.items():
            if not any(r["lower"] for r in grp):
                continue
            md.append(f"\nGroup {k} (POS {min(r['pos'] for r in grp)}-{max(r['pos'] for r in grp)})\n")
            md.append("| record | POS | type | support | INSLEN | R tail | L tail | contained in | detail (A in B) | drawn |")
            md.append("|---|---|---|---|---|---|---|---|---|---|")
            for r in grp:
                det = "<br>".join(f"{b}: {d}" for b, d in r.get("cont_detail", {}).items())
                md.append(f"| {r['id']} | {r['pos']} | {'complete' if r['complete'] else 'unclosed'} | {r['support']} | {r['inslen']} | "
                          f"{len(r['R']) if r['R'] else ('' if not r['complete'] else '')} | {len(r['L']) if r['L'] else ''} | "
                          f"{r['contained_in'] or ('-' if not r['complete'] else 'complete')} | {det} | "
                          f"{'no' if r['contained_in'] else 'yes'} |")
        for r in recs:
            if not r["lower"]:
                continue
            rows.append(dict(
                genome=gid, record_id=r["id"], pos=r["pos"], filter=r["filt"], support=r["support"], inslen=r["inslen"],
                r_tail_bp=len(r["R"]) if r["R"] else "", l_tail_bp=len(r["L"]) if r["L"] else "", known_bp=r["known"],
                info_partial_r=r["info_r"], info_partial_l=r["info_l"], r_tail_source=r["R_src"], l_tail_source=r["L_src"],
                tail_note=r["tail_note"], breakpoint_group=r["group"],
                group_records=";".join(x["id"] + ("(complete)" if x["complete"] else "") for x in grp_of[r["group"]]),
                contained_in=r["contained_in"], n_contained=r["n_contained"], rep_reason=r["rep_reason"],
                containment_detail=" || ".join(f"{b}: {d}" for b, d in r["cont_detail"].items()),
                popelem=r["elem"], popelem_bp=r["elem_len"], popelem_R=r["elem_R"], popelem_L=r["elem_L"],
                popelem_R_anchored=r["elem_R_anch"], popelem_L_anchored=r["elem_L_anch"], popelem_view=r["elem_view"],
                rl_overlap_bp=r["rl_overlap"], rl_overlap_identity=r["rl_ident"], rl_any_alignment=r["rl_loose"], insert_len_if_overlap=r["insert_est"],
                inslen_gt_popelem=r["inslen_gt_elem"]))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    os.makedirs(OUT_DATA, exist_ok=True)
    if os.path.abspath(os.path.dirname(a.out)) == os.path.abspath(OUT_REPO):
        with open(a.out) as s, open(os.path.join(OUT_DATA, os.path.basename(a.out)), "w") as d:
            d.write(s.read())
    if a.report:
        with open(a.report, "w") as fh:
            fh.write("\n".join(md) + "\n")
    print("table:", a.out)
    for gid in ORDER:
        g = [r for r in rows if r["genome"] == gid]
        print(f"{gid}\tunclosed INS {len(g)} -> {sum(1 for r in g if not r['contained_in'])} drawn\t"
              + ",".join(f"{r['record_id']}->{r['contained_in']}" for r in g if r["contained_in"]))


if __name__ == "__main__":
    sys.exit(main())
