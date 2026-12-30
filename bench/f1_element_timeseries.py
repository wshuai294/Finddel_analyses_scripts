#!/usr/bin/env python
"""Read-level time series of the F1 integrative element (27 kb, LSR) in the Madison sludge HiFi series.

Subcommands:
  ref       build ref.fa (elements A/B, 3 sites x 2 flanks of 20 kb)
  map       map one sample (minimap2 map-hifi -N 5 --secondary=no, keep mapped reads) -> bam
  classify  classify the reads of one sample from its BAM -> per-sample json + unknown-context fasta
  cluster   cluster the unknown-context flanks, map them to the release genomes
  tables    merge all samples -> tables + source data
All coordinates 1-based closed.
"""
import argparse, json, os, subprocess, sys, collections
BASE = "/groups/banfield/projects/multienv/findel/batch/sludge_madison"
WD = "/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-16/f1_timeseries"
BIN = "/home/shuaiw/miniconda3/envs/finddel/bin"
SAMPLES = ["madison_191009a", "madison_200212a", "madison_200212b", "madison_200702a", "madison_200702b",
           "madison_210120a", "madison_210120b", "madison_210127a", "madison_210624b", "madison_210826a",
           "madison_211005b", "madison_211020a"]
FLANK = 20000
# genome, element start, end (1-based)
ELEM = {"A": ("madison_191009a_106_C", 522948, 550087), "B": ("madison_210127a_74_C", 714628, 741726)}
SITES = {"MT": ("madison_200702a_252_C", 4103077, 4130216),
         "C106": ("madison_191009a_106_C", 522948, 550087),
         "C74": ("madison_210127a_74_C", 714628, 741726)}
SITE_LABEL = {"MT": "Microthrix (252_C)", "C106": "CPR 106-type", "C74": "CPR 74-type"}
MINSEG, MINID, NEAR, BWIN = 300, 0.99, 50, 1000


def fasta(g):
    seq = []
    for l in open(f"{BASE}/genomes/{g}/{g}.fa"):
        if not l.startswith(">"):
            seq.append(l.strip())
    return "".join(seq).upper()


def build_ref():
    cache = {}
    def sub(g, s, e):
        if g not in cache:
            cache[g] = fasta(g)
        return cache[g][max(s - 1, 0):e]
    out = open(f"{WD}/ref.fa", "w")
    meta = {}
    for k, (g, s, e) in ELEM.items():
        n = f"elem{k}"; q = sub(g, s, e); meta[n] = len(q); out.write(f">{n}\n{q}\n")
    for k, (g, s, e) in SITES.items():
        l = sub(g, s - FLANK, s - 1); r = sub(g, e + 1, e + FLANK)
        meta[f"{k}_L"] = len(l); meta[f"{k}_R"] = len(r)
        out.write(f">{k}_L\n{l}\n>{k}_R\n{r}\n")
    out.close()
    json.dump(meta, open(f"{WD}/ref_lengths.json", "w"))
    print(meta)


def map_sample(s, threads):
    os.makedirs(f"{WD}/bam", exist_ok=True)
    bam = f"{WD}/bam/{s}.bam"
    cmd = (f"{BIN}/minimap2 -ax map-hifi -N 5 --secondary=no -t {threads} {WD}/ref.fa {BASE}/reads/{s}.fq.gz "
           f"| {BIN}/samtools view -F 4 -b -@ 2 -o {bam}.tmp && mv {bam}.tmp {bam}")
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


# ---------------------------------------------------------------- classification
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def load_alignments(s):
    """all alignments of a sample: reads[name] = list of dict (read-forward query coordinates, 1-based closed);
    seqs[name] = full read sequence in original orientation (from the record that is not hard-clipped)."""
    import pysam
    bam = pysam.AlignmentFile(f"{WD}/bam/{s}.bam")
    fa = pysam.FastaFile(f"{WD}/ref.fa")
    reads = collections.defaultdict(list)
    seqs = {}
    refl = dict(zip(fa.references, fa.lengths))
    for a in bam.fetch(until_eof=True):
        if a.is_unmapped or a.is_secondary:
            continue
        cig = a.cigartuples
        hard = sum(l for op, l in cig if op == 5)
        soft = sum(l for op, l in cig if op == 4)
        rl = sum(l for op, l in cig if op in (0, 1, 4, 5, 7, 8))
        # query coordinates on the stored (reference-forward) orientation, 0-based half-open
        lead = cig[0][1] if cig[0][0] in (4, 5) else 0
        trail = cig[-1][1] if cig[-1][0] in (4, 5) else 0
        qs, qe = lead, rl - trail
        if a.is_reverse:
            qs, qe = rl - qe, rl - qs   # to original read orientation
        cols = sum(l for op, l in cig if op in (0, 1, 2, 7, 8))
        nm = a.get_tag("NM")
        bid, bcov = None, 0
        if a.reference_name[-2:] in ("_L", "_R"):
            # identity inside the 1 kb of the flank that touches the site boundary (strain-variable far flank
            # does not count): left flank = last 1 kb, right flank = first 1 kb
            L = refl[a.reference_name]
            lo, hi = (L - BWIN, L - 1) if a.reference_name.endswith("_L") else (0, BWIN - 1)
            rseq = fa.fetch(a.reference_name)
            q = a.query_sequence
            mm = tot = 0
            last_r = None
            for qp, rp in a.get_aligned_pairs():
                if rp is None or not (lo <= rp <= hi):
                    continue
                tot += 1
                if qp is None or q[qp].upper() != rseq[rp]:
                    mm += 1
            bcov = tot
            bid = 1 - mm / tot if tot else None
        reads[a.query_name].append(dict(ref=a.reference_name, rs=a.reference_start + 1, re=a.reference_end,
                                        qs=qs + 1, qe=qe, strand="-" if a.is_reverse else "+",
                                        ident=1 - nm / max(cols, 1), rl=rl, sup=a.is_supplementary,
                                        bident=bid, bcov=bcov))
        if hard == 0 and a.query_name not in seqs:
            q = a.query_sequence
            seqs[a.query_name] = rc(q) if a.is_reverse else q
    return reads, seqs


def end_label(a, which, lens):
    """which = 'exit' or 'entry' (along the read). Returns ('hi'|'lo'|None) = which end of the reference piece."""
    if which == "exit":
        pos, lab = (a["re"], "hi") if a["strand"] == "+" else (a["rs"], "lo")
    else:
        pos, lab = (a["rs"], "lo") if a["strand"] == "+" else (a["re"], "hi")
    d = (lens[a["ref"]] - pos) if lab == "hi" else (pos - 1)
    return lab if d <= NEAR else None


def junc_seq(seq, x, y, w=40):
    if seq is None:
        return ""
    mid = (x["qe"] + y["qs"] - 1) // 2     # 1-based boundary approx
    l, r = seq[max(mid - w, 0):mid], seq[mid:mid + w]
    if x["strand"] == "-":        # report in reference-forward orientation (A_hi | B_lo)
        return rc(r) + "|" + rc(l)
    return l + "|" + r


def classify_reads(reads, seqs, lens, minid, want_seq, flocal=False):
    """minid = (identity cutoff for element segments, identity cutoff for flank segments); flocal: a flank segment is also
    accepted when its identity inside the 1 kb next to the site boundary is >= the flank cutoff (>= 300 bp there)"""
    emin, fmin = minid
    ev = []        # (type, site, name, lineage, extra)
    depth = collections.Counter()
    unk = []       # (name, lineage, end, clip_len, outward_seq)
    nreads = 0
    for name, al in reads.items():
        used = sorted([a for a in al if a["re"] - a["rs"] + 1 >= MINSEG and
                       (a["ident"] >= emin if not a["ref"][-2:] in ("_L", "_R") else
                        (a["ident"] >= fmin or (flocal and a["bcov"] >= MINSEG and a["bident"] >= fmin)))],
                      key=lambda a: (a["qs"], a["qe"]))
        if not used:
            continue
        nreads += 1
        seq = seqs.get(name) if want_seq else None
        for a in used:
            depth[a["ref"]] += a["re"] - a["rs"] + 1
        has_flank = any(a["ref"][-2:] in ("_L", "_R") for a in used)
        tot_elem = sum(a["re"] - a["rs"] + 1 for a in used if a["ref"].startswith("elem"))
        for x, y in zip(used, used[1:]):
            gq = y["qs"] - x["qe"] - 1
            if gq > 100 or x["strand"] != y["strand"]:
                continue
            ex, en = end_label(x, "exit", lens), end_label(y, "entry", lens)
            if ex is None or en is None:
                continue
            # canonical junction A_hi | B_lo
            if x["strand"] == "+":
                A, B, ok = x, y, (ex == "hi" and en == "lo")
            else:
                A, B, ok = y, x, (ex == "lo" and en == "hi")   # read runs backwards: y is upstream on the reference
            if not ok:
                continue
            ar, br = A["ref"], B["ref"]
            js = junc_seq(seq, x, y)
            if ar.endswith("_L") and br.startswith("elem"):
                ev.append(("OCC_L", ar[:-2], name, br, js))
            elif ar.startswith("elem") and br.endswith("_R"):
                ev.append(("OCC_R", br[:-2], name, ar, js))
            elif ar.endswith("_L") and br.endswith("_R") and ar[:-2] == br[:-2]:
                ev.append(("EMPTY", ar[:-2], name, "", js))
            elif ar.startswith("elem") and ar == br:
                cls = "tandem_integrated" if has_flank else ("circle_consistent" if tot_elem >= 27100 else "undetermined")
                ev.append(("CIRC", cls, name, ar, js))
        # unknown context
        for a in used:
            if not a["ref"].startswith("elem"):
                continue
            for lab, which in (("hi", "exit"), ("lo", "entry")):
                # element end on the read side: exit label for forward, etc.
                pass
        for a in used:
            if not a["ref"].startswith("elem"):
                continue
            L = lens[a["ref"]]
            for end in ("lo", "hi"):
                near = (a["rs"] - 1 <= NEAR) if end == "lo" else (L - a["re"] <= NEAR)
                if not near:
                    continue
                # in read-forward orientation: the element end `end` is on the right of the alignment if
                # (strand + and end hi) or (strand - and end lo)
                right = (a["strand"] == "+") == (end == "hi")
                lo_q, hi_q = (a["qe"] + 1, a["rl"]) if right else (1, a["qs"] - 1)
                clip = hi_q - lo_q + 1
                if clip < MINSEG:
                    continue
                cov = 0
                for b in used:
                    if b is not a:
                        cov += max(0, min(hi_q, b["qe"]) - max(lo_q, b["qs"]) + 1)
                if cov >= 0.5 * clip:
                    continue
                oseq = None
                if seq is not None:
                    part = seq[lo_q - 1:hi_q]
                    # orient outward from the element end: right side reads outward as is, left side reversed
                    oseq = part[:3000] if right else rc(part)[:3000]
                unk.append((name, a["ref"], end, clip, oseq))
    return dict(events=ev, depth=dict(depth), nreads=nreads, unk=unk)


def lineage_calls(reads, seqs):
    """per read with an element alignment: lineage by the number of matching bases against A and B separately
    (A / B if one wins by >= 20 matching bases, else ambiguous), plus element-aligned bases of the read."""
    import mappy
    refs = {}
    for l in open(f"{WD}/ref.fa"):
        if l.startswith(">"):
            n = l[1:].strip()
        else:
            refs[n] = l.strip()
    aln = {k: mappy.Aligner(seq=refs["elem" + k], preset="map-hifi") for k in ("A", "B")}
    out = {}
    for name, a in reads.items():
        els = [x for x in a if x["ref"].startswith("elem") and x["re"] - x["rs"] + 1 >= MINSEG]
        if not els or name not in seqs:
            continue
        sc = {}
        for k in ("A", "B"):
            sc[k] = sum(h.mlen for h in aln[k].map(seqs[name]))
        d = sc["A"] - sc["B"]
        call = "A" if d >= 20 else ("B" if d <= -20 else "amb")
        out[name] = [call, sum(x["re"] - x["rs"] + 1 for x in els)]
    return out


def classify(s):
    reads, seqs = load_alignments(s)
    lens = json.load(open(f"{WD}/ref_lengths.json"))
    out = {"sample": s, "n_alignment_reads": len(reads)}
    os.makedirs(f"{WD}/classified", exist_ok=True)
    for key, minid in (("0.99", (0.99, 0.99)), ("0.995", (0.995, 0.995)), ("0.99+flanklocal", (0.99, 0.99))):
        r = classify_reads(reads, seqs, lens, minid, want_seq=(key == "0.99+flanklocal"), flocal=(key == "0.99+flanklocal"))
        out[key] = r
        if key == "0.99+flanklocal":
            with open(f"{WD}/classified/{s}.unknown.fa", "w") as f:
                for i, (n, lin, end, clip, oseq) in enumerate(r["unk"]):
                    if oseq:
                        f.write(f">{s}|{n}|{lin}|{end}|{clip}\n{oseq}\n")
    out["lineage"] = lineage_calls(reads, seqs)
    # multi-segment element reads (any identity), for the circle diagnostic
    multi = []
    for n, al in reads.items():
        el = [a for a in al if a["ref"].startswith("elem") and a["re"] - a["rs"] + 1 >= 100]
        if len(el) >= 2:
            multi.append((n, [(a["ref"], a["rs"], a["re"], a["strand"], a["qs"], a["qe"], round(a["ident"], 4)) for a in al]))
    out["multi_element_reads"] = multi
    json.dump(out, open(f"{WD}/classified/{s}.json", "w"))
    r = out["0.99+flanklocal"]
    c = collections.Counter((e[0], e[1]) for e in r["events"])
    print(s, r["nreads"], dict(c), "unk", len(r["unk"]))


# ---------------------------------------------------------------- unknown contexts
def cluster_unknown():
    """map the outward clipped sequences of all samples to every release genome of the madison samples,
    cluster by (genome, position window); unmapped ones are clustered by all-vs-all minimap2."""
    import glob
    import mappy
    fas = sorted(glob.glob(f"{WD}/classified/*.unknown.fa"))
    recs = []
    for f in fas:
        name = None
        for l in open(f):
            if l.startswith(">"):
                name = l[1:].strip()
            else:
                recs.append((name, l.strip()))
    allref = f"{WD}/all_genomes.fa"
    if not os.path.exists(allref):
        with open(allref, "w") as o:
            for fa in sorted(glob.glob(f"{BASE}/genomes/*/*.fa")):
                g = os.path.basename(fa)[:-3]
                n = 0
                for l in open(fa):
                    if l.startswith(">"):
                        n += 1
                        o.write(f">{g}\n" if n == 1 else f">{g}__{n}\n")
                    else:
                        o.write(l)
    al = mappy.Aligner(allref, preset="map-hifi", best_n=1)
    rows = []
    for name, seq in recs:
        hit = None
        for h in al.map(seq):
            if h.blen >= 200 and h.mlen / h.blen >= 0.97:
                hit = h
                break
        s, n, lin, end, clip = name.split("|")
        if hit is None:
            rows.append(dict(sample=s, read=n, lineage=lin, end=end, clip=int(clip), genome="", pos=0, strand=""))
        else:
            rows.append(dict(sample=s, read=n, lineage=lin, end=end, clip=int(clip), genome=hit.ctg, pos=(hit.r_st + hit.r_en) // 2,
                             strand="+" if hit.strand > 0 else "-", ident=round(hit.mlen / hit.blen, 4)))
    # cluster mapped hits: same genome and position within 40 kb (both sides of one insertion fall together)
    mapped = sorted([r for r in rows if r["genome"]], key=lambda r: (r["genome"], r["pos"]))
    cid = 0
    last = None
    for r in mapped:
        if last is None or r["genome"] != last["genome"] or r["pos"] - last["pos"] > 40000:
            cid += 1
        r["context"] = f"G{cid}"
        last = r
    # unmapped: all-vs-all with minimap2 (ava-pb), union-find at >= 90 % identity over >= 200 bp
    un = [r for r in rows if not r["genome"]]
    if un:
        tmp = f"{WD}/unmapped_unknown.fa"
        with open(tmp, "w") as o:
            for i, r in enumerate(un):
                seq = [s2 for (n2, s2) in recs if n2 == f"{r['sample']}|{r['read']}|{r['lineage']}|{r['end']}|{r['clip']}"][0]
                o.write(f">{i}\n{seq}\n")
        out = subprocess.run(f"{BIN}/minimap2 -x ava-pb -t 4 {tmp} {tmp}", shell=True, capture_output=True, text=True).stdout
        par = list(range(len(un)))
        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for l in out.splitlines():
            t = l.split("\t")
            if t[0] != t[5] and int(t[10]) >= 200 and int(t[9]) / int(t[10]) >= 0.9:
                par[f(int(t[0]))] = f(int(t[5]))
        ids = {}
        for i, r in enumerate(un):
            ids.setdefault(f(i), f"U{len(ids) + 1}")
            r["context"] = ids[f(i)]
    import csv
    with open(f"{WD}/unknown_context_reads.tsv", "w") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample", "read", "element_lineage", "element_end", "clip_bp", "genome_hit", "hit_pos_1based", "hit_strand", "hit_identity", "context"])
        for r in rows:
            w.writerow([r["sample"], r["read"], r["lineage"], r["end"], r["clip"], r["genome"], r["pos"] + 1 if r["genome"] else "", r["strand"], r.get("ident", ""), r["context"]])
    print(len(rows), "unknown-context reads;", len(set(r["context"] for r in rows)), "contexts")


# ---------------------------------------------------------------- tables
def crossover_ambiguity():
    out = {}
    for k, (g, s, e) in SITES.items():
        G = fasta(g)
        ksuf = 0
        while ksuf < 200 and G[s - 2 - ksuf] == G[e - 1 - ksuf]:
            ksuf += 1
        kpre = 0
        while kpre < 200 and G[s - 1 + kpre] == G[e + kpre]:
            kpre += 1
        out[k] = dict(left_shift_ok_bp=ksuf, right_shift_ok_bp=kpre,
                      attL_seq=G[s - 41:s - 1] + "|" + G[s - 1:s + 39], attR_seq=G[e - 40:e] + "|" + G[e:e + 40],
                      circle_seq=G[e - 40:e] + "|" + G[s - 1:s + 39])
    return out


def tables():
    import csv
    lens = json.load(open(f"{WD}/ref_lengths.json"))
    unk = {}
    p = f"{WD}/unknown_context_reads.tsv"
    if os.path.exists(p):
        for r in csv.DictReader(open(p), delimiter="\t"):
            unk.setdefault(r["sample"], []).append(r)
    rows = []
    junc_seqs = collections.defaultdict(collections.Counter)
    circ_rows = []
    for s in SAMPLES:
        d = json.load(open(f"{WD}/classified/{s}.json"))
        for thr in ("0.99+flanklocal", "0.99", "0.995"):
            r = d[thr]
            row = dict(sample=s, date="20" + s.split("_")[1][:2] + "-" + s.split("_")[1][2:4] + "-" + s.split("_")[1][4:6],
                       replicate=s[-1], identity_cutoff=thr)
            for k in SITES:
                row[f"depth_{k}"] = round((r["depth"].get(f"{k}_L", 0) + r["depth"].get(f"{k}_R", 0)) / (2 * FLANK), 2)
            row["depth_elemA"] = round(r["depth"].get("elemA", 0) / lens["elemA"], 2)
            row["depth_elemB"] = round(r["depth"].get("elemB", 0) / lens["elemB"], 2)
            ld = collections.Counter()
            for nm_, (call_, bp_) in d["lineage"].items():
                ld[call_] += bp_
            row["depth_diag_A"] = round(ld["A"] / lens["elemA"], 2)
            row["depth_diag_B"] = round(ld["B"] / lens["elemB"], 2)
            row["depth_ambiguous_AB"] = round(ld["amb"] / lens["elemA"], 2)
            c = collections.Counter()
            lin = collections.defaultdict(collections.Counter)
            for e in r["events"]:
                t, site, name, lg, js = e
                if t in ("OCC_L", "OCC_R"):
                    c[(t, site)] += 1
                    lin[site][d["lineage"].get(name, ["na"])[0]] += 1
                elif t == "EMPTY":
                    c[("EMPTY", site)] += 1
                elif t == "CIRC":
                    c[("CIRC", site)] += 1
                    c[("CIRC_" + lg, site)] += 1
                if thr == "0.99+flanklocal":
                    junc_seqs[(t, site if t != "CIRC" else "", lg if t != "EMPTY" else "")][js] += 1
                    if t == "CIRC":
                        circ_rows.append([s, name, lg, site, js])
            for k in SITES:
                oL, oR, em = c[("OCC_L", k)], c[("OCC_R", k)], c[("EMPTY", k)]
                row[f"{k}_OCC_L"], row[f"{k}_OCC_R"], row[f"{k}_EMPTY"] = oL, oR, em
                fl = oL / (oL + em) if oL + em else None
                fr = oR / (oR + em) if oR + em else None
                fs = [x for x in (fl, fr) if x is not None]
                row[f"{k}_occ_frac"] = round(sum(fs) / len(fs), 4) if fs else ""
                row[f"{k}_lineage_in_junctions"] = ";".join(f"{a}:{b}" for a, b in sorted(lin[k].items()))
            for cl in ("tandem_integrated", "circle_consistent", "undetermined"):
                row[f"CIRC_{cl}"] = c[("CIRC", cl)]
            row["CIRC_total"] = sum(c[("CIRC", cl)] for cl in ("tandem_integrated", "circle_consistent", "undetermined"))
            u = unk.get(s, []) if thr == "0.99+flanklocal" else []
            row["UNK_reads"] = len(r["unk"])
            row["UNK_mapped_to_genome"] = len([x for x in u if x["genome_hit"]])
            row["UNK_contexts"] = len(set(x["context"] for x in u))
            row["UNK_contexts_ge2reads"] = len([1 for cx, n in collections.Counter(x["context"] for x in u).items() if n >= 2])
            rows.append(row)
    cols = list(rows[0].keys())
    with open(f"{WD}/timeseries_table.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(r[k]) for k in cols) + "\n")
    with open(f"{WD}/circle_junction_reads.tsv", "w") as o:
        o.write("sample\tread\telement_lineage\tclass\tjunction_40bp_each_side\n")
        for r in circ_rows:
            o.write("\t".join(r) + "\n")
    js = {"|".join(k): dict(v.most_common(5)) for k, v in junc_seqs.items()}
    json.dump(dict(junction_sequences=js, crossover=crossover_ambiguity()), open(f"{WD}/junction_sequences.json", "w"), indent=1)
    print("wrote", len(rows), "rows")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("--sample")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    if a.cmd == "ref":
        build_ref()
    elif a.cmd == "map":
        map_sample(a.sample, a.threads)
    elif a.cmd == "classify":
        classify(a.sample)
    elif a.cmd == "cluster":
        cluster_unknown()
    elif a.cmd == "tables":
        tables()


if __name__ == "__main__":
    main()
