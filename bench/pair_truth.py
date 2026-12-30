#!/usr/bin/env python
"""Truth of an isolate pair: the long InDels that distinguish two clonal assemblies, with a core and a tolerance set.

Why: the isolate-pair benchmark (plan isolate-pair-benchmark.md, shuai 2026-11-05) mixes the reads of a host isolate and a
relative isolate and asks which of their real differences Finddel finds. Both isolates are clonal and assembled, so the
difference is a finite set that can be read from the two assemblies, never from reads. No single assembly comparison is
exact, so two independent callers vote: method 1 = the existing recipe (minimap2 asm5 + asm10, paftools call, INS / DEL
>= 500 bp, collapsed within 50 bp / 10 %, isolate_truth.collapse), method 2 = svim-asm haploid on an asm5 BAM. An event both
find (same type, starts within 50 bp, sizes within 10 %) is `core` and counts for recall; an event only one finds is
`tolerated` (a hit is no FP, a miss is no FN). A DEL and an INS within 50 bp of each other (either method) are one REP
event (Finddel's class). Where neither caller is clean (alignment ends, strand switches, unaligned host blocks with no
clean event, 2 kb at each end of linear contigs, svim-asm's DUP / INV / BND footprints) the zones are written to
zones.tsv: a record whose breakpoints fall there is neither TP nor FP. Relative contigs that map < 10 % to the host
(plasmids the host lacks) have no host locus: unplaced_rel_contigs.tsv, never events.

Method 3 (breaks, 2026-12-05): a replacement (the relative carries other sequence in place of a host segment) makes
minimap2 END one alignment and START the next, so neither paftools call nor svim-asm reports it, and with blocks < 10 kb
the site had neither event nor zone. break_reps() reads it from the asm5 and asm10 PAFs: two consecutive (by query)
primary anchors (mapq >= 20, aligned >= 2 kb) of one query on one target contig and strand, collinear on the target, with
a target gap tg >= 50, a query gap qg >= 50 and max(tg, qg) >= 500, are a REP (start..end = the target gap, size = tg,
ins_size = qg, seq = the query gap, reverse-complemented on '-'); an overlap of the anchors up to 200 bp is trimmed.
asm5 and asm10 REPs are collapsed (same contig, starts within 50 bp, both sizes within 10 %); a break REP is dropped when
the events of methods 1 + 2 already hold the site (an INS starting within [start - 50, end + 50], a DEL / REP overlapping
it). The rest are REP events of method `break`, ids <host>__<rel>_R0001..: `core` when the asm5 and the asm10 pass give
the same break (two votes, as for INS / DEL), `tolerated` when only one does (shuai 2026-12-05: REP is a class of its
own with recall and precision, reported apart from INS / DEL and not in the main figure); the E ids of methods 1 + 2
are unchanged. The zones are those of methods 1 + 2 (a break REP never removes a zone, so
no caller loses a tolerance it had); a record matching a break REP is a TP because the scorer decides TP before the
zone test. --no-break-rep gives the old truth. Pure insertion / deletion breaks (tg < 50 or qg < 50) are no events;
those >= 500 bp with no event within 50 bp are counted (n_break_indel_uncovered).

Coordinates: 1-based closed, INS start = end = the base before the insertion (= VCF POS), as everywhere in Finddel.
paftools call V lines are 0-based half-open and become 1-based once in build_strain_case.parse_paftools_call (DEL
start = s0 + 1, INS start = s0); svim-asm VCF POS is the base before the event (DEL start = POS + 1, end = POS + |SVLEN|,
INS start = end = POS).

Outputs in --out (cached: an existing truth.tsv is not rebuilt without --force):
  truth.tsv  contig start end type size ins_size seq(empty) af(empty) event_id method core kind
  zones.tsv  contig start end kind        other_sv.tsv  svim-asm DUP / INV / BND records
  unplaced_rel_contigs.tsv   truth_events.fa  inserted sequence of every INS / REP event (name = event_id)
  summary.tsv  host rel n_core n_tolerated n_rep n_ge10k_core n_ge50k_core n_zones zone_bp wall_s n_break_rep n_break_indel_uncovered
               n_break_rep_core (n_core counts the core REPs too)
  work/        PAFs, BAM, svim-asm output

usage: pair_truth.py --host ERR10854400 --rel ERR10042309 --out DIR [--threads 4] [--force] [--no-break-rep]
       pair_truth.py --gather <truth root>      (summary table + markdown by species / bin)
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

BENCH = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH))
import build_strain_case as bsc  # noqa: E402
import isolate_truth as itr  # noqa: E402
import summarize_strain as ss  # noqa: E402
import iso_layout  # noqa: E402

ASM_DIR = iso_layout.LAYOUTS["hifi"].root        # kept for importers; assembly() follows the layout (bench/iso_layout.py)
SVIM_ASM = os.environ.get("SVIM_ASM", "/home/shuaiw/miniconda3/envs/sv_bench/bin/svim-asm")
MIN_EVENT = 500
POS_TOL, SIZE_TOL = 50, 0.1
END_ZONE = 2000
BREAK_MIN_ALN = 2000            # an anchor alignment of a break: aligned length (max of the two spans) and mapq
BREAK_MIN_MAPQ = 20
BREAK_MAX_OVERLAP = 200         # anchors may overlap by this much (trimmed); more = not a clean break
UNPLACED_FRAC = 0.10
MIN_GAP = 50
FOOTPRINT_MAX = 10_000          # a DUP / INV longer than this contributes its two breakpoints, not its whole span
TRUTH_COLS = ["contig", "start", "end", "type", "size", "ins_size", "seq", "af", "event_id", "method", "core", "kind"]
ZONE_COLS = ["contig", "start", "end", "kind"]
OTHER_COLS = ["contig", "start", "end", "type", "size", "id"]


def assembly(iso: str) -> str:
    return iso_layout.current().asm(iso)


def read_fasta(path: str) -> dict[str, str]:
    out, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                out[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


# ------------------------------------------------------------------------------------------------ method 1
def paftools_seqs(paf: str) -> dict:
    """(contig, 1-based start, type) -> inserted sequence of every paftools call INS / DEL >= 50 bp of the PAF (the ALT
    of an INS, the REF of a DEL), keyed as bsc.parse_paftools_call numbers the rows."""
    call = subprocess.run(f"sort -k6,6 -k8,8n {paf} | paftools.js call -l 50 -L 50 -", shell=True, check=True,
                          capture_output=True, text=True, executable="/bin/bash").stdout
    seqs = {}
    for line in call.splitlines():
        f = line.split("\t")
        if len(f) < 8 or f[0] != "V":
            continue
        if f[6] == "-" and f[7] != "-":
            seqs[(f[1], int(f[2]), "INS")] = f[7]
        elif f[7] == "-" and f[6] != "-":
            seqs[(f[1], int(f[2]) + 1, "DEL")] = f[6]
    return seqs


def method1(host_fa: str, rel_fa: str, work: str, threads: int):
    """(events, asm5 PAF records): the INS / DEL >= 500 bp of the asm5 and asm10 passes, collapsed (asm5 before asm10);
    each event carries `seq` (paftools ALT / REF)."""
    rows, seqs, recs5 = [], {}, []
    for ps in ("asm5", "asm10"):
        paf = f"{work}/rel_vs_host.{ps}.paf"
        if not os.path.exists(paf):
            subprocess.run(f"minimap2 -cx {ps} --cs -t {threads} {host_fa} {rel_fa} 2>/dev/null > {paf}.tmp && mv {paf}.tmp {paf}",
                           shell=True, check=True, executable="/bin/bash")
        if ps == "asm5":
            recs5 = bsc.read_paf(paf)
        rows += ss.paftools_indels(paf, "_" + ps)
        for k, v in paftools_seqs(paf).items():
            seqs[k + ("indel_" + ps,)] = v
    diffs = pd.DataFrame(rows, columns=ss.DIFF_COLS)
    ev = itr.collapse(itr.event_rows(diffs, 1, MIN_EVENT))
    out = [dict(contig=e["contig"], start=e["start"], end=e["end"], type=e["type"], size=e["size"], kind=";".join(e["kinds"]),
                seq=seqs.get((e["contig"], e["start"], e["type"], e["kinds"][0]), "")) for e in ev]
    return out, recs5


# ------------------------------------------------------------------------------------------------ method 2
def svim_rows(vcf: str):
    """(events, other): svim-asm VCF -> INS / DEL >= 500 bp (1-based closed; INS start = end = POS, DEL start = POS + 1,
    end = POS + |SVLEN|) and the DUP / INV / BND records (contig start end type size id)."""
    ev, other = [], []
    for line in open(vcf):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        ctg, pos, vid, ref, alt = f[0], int(f[1]), f[2], f[3], f[4]
        info = dict(x.split("=", 1) if "=" in x else (x, "1") for x in f[7].split(";"))
        t = info.get("SVTYPE", "").split(":")[0]
        if t == "INS":
            seq = alt[len(ref):] if not alt.startswith("<") else ""
            size = len(seq) if seq else abs(int(info.get("SVLEN", 0)))
            if size >= MIN_EVENT:
                ev.append(dict(contig=ctg, start=pos, end=pos, type="INS", size=size, kind="svim_asm", seq=seq))
        elif t == "DEL":
            size = abs(int(info.get("SVLEN", len(ref) - 1)))
            if size >= MIN_EVENT:
                seq = ref[1:] if not ref.startswith("<") and len(ref) > 1 else ""
                ev.append(dict(contig=ctg, start=pos + 1, end=pos + size, type="DEL", size=size, kind="svim_asm", seq=seq))
        elif t in ("DUP", "INV", "BND"):
            end = int(info.get("END", pos))
            other.append(dict(contig=ctg, start=pos, end=max(pos, end), type=info.get("SVTYPE", t),
                              size=abs(int(info["SVLEN"])) if "SVLEN" in info else max(0, end - pos), id=vid))
            m = re.search(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]", alt) if t == "BND" else None
            if m:                                              # the mate breakend is a footprint too
                other.append(dict(contig=m.group(1), start=int(m.group(2)), end=int(m.group(2)), type="BND", size=0, id=vid + ".mate"))
    return ev, other


def method2(host_fa: str, rel_fa: str, work: str, threads: int):
    bam = f"{work}/rel_vs_host.asm5.bam"
    if not os.path.exists(bam + ".bai"):
        subprocess.run(f"minimap2 -a -x asm5 --cs -r2k -t {threads} {host_fa} {rel_fa} 2>/dev/null | samtools sort -@ {max(1, threads // 2)} -o {bam}.tmp.bam - "
                       f"&& mv {bam}.tmp.bam {bam} && samtools index {bam}", shell=True, check=True, executable="/bin/bash")
    sv = f"{work}/svim_asm"
    if not os.path.exists(f"{sv}/variants.vcf"):
        os.makedirs(sv, exist_ok=True)
        subprocess.run([SVIM_ASM, "haploid", sv, bam, host_fa], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return svim_rows(f"{sv}/variants.vcf")


# ------------------------------------------------------------------------------------------------ merge
def same_event(a: dict, b: dict) -> bool:
    return itr.same_event(a, b, POS_TOL, SIZE_TOL)


def merge_methods(m1: list[dict], m2: list[dict]) -> list[dict]:
    """Union of the two methods' events: a method-1 event with a same-event partner (type, starts within 50 bp, sizes within
    10 %, closest start first, each method-2 event used once) is core (method 1's coordinates and sequence stand, `seq`
    falls back to method 2's); the rest is tolerated. Rows: the event dict + method, core (bool)."""
    used, out = set(), []
    for e in sorted(m1, key=lambda e: (e["contig"], e["start"])):
        cand = [(abs(f["start"] - e["start"]), j) for j, f in enumerate(m2) if j not in used and same_event(e, f)]
        if cand:
            j = min(cand)[1]
            used.add(j)
            out.append(dict(e, method="asm;svim", core=True, seq=e.get("seq") or m2[j].get("seq", ""),
                            kind=e["kind"] + ";svim_asm"))
        else:
            out.append(dict(e, method="asm", core=False))
    out += [dict(f, method="svim", core=False) for j, f in enumerate(m2) if j not in used]
    return sorted(out, key=lambda e: (e["contig"], e["start"], e["type"]))


def pair_rep(events: list[dict], pos_tol: int = POS_TOL) -> list[dict]:
    """A DEL and an INS of one contig whose starts lie within 50 bp (closest first, each used once) are one REP event:
    start / end / size = the DEL's, ins_size / seq = the INS's, core only when both parts are core, method / kind the union."""
    dels = [e for e in events if e["type"] == "DEL"]
    inss = [e for e in events if e["type"] == "INS"]
    pairs = sorted((abs(d["start"] - i["start"]), a, b) for a, d in enumerate(dels) for b, i in enumerate(inss)
                   if d["contig"] == i["contig"] and abs(d["start"] - i["start"]) <= pos_tol)
    ud, ui, reps = set(), set(), []
    for _, a, b in pairs:
        if a in ud or b in ui:
            continue
        ud.add(a); ui.add(b)
        d, i = dels[a], inss[b]
        meth = ";".join(sorted(set(d["method"].split(";")) | set(i["method"].split(";"))))
        reps.append(dict(d, type="REP", ins_size=i["size"], seq=i.get("seq", ""), core=bool(d["core"] and i["core"]),
                         method=meth, kind=d["kind"] + "+" + i["kind"]))
    rest = [e for k, e in enumerate(dels) if k not in ud] + [e for k, e in enumerate(inss) if k not in ui]
    for e in rest:
        e["ins_size"] = e["size"] if e["type"] == "INS" else 0
    return sorted(reps + rest, key=lambda e: (e["contig"], e["start"]))


# ------------------------------------------------------------------------------------------------ method 3
def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def break_gaps(recs, rel_seq: dict[str, str] | None = None):
    """(reps, pure): from ONE PAF's records, the target / query gaps between consecutive anchors (primary, mapq >=
    BREAK_MIN_MAPQ, aligned >= BREAK_MIN_ALN) of a query that lie on one target contig and strand, collinear on the target.
    reps = REP event dicts (tg >= 50, qg >= 50, max >= 500); pure = dicts (contig start end tg qg) of the other gaps with
    max(tg, qg) >= 500 (a pure insertion or deletion break; start..end = the target interval, INS: start = end = base before)."""
    reps, pure = [], []
    by_q: dict[str, list] = {}
    for r in recs:
        if r.tp == "P" and r.mapq >= BREAK_MIN_MAPQ and max(r.te - r.ts, r.qe - r.qs) >= BREAK_MIN_ALN:
            by_q.setdefault(r.qname, []).append(r)
    for q, rs in sorted(by_q.items()):
        rs.sort(key=lambda r: (r.qs, r.qe))
        for a, b in zip(rs, rs[1:]):
            if a.tname != b.tname or a.strand != b.strand:
                continue
            if a.strand == "+":
                tg = b.ts - a.te
            else:
                tg = a.ts - b.te
            qg = b.qs - a.qe
            if tg < -BREAK_MAX_OVERLAP or qg < -BREAK_MAX_OVERLAP:
                continue
            sh = max(-tg, -qg, 0)                       # the anchors overlap: trim both by the same amount
            tg, qg = tg + sh, qg + sh
            if max(tg, qg) < MIN_EVENT:
                continue
            t0 = a.te - sh if a.strand == "+" else b.te                 # 0-based start of the target gap
            q0 = a.qe - sh                                              # 0-based start of the query gap
            if tg >= MIN_GAP and qg >= MIN_GAP:
                seq = ""
                if rel_seq is not None and q in rel_seq:
                    seq = rel_seq[q][q0:q0 + qg]
                    if a.strand == "-":
                        seq = _revcomp(seq)
                reps.append(dict(contig=a.tname, start=t0 + 1, end=t0 + tg, type="REP", size=tg, ins_size=qg, seq=seq,
                                 qname=q, strand=a.strand))
            else:
                pure.append(dict(contig=a.tname, start=t0 if tg < MIN_GAP else t0 + 1, end=t0 if tg < MIN_GAP else t0 + tg, tg=tg, qg=qg))
    return reps, pure


def break_reps(recs, rel_seq: dict[str, str] | None = None, kind: str = "break_asm5"):
    """REP events from the breaks of one PAF (see break_gaps), with kind / core / method set; plus the pure breaks."""
    reps, pure = break_gaps(recs, rel_seq)
    for e in reps:
        e.update(kind=kind, method="break", core=False)
    return reps, pure


def _same_break(a: dict, b: dict) -> bool:
    return (a["contig"] == b["contig"] and abs(a["start"] - b["start"]) <= POS_TOL
            and abs(a["size"] - b["size"]) <= SIZE_TOL * max(a["size"], b["size"])
            and abs(a["ins_size"] - b["ins_size"]) <= SIZE_TOL * max(a["ins_size"], b["ins_size"]))


def collapse_breaks(r5: list[dict], r10: list[dict]) -> list[dict]:
    """asm5 break REPs stand; an asm10 one without a same-event asm5 partner is added; partners get both kinds."""
    out = [dict(e) for e in r5]
    for f in r10:
        hit = [e for e in out if _same_break(e, f)]
        if hit:
            hit[0]["kind"] = "break_asm5;break_asm10" if "asm10" not in hit[0]["kind"] else hit[0]["kind"]
        else:
            out.append(dict(f))
    return sorted(out, key=lambda e: (e["contig"], e["start"]))


def event_at_site(b: dict, events: list[dict], slack: int = POS_TOL) -> bool:
    """An existing event holds the site [start - slack, end + slack]: an INS starting inside it, a DEL / REP overlapping it."""
    lo, hi = b["start"] - slack, b["end"] + slack
    for e in events:
        if e["contig"] != b["contig"]:
            continue
        if e["type"] == "INS" and lo <= e["start"] <= hi:
            return True
        if e["type"] in ("DEL", "REP") and e["start"] <= hi and e["end"] >= lo:
            return True
    return False


def uncovered_pure(pure5: list[dict], pure10: list[dict], events: list[dict]) -> int:
    """Pure insertion / deletion breaks >= 500 bp (asm5 + asm10, one per contig / start within 50 bp) with no event of
    methods 1 + 2 within 50 bp."""
    uniq: list[dict] = []
    for p in sorted(pure5 + pure10, key=lambda p: (p["contig"], p["start"])):
        if not any(u["contig"] == p["contig"] and abs(u["start"] - p["start"]) <= POS_TOL for u in uniq):
            uniq.append(p)
    return sum(not event_at_site(p, events) for p in uniq)


# ------------------------------------------------------------------------------------------------ zones
def strand_switches(recs, min_aln: int = ss.ALN_MIN) -> list[tuple]:
    """Consecutive host-sorted primary alignments (>= min_aln, one host contig) on different strands: the host interval
    between them is an inversion junction (contig, last base of the first, first base of the second, 'strand_switch')."""
    out = []
    for t in sorted({r.tname for r in recs}):
        rs = sorted((r for r in recs if r.tname == t and r.tp == "P" and max(r.te - r.ts, r.qe - r.qs) >= min_aln),
                    key=lambda r: (r.ts, r.te))
        for a, b in zip(rs, rs[1:]):
            if a.strand != b.strand:
                out.append((t, min(a.te, b.ts + 1), max(a.te, b.ts + 1), "strand_switch"))
    return out


def unaligned_host_blocks(recs, host_len: dict[str, int], min_len: int = MIN_GAP) -> list[tuple]:
    """Host blocks >= min_len that no asm5 primary alignment covers, whole contigs included (contig, start, end, kind)."""
    cov: dict[str, list] = {t: [] for t in host_len}
    for r in recs:
        if r.tp == "P" and r.tname in cov:
            cov[r.tname].append((r.ts, r.te))
    out = []
    for t, n in host_len.items():
        cur = 0
        for s, e in sorted(cov[t]) + [(n, n)]:
            if s - cur >= min_len:
                out.append((t, cur + 1, s, "unaligned"))
            cur = max(cur, e)
    return out


def inside_event(block: tuple, events: list[dict], slack: int = POS_TOL) -> bool:
    """A host block lies inside a clean DEL / REP event (its deleted interval +- slack): the deletion explains it."""
    t, s, e, _ = block
    return any(ev["contig"] == t and ev["type"] in ("DEL", "REP") and s >= ev["start"] - slack and e <= ev["end"] + slack for ev in events)


def build_zones(recs, host_len: dict[str, int], events: list[dict], other: list[dict], linear: set[str]) -> pd.DataFrame:
    z = []
    z += [(t, p, p, "aln_end") for t, p, _, _, _, k in ss.aln_breakpoints(recs) if k == "aln_end"]
    z += strand_switches(recs)
    z += [b for b in unaligned_host_blocks(recs, host_len) if not inside_event(b, events)]
    for t in sorted(linear):
        n = host_len[t]
        z += [(t, 1, min(END_ZONE, n), "linear_end"), (t, max(1, n - END_ZONE + 1), n, "linear_end")]
    for o in other:
        k = "svim_" + o["type"].replace(":", "_")
        if o["end"] - o["start"] <= FOOTPRINT_MAX:
            z.append((o["contig"], o["start"], o["end"], k))
        else:
            z += [(o["contig"], o["start"], o["start"], k + "_end"), (o["contig"], o["end"], o["end"], k + "_end")]
    df = pd.DataFrame(z, columns=ZONE_COLS).drop_duplicates()
    return df.sort_values(["contig", "start", "end"], kind="stable").reset_index(drop=True)


def zone_bp(zones: pd.DataFrame) -> int:
    n = 0
    for _, g in zones.groupby("contig"):
        cur = 0
        for s, e in sorted(zip(g["start"], g["end"])):
            s = max(s, cur + 1)
            if e >= s:
                n += e - s + 1
            cur = max(cur, e)
    return n


def unplaced(recs, rel_len: dict[str, int]) -> pd.DataFrame:
    """Relative contigs with < 10 % of their length aligned (asm5, any record) to any host contig."""
    rows = []
    for q, n in rel_len.items():
        iv = sorted((r.qs, r.qe) for r in recs if r.qname == q)
        cov, cur = 0, 0
        for s, e in iv:
            s = max(s, cur)
            cov += max(0, e - s)
            cur = max(cur, e)
        if cov < UNPLACED_FRAC * n:
            rows.append(dict(rel_contig=q, length=n, aligned_bp=cov, frac=round(cov / n, 4)))
    return pd.DataFrame(rows, columns=["rel_contig", "length", "aligned_bp", "frac"])


# ------------------------------------------------------------------------------------------------ driver
def build(host: str, rel: str, out: str, threads: int = 4, force: bool = False, break_rep: bool = True) -> None:
    if os.path.exists(f"{out}/truth.tsv") and not force:
        print(f"{out}/truth.tsv exists (use --force)")
        return
    t0 = time.time()
    work = f"{out}/work"
    os.makedirs(work, exist_ok=True)
    host_fa, rel_fa = assembly(host), assembly(rel)
    host_seq, rel_seq = read_fasta(host_fa), read_fasta(rel_fa)
    host_len = {k: len(v) for k, v in host_seq.items()}
    m1, recs = method1(host_fa, rel_fa, work, threads)
    m2, other = method2(host_fa, rel_fa, work, threads)
    ev = pair_rep(merge_methods(m1, m2))
    for k, e in enumerate(ev, 1):
        e["event_id"] = f"{host}__{rel}_E{k:04d}"
    ev12, n_break, n_unc = ev, 0, 0                  # zones are those of methods 1 + 2 only
    if break_rep:
        r5, pure5 = break_reps(recs, rel_seq, "break_asm5")
        r10, pure10 = break_reps(bsc.read_paf(f"{work}/rel_vs_host.asm10.paf"), rel_seq, "break_asm10")
        keep = [b for b in collapse_breaks(r5, r10) if not event_at_site(b, ev)]
        for k, b in enumerate(keep, 1):
            b["event_id"] = f"{host}__{rel}_R{k:04d}"
            b["core"] = b["kind"] == "break_asm5;break_asm10"       # two presets agree = core, as two methods do for INS / DEL
        n_break, n_unc = len(keep), uncovered_pure(pure5, pure10, ev)
        ev = sorted(ev + keep, key=lambda e: (e["contig"], e["start"]))      # stable: the E rows keep their order
    T = pd.DataFrame([dict(e, af="") for e in ev], columns=TRUTH_COLS + []) if ev else pd.DataFrame(columns=TRUTH_COLS)
    fa = [(e["event_id"], e["seq"]) for e in ev if e["type"] in ("INS", "REP") and e.get("seq")]
    T["seq"] = ""                                   # evaluate.py's seq column stays empty; the sequences are in truth_events.fa
    linear = {c for c in host_len if c.endswith("_L")}
    Z = build_zones(recs, host_len, ev12, other, linear)
    U = unplaced(recs, {k: len(v) for k, v in rel_seq.items()})
    Z.to_csv(f"{out}/zones.tsv", sep="\t", index=False)
    pd.DataFrame(other, columns=OTHER_COLS).to_csv(f"{out}/other_sv.tsv", sep="\t", index=False)
    U.to_csv(f"{out}/unplaced_rel_contigs.tsv", sep="\t", index=False)
    with open(f"{out}/truth_events.fa", "w") as fh:
        for n, s in fa:
            fh.write(f">{n}\n{s}\n")
    big = T["size"].where(T["size"] >= T["ins_size"], T["ins_size"]) if len(T) else T["size"]
    s = dict(host=host, rel=rel, n_core=int(T["core"].sum()), n_tolerated=int((~T["core"].astype(bool)).sum()),
             n_rep=int((T["type"] == "REP").sum()), n_ge10k_core=int(((big >= 10_000) & T["core"].astype(bool)).sum()),
             n_ge50k_core=int(((big >= 50_000) & T["core"].astype(bool)).sum()), n_zones=len(Z), zone_bp=zone_bp(Z),
             wall_s=round(time.time() - t0, 1))
    if break_rep:
        s.update(n_break_rep=n_break, n_break_indel_uncovered=n_unc, n_break_rep_core=sum(bool(b["core"]) for b in keep))
    pd.DataFrame([s]).to_csv(f"{out}/summary.tsv", sep="\t", index=False)
    T.to_csv(f"{out}/truth.tsv.tmp", sep="\t", index=False)
    os.replace(f"{out}/truth.tsv.tmp", f"{out}/truth.tsv")       # last: its presence = the pair is done
    print(pd.DataFrame([s]).to_string(index=False))


def gather(root: str) -> None:
    files = sorted(Path(root).glob("*/summary.tsv"))
    S = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
    cand = Path(root).parent / "pairs_candidates.tsv"
    if cand.exists():
        c = pd.read_csv(cand, sep="\t")[["species", "host", "rel", "ani", "bin"]]
        S = S.merge(c, on=["host", "rel"], how="left")
    S.to_csv(f"{root}/pair_truth_summary.tsv", sep="\t", index=False)
    lines = [f"{len(S)} pairs", ""]
    if "species" in S:
        g = S.groupby(["species", "bin"]).agg(pairs=("host", "size"), core_median=("n_core", "median"), tolerated_median=("n_tolerated", "median"),
                                              ge10k_core_median=("n_ge10k_core", "median"), ge50k_core_median=("n_ge50k_core", "median"),
                                              zone_bp_median=("zone_bp", "median"), wall_s_median=("wall_s", "median")).reset_index()
        cols = list(g.columns)
        lines += ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
        lines += ["| " + " | ".join(str(x) for x in r) + " |" for r in g.itertuples(index=False)]
    Path(f"{root}/pair_truth_summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--host"); ap.add_argument("--rel"); ap.add_argument("--out")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 4)))
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--gather", metavar="ROOT")
    ap.add_argument("--layout", choices=sorted(iso_layout.LAYOUTS), help="isolate layout (default: $FINDDEL_ISO_LAYOUT or hifi)")
    ap.add_argument("--no-break-rep", action="store_true", help="skip method 3 (the old truth)")
    a = ap.parse_args()
    if a.layout:
        iso_layout.set_layout(a.layout)
    if a.gather:
        return gather(a.gather)
    if not (a.host and a.rel and a.out):
        ap.error("--host, --rel and --out are required")
    build(a.host, a.rel, a.out, a.threads, a.force, not a.no_break_rep)


if __name__ == "__main__":
    main()
