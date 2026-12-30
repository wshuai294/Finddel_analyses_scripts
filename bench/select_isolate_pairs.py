#!/usr/bin/env python
"""Candidate isolates and host / relative pairs of the isolate-pair benchmark (iso_pair_v1), chosen from assemblies only.

Why: strain_v1 mixes real isolate reads, but its hosts were picked for ANI-bin occupancy, not for cleanliness, and its
truth only scored recall. The isolate-pair benchmark (plan isolate-pair-benchmark.md, shuai 2026-11-05) mixes the reads of
TWO PURE cultures (host A, relative B) so that the only InDels of the mixture are the real host-vs-relative differences,
and every record on the host is a true event or a false one. This script is the cheap front end (no read is touched):
Step 0 keeps, per species, the HQ isolates whose assembly-level purity values pass a strict bar (candidate: CheckM2
contamination < 1 % and completeness >= 95 %, longest contig circular `_C`, <= 10 contigs, hifiasm alternate contigs
(a_ctg: bubbles = a second haplotype or strain in the reads) < 50 kb in total, mapped-read ratio >= 0.99; a missing file
gives NA and candidate False with the reason, never a guessed value), computes skani ANI over the candidates, and lists
every host / relative pair inside 97.0 <= ANI < 99.98 (host chromosome depth >= 50x, relative >= 25x), at most 8 hosts
per species (the deepest-first hosts whose relatives fill the most ANI bins, select_strain_sets' rule) and 25 relatives
per host and bin (deepest first). Step 1 aligns each relative to the host assembly (minimap2 -cx asm5 and asm10 --cs,
paftools.js call, the INS / DEL >= 500 bp collapsing of isolate_truth.py: the summarize_strain.relative_diffs recipe)
and counts the long events and the collinearity; `--gather` ranks the pairs. Purity on the reads (step 2) decides later.

Bins (as in select_strain_sets): B1 >= 99.9, B2 [99.5, 99.9), B3 [99.0, 99.5), B4 [98.0, 99.0), B5 < 98.0.
All positions in the events tables are 1-based closed (INS start = end = the base before the insertion).

Collinearity (per pair, on the HOST chromosome of length L, from the asm5 PAF of the relative's assembly to the host):
take the primary alignments (tp:A:P) whose target is the host chromosome and whose target span is >= 10 kb. Each
alignment lies on the + or the - strand of the host. The covered bases of one strand are the UNION of the target
intervals of that strand's alignments (alignments overlapping on the host count once; an overlap is never a gap and
never double counted). The relative's orientation is the strand with the larger union; alignments on the other strand
are the strand switches (an inversion or a rearranged block: sorted by host start, each places a switch between its
neighbours and is excluded from the coverage). collinearity = union of the dominant strand / L; n_switch = the number of
consecutive-alignment pairs (sorted by host start, all >= 10 kb alignments) with different strands. A relative
chromosome broken over several contigs is still collinear (the union does not care about the query contig).

Writes under --out (default /groups/banfield/projects/multienv/findel/sim/iso_pair_v1):
  candidates_<code>.tsv   every HQ isolate of the species with each purity value, candidate, reason, host_ok, rel_ok
  ani_<code>.tsv          skani triangle --sparse of the candidates' assemblies (both aligned fractions)
  pairs_todo_<code>.tsv   the bounded pair list (species_code, species, host, rel, ani, af_host, af_rel, bin, host_chrom,
                          host_chrom_len, host_depth, rel_depth, assembly paths)
  hosts.txt               `<code>\\t<host>` per line, one SLURM array task each
  pairs/<host>/<rel>.tsv          the collapsed events >= 500 bp (contig start end type size kind)
  pairs/<host>/<rel>.summary.tsv  one row: host rel n500 n10k n50k largest collinearity n_switch
  pairs_candidates.tsv    (--gather) every summarised pair ranked within species and bin by n10k then n500, ok =
                          collinearity >= 0.90

Layouts (bench/iso_layout.py; `--layout` or $FINDDEL_ISO_LAYOUT, default hifi = everything above):
  ont   public Oxford Nanopore isolates (bench/ont_isolates/prepare_public_isolates.py). The public assemblies have no
        hifiasm alternate contigs, so the a_ctg gate does not exist (actg_bp NA, not applied). The reads are downloaded
        later: chrom_depth is an ESTIMATE (ONT bases / assembly size, depth_source says so), map_ratio is NA and does NOT
        fail the candidate (gates_pending lists it); the measured depths and the mapped-read ratio gate are applied after
        the reads are mapped. gtdb_species is NA (the submitter's species is used). Contamination < 1 %, completeness
        >= 95 %, circular chromosome, <= 10 contigs apply as before.
Options: --max-hosts N / --max-rel-per-bin N (defaults 8 / 25, 0 = no cap); --group-table TSV (isolate, group): pairs
only between two isolates of one group (the dev / held-out split), `group` column in pairs_todo / pairs_candidates and
pairs_occupancy.tsv (pairs per species, group and bin).

usage: select_isolate_pairs.py [--species "Escherichia coli" ...] [--out DIR] [--threads 8]      (step 0)
       select_isolate_pairs.py --task <code> <host> [--threads N] [--keep-paf]                   (step 1, one host)
       select_isolate_pairs.py --gather                                                          (step 1 summary)
"""
from __future__ import annotations

import argparse
import glob
import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

BENCH = Path(__file__).resolve().parent
sys.path.insert(0, str(BENCH))
import build_strain_case as bsc  # noqa: E402
import isolate_truth as itr  # noqa: E402
import select_strain_sets as sss  # noqa: E402
import iso_layout  # noqa: E402

BATCH = sss.BATCH                       # hifi-layout values; the live ones come from iso_layout.current()
SPECIES_TABLE = sss.SPECIES_TABLE
SKANI = sss.SKANI
OUT = "/groups/banfield/projects/multienv/findel/sim/iso_pair_v1"
DEFAULT_SPECIES = ["Escherichia coli", "Klebsiella pneumoniae", "Salmonella enterica", "Staphylococcus aureus",
                   "Streptococcus pneumoniae", "Campylobacter_D jejuni"]
BINS = sss.BINS
ANI_MIN, ANI_MAX = 97.0, 99.98
HOST_DEPTH, REL_DEPTH = 50.0, 25.0
MAX_HOSTS, MAX_REL_PER_BIN = 8, 25
ALN_MIN = 10_000
MIN_EVENT = 500
OK_COLLINEARITY = 0.90
CAND = dict(max_contam=1.0, min_compl=95.0, max_contigs=10, max_actg=50_000, min_ratio=0.99)
CAND_COLS = ["isolate", "species", "gtdb_species", "contamination", "completeness", "n_contigs", "asm_size", "chrom",
             "chrom_len", "chrom_depth", "chrom_circular", "actg_bp", "map_ratio", "candidate", "host_ok", "rel_ok", "reason"]
# ont layout only: chrom_depth there is an ESTIMATE (ONT bases / assembly size), the reads are not mapped yet
CAND_COLS_ONT = CAND_COLS + ["depth_source", "gates_pending"]


def species_code(name: str) -> str:
    """eco / kpn / sen / sau / spn / cje: genus initial + the first two letters of the epithet."""
    parts = name.replace("_", " ").split()
    return (parts[0][0] + parts[-1][:2]).lower()


# ------------------------------------------------------------------------------------------------ pure functions
def bin_of(ani: float) -> str:
    """B1 >= 99.9, B2 [99.5, 99.9), B3 [99.0, 99.5), B4 [98.0, 99.0), B5 < 98.0 ('' for NaN)."""
    if ani is None or pd.isna(ani):
        return ""
    return sss.bin_of(float(ani))


def candidate_reasons(r: dict) -> list[str]:
    """The reasons an isolate is not a candidate (empty = candidate); an NA value is a reason, never passed."""
    why = []

    def num(k):
        v = r.get(k)
        return None if v is None or (isinstance(v, float) and pd.isna(v)) else v
    c = num("contamination")
    why.append("contamination NA" if c is None else f"contamination {c} >= {CAND['max_contam']}" if not c < CAND["max_contam"] else "")
    c = num("completeness")
    why.append("completeness NA" if c is None else f"completeness {c} < {CAND['min_compl']}" if not c >= CAND["min_compl"] else "")
    ch = r.get("chrom")
    why.append("chromosome NA" if not isinstance(ch, str) or not ch else "" if r.get("chrom_circular") is True else "chromosome not circular")
    c = num("n_contigs")
    why.append("n_contigs NA" if c is None else f"n_contigs {c} > {CAND['max_contigs']}" if not c <= CAND["max_contigs"] else "")
    L = iso_layout.current()
    if L.has_actg:                      # public assemblies have no hifiasm alternate contigs: no equivalent gate
        c = num("actg_bp")
        why.append("a_ctg NA" if c is None else f"a_ctg {c} bp >= {CAND['max_actg']}" if not c < CAND["max_actg"] else "")
    if L.has_map_ratio:                 # ont layout: needs the reads (downloaded later); applied after they are mapped
        c = num("map_ratio")
        why.append("mapped ratio NA" if c is None else f"mapped ratio {c:.4f} < {CAND['min_ratio']}" if not c >= CAND["min_ratio"] else "")
    return [w for w in why if w]


def add_flags(df: pd.DataFrame) -> pd.DataFrame:
    """candidate / reason / host_ok / rel_ok columns from the purity values."""
    df = df.copy()
    reasons = [candidate_reasons(r) for r in df.to_dict("records")]
    df["candidate"] = [not x for x in reasons]
    df["reason"] = ["; ".join(x) for x in reasons]
    d = pd.to_numeric(df["chrom_depth"], errors="coerce")
    df["host_ok"] = df["candidate"] & (d >= HOST_DEPTH)
    df["rel_ok"] = df["candidate"] & (d >= REL_DEPTH)
    return df


def merge_len(iv: list[tuple[int, int]]) -> int:
    """Length of the union of half-open intervals."""
    tot, cur_e = 0, None
    for s, e in sorted(iv):
        if cur_e is None or s > cur_e:
            tot += e - s
            cur_e = e
        elif e > cur_e:
            tot += e - cur_e
            cur_e = e
    return tot


def collinearity(recs, chrom: str, chrom_len: int, min_aln: int = ALN_MIN) -> tuple[float, int]:
    """(collinearity, n_switch) of a relative on the host chromosome (definition in the module docstring)."""
    al = sorted((r.ts, r.te, r.strand) for r in recs if r.tp == "P" and r.tname == chrom and r.te - r.ts >= min_aln)
    if not al or chrom_len <= 0:
        return 0.0, 0
    cov = {s: merge_len([(a, b) for a, b, st in al if st == s]) for s in "+-"}
    n_switch = sum(al[i][2] != al[i + 1][2] for i in range(len(al) - 1))
    return round(max(cov.values()) / chrom_len, 4), n_switch


def event_counts(events: list[dict]) -> dict:
    """n500 / n10k / n50k / largest of the collapsed INS + DEL events (size >= 500 already)."""
    sz = [e["size"] for e in events if e["type"] in ("INS", "DEL")]
    return dict(n500=sum(s >= 500 for s in sz), n10k=sum(s >= 10_000 for s in sz), n50k=sum(s >= 50_000 for s in sz),
                largest=max(sz) if sz else 0)


def select_pairs(pairs: pd.DataFrame, max_hosts: int = MAX_HOSTS, max_rel: int = MAX_REL_PER_BIN) -> pd.DataFrame:
    """Bound a species' candidate pair table (columns host, rel, ani, bin, host_depth, rel_depth; every row already inside
    the ANI window and host_ok / rel_ok): the hosts whose relatives fill the most bins (bins non-empty, bins with >= 2,
    host depth) up to max_hosts, and per host and bin the deepest max_rel relatives (0 = no cap)."""
    if not len(pairs):
        return pairs
    hosts = []
    for h, g in pairs.groupby("host"):
        cnt = g["bin"].value_counts()
        hosts.append(((int((cnt > 0).sum()), int((cnt >= 2).sum()), float(g["host_depth"].iloc[0])), h))
    keep = [h for _, h in sorted(hosts, reverse=True)[:max_hosts or None]]
    p = pairs[pairs["host"].isin(keep)].copy()
    p = p.sort_values(["host", "bin", "rel_depth"], ascending=[True, True, False])
    if max_rel:
        p = p.groupby(["host", "bin"], sort=False).head(max_rel)
    order = {h: i for i, h in enumerate(keep)}
    return p.assign(_o=p["host"].map(order)).sort_values(["_o", "bin", "rel_depth"], ascending=[True, True, False]).drop(columns="_o").reset_index(drop=True)


def pair_table(cand: pd.DataFrame, ani: pd.DataFrame, groups: dict | None = None) -> pd.DataFrame:
    """Every ordered (host, rel) pair of the candidate table inside the ANI window: host in host_ok, rel in rel_ok,
    host != rel; af_host / af_rel are the aligned fractions of the host / the relative (either skani orientation).
    groups (isolate -> group): only pairs inside one group stay (an isolate without a group has no pair), column `group`."""
    c = cand.set_index("isolate")
    fwd = ani.rename(columns={"iso_ref": "host", "iso_query": "rel", "Align_fraction_ref": "af_host", "Align_fraction_query": "af_rel"})
    rev = ani.rename(columns={"iso_query": "host", "iso_ref": "rel", "Align_fraction_query": "af_host", "Align_fraction_ref": "af_rel"})
    p = pd.concat([fwd[["host", "rel", "ANI", "af_host", "af_rel"]], rev[["host", "rel", "ANI", "af_host", "af_rel"]]])
    p = p[(p["host"] != p["rel"]) & (p["ANI"] >= ANI_MIN) & (p["ANI"] < ANI_MAX)]
    p = p[p["host"].map(c["host_ok"]).fillna(False).astype(bool) & p["rel"].map(c["rel_ok"]).fillna(False).astype(bool)].copy()
    p = p.rename(columns={"ANI": "ani"})
    if groups is not None:
        p = p.reset_index(drop=True)
        gh, gr = p["host"].map(groups), p["rel"].map(groups)
        p = p[gh.notna() & (gh == gr)].copy()
        p["group"] = gh[p.index]
    p["bin"] = p["ani"].map(bin_of)
    p["host_depth"] = p["host"].map(c["chrom_depth"])
    p["rel_depth"] = p["rel"].map(c["chrom_depth"])
    return p.reset_index(drop=True)


# ------------------------------------------------------------------------------------------------ step 0 readers
def _first_float(path: str, col: str):
    try:
        t = pd.read_csv(path, sep="\t")
        return float(t[col].iloc[0])
    except Exception:
        return None


def actg_total(gfa: str):
    """Total bp of the hifiasm alternate contigs: the S lines' LN:i tag, else their sequence length (None = no file)."""
    if not os.path.exists(gfa):
        return None
    tot = 0
    with open(gfa) as f:
        for line in f:
            if not line.startswith("S\t"):
                continue
            fl = line.rstrip("\n").split("\t")
            ln = next((int(x[5:]) for x in fl[3:] if x.startswith("LN:i:")), None)
            tot += ln if ln is not None else (len(fl[2]) if fl[2] != "*" else 0)
    return tot


def isolate_row(r: pd.Series) -> dict:
    iso = r["sample"]
    L = iso_layout.current()
    d = os.path.join(L.root, iso)
    p = sss.iso_paths(iso)
    row = dict(isolate=iso, species=r["species"], chrom=r["chrom"], chrom_len=int(r["chrom_len"]), chrom_depth=float(r["chrom_depth"]),
               chrom_circular=str(r["chrom"]).endswith("_C"))
    row["contamination"] = _first_float(os.path.join(d, "checkM2", "quality_report.tsv"), "Contamination")
    row["completeness"] = _first_float(os.path.join(d, "checkM2", "quality_report.tsv"), "Completeness")
    fai = p["assembly"] + ".fai"
    if os.path.exists(fai):
        row["asm_size"], row["n_contigs"] = sss.asm_stats(iso)
    else:
        row["asm_size"], row["n_contigs"] = None, None
    row["actg_bp"] = actg_total(os.path.join(d, f"{iso}.hifiasm.a_ctg.gfa")) if L.has_actg else None
    row["map_ratio"] = None
    if L.has_map_ratio:
        try:
            row["map_ratio"] = float(pd.read_csv(os.path.join(d, f"{iso}.align.count.csv"))["ratio"].iloc[0])
        except Exception:
            row["map_ratio"] = None
    g = None
    if L.has_gtdb:                      # ont layout: the submitter's species only (gtdb_species NA)
        try:
            t = pd.read_csv(os.path.join(d, "GTDB", "gtdbtk.bac120.summary.tsv"), sep="\t")
            m = re.search(r"s__([^;]*)", str(t["classification"].iloc[0]))
            g = m.group(1) if m else None
        except Exception:
            pass
    row["gtdb_species"] = g
    if not L.has_map_ratio:
        row["depth_source"] = "estimate (ONT bases / assembly size), not measured"
        row["gates_pending"] = "map_ratio;measured_depth (after the reads are mapped)"
    return row


def step0(a) -> None:
    os.makedirs(a.out, exist_ok=True)
    table = pd.read_csv(a.table, sep="\t", dtype=str)
    hosts_lines = []
    summary = []
    cols0 = CAND_COLS if iso_layout.current().has_map_ratio else CAND_COLS_ONT
    groups = None
    if a.group_table:
        g = pd.read_csv(a.group_table, sep="\t", dtype=str)
        groups = dict(zip(g["isolate"], g["group"]))
    occ = []
    for sp in a.species:
        code = species_code(sp)
        t = table[table["species"] == sp]
        cand = add_flags(pd.DataFrame([isolate_row(r) for _, r in t.iterrows()])) if len(t) else pd.DataFrame(columns=cols0)
        cand = cand.sort_values("chrom_depth", ascending=False)[cols0].reset_index(drop=True)
        cand.to_csv(os.path.join(a.out, f"candidates_{code}.tsv"), sep="\t", index=False, na_rep="NA")
        nc = int(cand["candidate"].sum())
        ani_path = os.path.join(a.out, f"ani_{code}.tsv")
        if nc < 2:
            print(f"{code} {sp}: {nc} candidates, nothing to pair")
            summary.append((code, sp, len(cand), nc, 0, 0, {}))
            continue
        cc = cand[cand["candidate"]]
        ani = sss.run_skani(list(cc["isolate"]), ani_path, a.threads)
        pairs = pair_table(cc, ani, groups)
        sel = select_pairs(pairs, a.max_hosts, a.max_rel_per_bin)
        c = cc.set_index("isolate")
        sel.insert(0, "species_code", code)
        sel.insert(1, "species", sp)
        sel["host_chrom"] = sel["host"].map(c["chrom"])
        sel["host_chrom_len"] = sel["host"].map(c["chrom_len"])
        if groups is not None and len(sel):
            occ += [(code, sp, gname, b, int(n)) for (gname, b), n in sel.groupby(["group", "bin"]).size().items()]
        sel["host_assembly"] = sel["host"].map(lambda i: sss.iso_paths(i)["assembly"])
        sel["rel_assembly"] = sel["rel"].map(lambda i: sss.iso_paths(i)["assembly"])
        sel.to_csv(os.path.join(a.out, f"pairs_todo_{code}.tsv"), sep="\t", index=False)
        hs = list(dict.fromkeys(sel["host"]))
        hosts_lines += [f"{code}\t{h}" for h in hs]
        summary.append((code, sp, len(cand), nc, len(hs), len(sel), sel["bin"].value_counts().to_dict(),
                        len(pairs), pairs["bin"].value_counts().to_dict()))
    if groups is not None:
        pd.DataFrame(occ, columns=["species_code", "species", "group", "bin", "n_pairs"]).to_csv(
            os.path.join(a.out, "pairs_occupancy.tsv"), sep="\t", index=False)
    with open(os.path.join(a.out, "hosts.txt"), "w") as f:
        f.write("".join(l + "\n" for l in hosts_lines))
    print(f"{'code':5s} {'species':26s} {'HQ':>4s} {'cand':>5s} {'hosts':>5s} {'pairs':>5s}  pairs per bin (selected / all in window)")
    for s in summary:
        bins = "  ".join(f"{b}:{s[6].get(b, 0)}" + (f"/{s[8].get(b, 0)}" if len(s) > 8 else "") for b, _, _ in BINS)
        print(f"{s[0]:5s} {s[1]:26s} {s[2]:4d} {s[3]:5d} {s[4]:5d} {s[5]:5d}  {bins}")


# ------------------------------------------------------------------------------------------------ step 1
def align_events(host_fa: str, rel_fa: str, prefix: str, threads: int, keep_paf: bool):
    """(events, asm5 PAF records): paftools indels of the asm5 and asm10 passes (summarize_strain.paftools_indels), the
    INS / DEL >= 500 bp rows collapsed as isolate_truth does (asm5 before asm10)."""
    import summarize_strain as ss
    rows, recs5, pafs = [], [], []
    for ps in ("asm5", "asm10"):
        paf = f"{prefix}.{ps}.paf"
        pafs.append(paf)
        subprocess.run(f"minimap2 -cx {ps} --cs -t {threads} {host_fa} {rel_fa} 2>/dev/null > {paf}.tmp && mv {paf}.tmp {paf}",
                       shell=True, check=True, executable="/bin/bash")
        if ps == "asm5":
            recs5 = bsc.read_paf(paf)
        rows += ss.paftools_indels(paf, "_" + ps)
    diffs = pd.DataFrame(rows, columns=ss.DIFF_COLS)
    ev = itr.collapse(itr.event_rows(diffs, 1, MIN_EVENT))
    ev = sorted(({k: e[k] for k in ("contig", "start", "end", "type", "size")} | {"kind": ";".join(e["kinds"])} for e in ev),
                key=lambda e: (e["contig"], e["start"]))
    if not keep_paf:
        for p in pafs:
            os.remove(p)
    return ev, recs5


def task(a, code: str, host: str) -> None:
    todo = pd.read_csv(os.path.join(a.out, f"pairs_todo_{code}.tsv"), sep="\t")
    todo = todo[todo["host"] == host]
    if not len(todo):
        sys.exit(f"no pair of host {host} in pairs_todo_{code}.tsv")
    d = os.path.join(a.out, "pairs", host)
    os.makedirs(d, exist_ok=True)
    for i, r in enumerate(todo.itertuples(), 1):
        summ = os.path.join(d, f"{r.rel}.summary.tsv")
        if os.path.exists(summ):
            continue
        ev, recs = align_events(r.host_assembly, r.rel_assembly, os.path.join(d, r.rel), a.threads, a.keep_paf)
        col, nsw = collinearity(recs, r.host_chrom, int(r.host_chrom_len))
        ev_df = pd.DataFrame(ev, columns=["contig", "start", "end", "type", "size", "kind"])
        ev_df.to_csv(os.path.join(d, f"{r.rel}.tsv"), sep="\t", index=False)
        s = dict(host=host, rel=r.rel, **event_counts(ev), collinearity=col, n_switch=nsw)
        pd.DataFrame([s]).to_csv(summ + ".tmp", sep="\t", index=False)
        os.replace(summ + ".tmp", summ)
        print(f"[{i}/{len(todo)}] {host} {r.rel} {r.bin} ani {r.ani:.2f} n500 {s['n500']} n10k {s['n10k']} collinearity {col}", flush=True)


def gather(a) -> None:
    todo = pd.concat([pd.read_csv(p, sep="\t") for p in sorted(glob.glob(os.path.join(a.out, "pairs_todo_*.tsv")))], ignore_index=True)
    sm = [pd.read_csv(p, sep="\t") for p in sorted(glob.glob(os.path.join(a.out, "pairs", "*", "*.summary.tsv")))]
    if not sm:
        sys.exit("no summaries yet")
    sm = pd.concat(sm, ignore_index=True)
    m = todo.merge(sm, on=["host", "rel"], how="inner")
    m["ok"] = m["collinearity"] >= OK_COLLINEARITY
    m = m.sort_values(["species", "bin", "n10k", "n500"], ascending=[True, True, False, False]).reset_index(drop=True)
    m["rank"] = m.groupby(["species", "bin"]).cumcount() + 1
    cols = ["species", "host", "rel"] + (["group"] if "group" in m.columns else []) + ["ani", "bin", "n500", "n10k", "n50k", "largest", "collinearity", "n_switch", "host_depth", "rel_depth", "ok", "rank"]
    m[cols].to_csv(os.path.join(a.out, "pairs_candidates.tsv"), sep="\t", index=False)
    print(f"{len(m)} of {len(todo)} pairs summarised; ok {int(m['ok'].sum())}")
    print(m[m["ok"]].groupby(["species", "bin"]).agg(pairs=("rel", "size"), max_n10k=("n10k", "max")).to_string())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", action="append", help="species string as in species_choice.tsv, repeatable (default: six)")
    ap.add_argument("--layout", choices=sorted(iso_layout.LAYOUTS), help="isolate layout (default: $FINDDEL_ISO_LAYOUT or hifi)")
    ap.add_argument("--out", default=None, help="default: the layout's output root (hifi: " + OUT + ")")
    ap.add_argument("--table", default=None, help="species table (default: the layout's)")
    ap.add_argument("--max-hosts", type=int, default=MAX_HOSTS, help="hosts per species (0 = no cap)")
    ap.add_argument("--max-rel-per-bin", type=int, default=MAX_REL_PER_BIN, help="relatives per host and bin (0 = no cap)")
    ap.add_argument("--group-table", help="TSV isolate, group: pairs only inside one group; `group` column in pairs_todo / pairs_candidates")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--task", nargs=2, metavar=("CODE", "HOST"), help="step 1 for one host (the SLURM array task)")
    ap.add_argument("--gather", action="store_true")
    ap.add_argument("--keep-paf", action="store_true")
    a = ap.parse_args()
    if a.layout:
        iso_layout.set_layout(a.layout)
    L = iso_layout.current()
    a.out = a.out or L.out_root
    a.table = a.table or L.species_table
    a.species = a.species or DEFAULT_SPECIES
    if a.gather:
        gather(a)
    elif a.task:
        task(a, *a.task)
    else:
        step0(a)


if __name__ == "__main__":
    main()
