#!/usr/bin/env python
"""Cases of the isolate-pair benchmark (iso_pair_v1): a host isolate's assembly as the reference, reads from two PURE
isolates, the truth the real difference between the two assemblies (bench/pair_truth.py).

Why (plan isolate-pair-benchmark, step 4): there is no spike-in. Both isolates were sequenced pure, so the InDels
between their assemblies are real, with real breakpoints and real repeat context, and every read is labelled by its
isolate (prefix `host_` / `rel_` / `bg_`, sources.tsv), so the allele fraction of the relative is exact: a x D of the
relative's reads on the host's whole assembly (a = 1.0: the relative's reads alone, the reference-switch case). The
reference is the host's WHOLE assembly (every contig), the supported one-genome mode (all reads against ONE genome).
Draws use a seeded hash of the read name (bench/build_strain_case.py: keep_read, subsample_fastq), so the draws at
different a / D of one (isolate, seed) are nested, i.e. paired.

Usage:
  build_pair_case.py --host ISO --rel ISO --af 0.3 --depth 30 --seed 1 [--bg 0|1] [--code sau] --outroot DIR
  build_pair_case.py --grid pairs.tsv --outroot DIR      (pairs.tsv: <code>\\t<host>\\t<rel> per line)
  build_pair_case.py --self ISO [ISO ...] --code sau [--cap-depth 300] --outroot DIR
  build_pair_case.py --self-list isolates.tsv [--cap-depth 300] --outroot DIR      (<code>\\t<isolate> per line)

Self cases (step 2b, the InDel self-run): <outroot>/self_<code>_<iso>/all_s1/ holds ONE isolate's own reads (all of
them, prefix `host_`, capped at --cap-depth x of the chromosome depth by the seeded name-hash draw; an isolate under the
cap keeps every read) against its own whole assembly (ref.fa, contigs.txt = contigs >= 100 kb), sources.tsv with role
host, an EMPTY truth.tsv + TRUTH_PLACEHOLDER (bench/self_screen.py counts the records; a self case is never scored),
and a manifest row (rel `-`, bin `self`, af 0, status built_self) so scripts/run_pair_grid_slurm.sh runs it unchanged.

Case dir <outroot>/pair_<code>_<host>_<rel>/af<a>_d<D>_bg<b>_s<seed>/ with ref.fa(.fai) (the host assembly),
contigs.txt (host contigs >= 100 kb), reads.fq, sources.tsv (read, role, isolate), README.tsv, and truth.tsv /
zones.tsv / truth_events.fa linked from <iso_pair_v1>/truth/<host>__<rel>/ (absent truth: a WARNING, an empty
placeholder truth.tsv and the marker file TRUTH_PLACEHOLDER, which the runner refuses to score). One row per case is
appended to <outroot>/manifest.tsv. A case whose reads.fq exists is skipped.
Depth: target depth is on the isolate's chromosome. In the ont layout it is the MEASURED chromosome depth of
<ont_isolates>/qc_isolates.tsv (bench/ont_isolates/qc_table.py; an isolate missing there is an error, never the ENA-based
estimate of pairs_candidates.tsv), and --bg 1 is refused (the background reads are PacBio). In the hifi layout its chromosome depth comes from pairs_candidates.tsv (host_depth /
rel_depth) when the pair is listed, else (yield of the qc fastq / total assembly length), cached in
<outroot>/_cache/depth_<iso>.txt. Background (--bg 1): the `bg` rows of the strain_v1 manifest (kpn's for any species
but sau) at 10x each, prefix `bg_`.
"""
from __future__ import annotations

import argparse
import fcntl
import os
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_strain_case import fastq_records, keep_read, log, write_fq  # noqa: E402
import iso_layout  # noqa: E402

# hifi-layout values, kept for importers; None in a signature = the active layout (bench/iso_layout.py)
ISO_ROOT = iso_layout.LAYOUTS["hifi"].root
PAIR_ROOT = iso_layout.LAYOUTS["hifi"].out_root
MANIFEST_DIR = "/groups/banfield/projects/multienv/findel/sim/strain_v1"
MIN_CONTIG = 100_000
BG_DEPTH = 10.0
MANIFEST_COLS = ["species", "host", "rel", "bin", "ani", "af", "depth", "bg", "seed", "case_dir", "truth_dir", "status"]
TRUTH_HEADER = "contig\tstart\tend\ttype\tsize\tseq\taf\tevent_id\tmethod\tcore\tkind\n"
GRID = ([(a, 30, 0, s) for a in (0.05, 0.1, 0.2, 0.3, 0.5) for s in (1, 2)] + [(1.0, 30, 0, 1)]
        + [(0.3, d, 0, 1) for d in (10, 20, 50)] + [(0.3, 30, 1, 1)])


def stream_key(role: str, isolate: str, seed: int) -> str:
    return f"pair_v1:{role}:{isolate}:{seed}"


def sel(key: str, name: str, fraction: float) -> bool:
    """The seeded nested draw (a read kept at fraction f1 is kept at every f2 > f1)."""
    return keep_read(key, name, fraction)


def fmt(x: float) -> str:
    return f"{x:g}"


def case_rel(code, host, rel, af, depth, bg, seed) -> str:
    return f"pair_{code}_{host}_{rel}/af{fmt(af)}_d{fmt(depth)}_bg{bg}_s{seed}"


def iso_files(iso: str, root: str | None = None) -> tuple[str, str]:
    L = iso_layout.current()
    d = f"{root or L.root}/{iso}"
    return f"{d}/{L.reads_pattern.format(iso=iso)}", f"{d}/{L.asm_pattern.format(iso=iso)}"


def read_fai(fa: str) -> list[tuple[str, int]]:
    fai = fa + ".fai"
    if not os.path.exists(fai):
        subprocess.run(["samtools", "faidx", fa], check=True)
    return [(f[0], int(f[1])) for f in (ln.split("\t") for ln in open(fai))]


ONT_QC_TABLE = "/groups/banfield/projects/multienv/findel/ont_isolates/qc_isolates.tsv"


def ont_chrom_depth(iso: str, table: str = ONT_QC_TABLE) -> float:
    """ont layout: the measured chromosome depth of bench/ont_isolates/qc_table.py; no fallback."""
    if not os.path.exists(table):
        raise SystemExit(f"ont layout: {table} missing (run bench/ont_isolates/qc_table.py)")
    t = pd.read_csv(table, sep="\t", dtype={"isolate": str})
    r = t[t.isolate == iso]
    if not len(r):
        raise SystemExit(f"ont layout: isolate {iso} is not in {table} (reads_qc.done missing when the table was written?)")
    return float(r.iloc[0]["chrom_depth"])


def chrom_depth(iso: str, pair_depth: float | None, cache: Path, root: str | None = None) -> float:
    """Chromosome depth of an isolate: the pair table's value, else qc-fastq yield / total assembly length (cached).
    ont layout: always the measured value of qc_isolates.tsv (pair_depth, an estimate, is ignored)."""
    if iso_layout.current().name == "ont":
        return ont_chrom_depth(iso)
    if pair_depth:
        return float(pair_depth)
    cf = cache / f"depth_{iso}.txt"
    if cf.exists():
        return float(cf.read_text().split()[0])
    fq, fa = iso_files(iso, root)
    bases = sum(len(s) for _, s, _ in fastq_records(fq))
    d = bases / sum(l for _, l in read_fai(fa))
    cache.mkdir(parents=True, exist_ok=True)
    cf.write_text(f"{d:.3f}\t{bases}\n")
    return d


def bg_isolates(code: str, manifest_dir: str = MANIFEST_DIR) -> pd.DataFrame:
    m = pd.read_csv(f"{manifest_dir}/manifest_{'sau' if code == 'sau' else 'kpn'}.tsv", sep="\t", dtype=str, keep_default_na=False)
    return m[m.role == "bg"].sort_values("rank", key=lambda s: s.astype(int))


def pair_row(pairs: pd.DataFrame | None, host: str, rel: str):
    if pairs is None:
        return None
    r = pairs[(pairs.host == host) & (pairs.rel == rel)]
    return r.iloc[0] if len(r) else None


def link_truth(case: Path, truth_dir: Path) -> bool:
    """Link truth.tsv / zones.tsv / truth_events.fa; absent truth: placeholder + marker. Returns True when real."""
    ok = (truth_dir / "truth.tsv").exists()
    for f in ("truth.tsv", "zones.tsv", "truth_events.fa"):
        dst = case / f
        if dst.is_symlink() or dst.exists():
            dst.unlink()
        if (truth_dir / f).exists():
            dst.symlink_to(truth_dir / f)
    for f in ("TRUTH_PLACEHOLDER",):
        (case / f).unlink(missing_ok=True)
    if not ok:
        log(f"WARNING: no truth at {truth_dir}: placeholder truth.tsv (the runner refuses to score it)")
        (case / "truth.tsv").write_text(TRUTH_HEADER)
        (case / "TRUTH_PLACEHOLDER").write_text(f"{truth_dir} had no truth.tsv at build time\n")
    return ok


def build_case(code, host, rel, af, depth, bg, seed, outroot, pairs=None, iso_root=None, pair_root=None,
               manifest_dir=MANIFEST_DIR) -> dict | None:
    pair_root = pair_root or iso_layout.current().out_root
    if bg and iso_layout.current().name == "ont":
        raise SystemExit("ont layout: --bg 1 is not supported (the background reads are PacBio)")
    out = Path(outroot)
    case = out / case_rel(code, host, rel, af, depth, bg, seed)
    truth_dir = Path(pair_root) / "truth" / f"{host}__{rel}"
    pr = pair_row(pairs, host, rel)
    row = dict(species=code, host=host, rel=rel, bin=(pr["bin"] if pr is not None else ""), ani=(pr["ani"] if pr is not None else ""),
               af=fmt(af), depth=fmt(depth), bg=bg, seed=seed, case_dir=str(case), truth_dir=str(truth_dir))
    if (case / "reads.fq").exists():
        log(f"skip {case} (reads.fq exists)")
        row["status"] = "exists"
        return row
    t0 = time.time()
    case.mkdir(parents=True, exist_ok=True)
    cache = out / "_cache"
    hfq, hfa = iso_files(host, iso_root); rfq, _ = iso_files(rel, iso_root)
    hd = chrom_depth(host, pr["host_depth"] if pr is not None else None, cache, iso_root)
    rd = chrom_depth(rel, pr["rel_depth"] if pr is not None else None, cache, iso_root)
    ctgs = read_fai(hfa)
    chrom, chrom_len = max(ctgs, key=lambda x: x[1])
    streams = []   # (role prefix, isolate, fastq, fraction, key)
    if af < 1.0:
        streams.append(("host", host, hfq, min(1.0, (1 - af) * depth / hd)))
    streams.append(("rel", rel, rfq, min(1.0, af * depth / rd)))
    if bg:
        for _, b in bg_isolates(code, manifest_dir).iterrows():
            streams.append(("bg", b.isolate, b.reads, min(1.0, BG_DEPTH / float(b.chrom_depth))))
    tmp = case / "reads.fq.tmp"
    n = {}; bases = {}
    src = open(case / "sources.tsv.tmp", "w"); src.write("read\trole\tisolate\n")
    with open(tmp, "w") as fq:
        for role, iso, path, frac in streams:
            key = stream_key(role, iso, seed)
            k = 0; nb = 0
            for name, s, q in fastq_records(path):
                if sel(key, name, frac):
                    pn = f"{role}_{iso}_{name}" if role == "bg" else f"{role}_{name}"
                    write_fq(fq, pn, s, q); src.write(f"{pn}\t{role}\t{iso}\n"); k += 1; nb += len(s)
            n[(role, iso)] = k; bases[(role, iso)] = nb
    src.close()
    log(f"reads {n}")
    # reference = the host's whole assembly
    subprocess.run(f"cp {hfa} {case}/ref.fa.tmp && mv {case}/ref.fa.tmp {case}/ref.fa && samtools faidx {case}/ref.fa", shell=True, check=True)
    (case / "contigs.txt").write_text("".join(c + "\n" for c, l in ctgs if l >= MIN_CONTIG))
    real = link_truth(case, truth_dir)
    rows = [("code", code), ("host", host), ("rel", rel), ("af", af), ("depth", depth), ("bg", bg), ("seed", seed),
            ("host_chrom", chrom), ("host_chrom_len", chrom_len), ("host_chrom_depth", f"{hd:.2f}"), ("rel_chrom_depth", f"{rd:.2f}"),
            ("bin", row["bin"]), ("ani", row["ani"]), ("truth_dir", truth_dir), ("truth_present", int(real)), ("min_contig", MIN_CONTIG)]
    for (role, iso), frac in zip(n, [s[3] for s in streams]):
        rows += [(f"fraction_{role}_{iso}", f"{frac:.5f}"), (f"reads_{role}_{iso}", n[(role, iso)]),
                 (f"bases_{role}_{iso}", bases[(role, iso)]),
                 (f"realised_chrom_depth_{role}_{iso}", f"{bases[(role, iso)] / chrom_len:.2f}")]
    if iso_layout.current().name == "ont":
        rows.append(("depth_source", "ont_isolates/qc_isolates.tsv (measured chromosome depth)"))
    rows.append(("build_seconds", f"{time.time() - t0:.1f}"))
    (case / "README.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in rows))
    os.replace(case / "sources.tsv.tmp", case / "sources.tsv")
    os.replace(tmp, case / "reads.fq")    # last: reads.fq existing = the case is complete
    row["status"] = "built" if real else "built_no_truth"
    return row


SELF_CAP = 300.0


def self_rel(code, iso) -> str:
    return f"self_{code}_{iso}/all_s1"


def build_self_case(code, iso, outroot, cap_depth=SELF_CAP, seed=1, iso_root=None) -> dict:
    """The isolate's own reads against its own assembly (step 2b): every read, capped at cap_depth x chromosome depth."""
    out = Path(outroot)
    case = out / self_rel(code, iso)
    row = dict(species=code, host=iso, rel="-", bin="self", ani="-", af="0", depth="", bg=0, seed=seed,
               case_dir=str(case), truth_dir="-")
    if (case / "reads.fq").exists():
        log(f"skip {case} (reads.fq exists)")
        row["status"] = "exists"
        d = [ln.split("\t")[1] for ln in (case / "README.tsv").read_text().splitlines() if ln.startswith("depth\t")]
        row["depth"] = d[0] if d else ""
        return row
    t0 = time.time()
    case.mkdir(parents=True, exist_ok=True)
    fq_path, fa = iso_files(iso, iso_root)
    hd = chrom_depth(iso, None, out / "_cache", iso_root)
    ctgs = read_fai(fa)
    chrom, chrom_len = max(ctgs, key=lambda x: x[1])
    frac = min(1.0, cap_depth / hd)
    used = min(hd, cap_depth)
    key = stream_key("host", iso, seed)
    k = nb = 0
    with open(case / "reads.fq.tmp", "w") as fq, open(case / "sources.tsv.tmp", "w") as src:
        src.write("read\trole\tisolate\n")
        for name, s, q in fastq_records(fq_path):
            if frac >= 1.0 or sel(key, name, frac):
                pn = f"host_{name}"
                write_fq(fq, pn, s, q); src.write(f"{pn}\thost\t{iso}\n"); k += 1; nb += len(s)
    log(f"self reads {iso}: {k} (fraction {frac:.4f})")
    subprocess.run(f"cp {fa} {case}/ref.fa.tmp && mv {case}/ref.fa.tmp {case}/ref.fa && samtools faidx {case}/ref.fa", shell=True, check=True)
    (case / "contigs.txt").write_text("".join(c + "\n" for c, l in ctgs if l >= MIN_CONTIG))
    for f in ("truth.tsv", "zones.tsv", "truth_events.fa"):
        (case / f).unlink(missing_ok=True)
    (case / "truth.tsv").write_text(TRUTH_HEADER)
    (case / "TRUTH_PLACEHOLDER").write_text("self case (step 2b): no truth by design, never scored; bench/self_screen.py counts records\n")
    rows = [("code", code), ("host", iso), ("self", 1), ("af", 0), ("depth", f"{used:.2f}"), ("seed", seed), ("host_chrom", chrom),
            ("host_chrom_len", chrom_len), ("host_chrom_depth", f"{hd:.2f}"), ("cap_depth", cap_depth), ("fraction", f"{frac:.5f}"),
            ("reads", k), ("bases", nb), ("realised_chrom_depth", f"{nb / chrom_len:.2f}"), ("min_contig", MIN_CONTIG),
            ("build_seconds", f"{time.time() - t0:.1f}")]
    (case / "README.tsv").write_text("".join(f"{a}\t{b}\n" for a, b in rows))
    os.replace(case / "sources.tsv.tmp", case / "sources.tsv")
    os.replace(case / "reads.fq.tmp", case / "reads.fq")
    row["depth"] = f"{used:.2f}"
    row["status"] = "built_self"
    return row


def append_manifest(outroot, rows) -> None:
    mf = Path(outroot) / "manifest.tsv"
    with open(mf, "a+") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.seek(0)
        have = {ln.split("\t")[9] for ln in fh.read().splitlines()[1:] if ln.count("\t") > 9}
        if fh.tell() == 0:
            fh.write("\t".join(MANIFEST_COLS) + "\n")
        for r in rows:
            if r["case_dir"] not in have:
                fh.write("\t".join(str(r[c]) for c in MANIFEST_COLS) + "\n")
        fcntl.flock(fh, fcntl.LOCK_UN)


def load_pairs(path: str | None = None):
    path = path or f"{iso_layout.current().out_root}/pairs_candidates.tsv"
    return pd.read_csv(path, sep="\t", dtype={"host": str, "rel": str}) if os.path.exists(path) else None


def default_code(species: str) -> str:
    g, s = species.split()[:2]
    return (g[0] + s[:2]).lower()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--host"); ap.add_argument("--rel")
    ap.add_argument("--af", type=float, default=0.3); ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--bg", type=int, choices=[0, 1], default=0)
    ap.add_argument("--code", help="species code (default: from the pair table's species name)")
    ap.add_argument("--grid", help="pair list file (<code>\\t<host>\\t<rel>): build the default grid")
    ap.add_argument("--self", dest="self_isos", nargs="+", metavar="ISO", help="self cases of these isolates (needs --code)")
    ap.add_argument("--self-list", help="self cases: <code>\\t<isolate> per line")
    ap.add_argument("--cap-depth", type=float, default=SELF_CAP, help="self cases: chromosome-depth cap (default 300)")
    ap.add_argument("--outroot", required=True)
    ap.add_argument("--layout", choices=sorted(iso_layout.LAYOUTS), help="isolate layout (default: $FINDDEL_ISO_LAYOUT or hifi)")
    ap.add_argument("--pairs-table", default=None, help="default: <layout out root>/pairs_candidates.tsv")
    a = ap.parse_args()
    if a.layout:
        iso_layout.set_layout(a.layout)
    if a.bg and iso_layout.current().name == "ont":
        ap.error("--bg 1 is not supported in the ont layout (the background reads are PacBio)")
    pairs = load_pairs(a.pairs_table)
    Path(a.outroot).mkdir(parents=True, exist_ok=True)
    if a.self_isos or a.self_list:
        todo = [(a.code, i) for i in (a.self_isos or [])]
        if a.self_isos and not a.code:
            ap.error("--self needs --code")
        if a.self_list:
            for ln in open(a.self_list):
                f = ln.rstrip("\n").split("\t")
                if len(f) >= 2 and not ln.startswith("#"):
                    todo.append((f[0], f[1]))
        log(f"self cases: {len(todo)}")
        for code, iso in todo:
            rw = build_self_case(code, iso, a.outroot, a.cap_depth)
            append_manifest(a.outroot, [rw]); print(rw["case_dir"])
        return
    if a.grid:
        todo = []
        for ln in open(a.grid):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 3 and not ln.startswith("#"):
                todo += [(f[0], f[1], f[2], *g) for g in GRID]
        log(f"grid: {len(todo)} cases")
        print(len(todo))
        rows = []
        for code, h, r, af, d, bg, s in todo:
            rw = build_case(code, h, r, af, d, bg, s, a.outroot, pairs)
            rows.append(rw); append_manifest(a.outroot, [rw])
        return
    if not (a.host and a.rel):
        ap.error("--host and --rel (or --grid)")
    code = a.code
    if not code:
        pr = pair_row(pairs, a.host, a.rel)
        code = default_code(pr["species"]) if pr is not None else "x"
    rw = build_case(code, a.host, a.rel, a.af, a.depth, a.bg, a.seed, a.outroot, pairs)
    append_manifest(a.outroot, [rw])
    print(rw["case_dir"])


if __name__ == "__main__":
    main()
