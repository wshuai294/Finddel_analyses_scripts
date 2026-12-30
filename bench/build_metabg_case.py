#!/usr/bin/env python
"""Cases of the metagenome-background pair benchmark (iso_pair_metabg_v1).

Why: the isolate-pair benchmark (iso_pair_v1) mixes HiFi reads of two pure isolates of one species (HOST = the reference,
RELATIVE). Here the SAME pair reads (source case af0.5_d30_bg0_s1) are run twice: alone (arm `ctrl`) and with the reads of
a real metagenome added as background (arm = the metagenome's sample name; read names `bg_<sample>_<read>`). The truth is
unchanged (host vs relative), so the cost of a real background on recall / precision is read off paired cases.
Background reads of a species that the pair belongs to would add true events that are not in the truth; `screen` checks
that the metagenome holds no read of the pair's species (species absence gate).

Data root ROOT = /groups/banfield/projects/multienv/findel/sim/iso_pair_metabg_v1.

Usage:
  build_metabg_case.py select --clean pairs_grid_clean.tsv --quota eco=3,kpn=4,sau=2,cje=1 --out pairs_metabg.tsv
  build_metabg_case.py bg --sample NAME --reads reads.fastq[.gz] --out ROOT/bg/NAME.fq [--fraction 1.0] [--seed 1] [--force]
  build_metabg_case.py screen --sample NAME --bg ROOT/bg/NAME.fq --genome LABEL=host.fa [LABEL2=rel.fa ...] --out DIR --threads 12
  build_metabg_case.py cases --pairs pairs_metabg.tsv --src-root iso_pair_v1/cases --root ROOT --arm ctrl|SAMPLE
                             [--bg-fq ROOT/bg/SAMPLE.fq] [--af 0.5 --depth 30 --seed 1]
  build_metabg_case.py link-ctrl --pairs pairs_metabg.tsv --old-tree iso_pair_v1/cases_main_c8a0d24 --root ROOT --name ctrl_c8a0d24
                             (a control tree of links to the finished cases of an older tree: nothing is run)

select: per species code the quota's top pairs of the clean table, n_core descending, ties n_ge10k_core descending, then
host, rel ascending.
bg: stream the metagenome reads, keep a read when keep_read("metabg_v1:bg:<sample>:<seed>", name, fraction) (fraction >= 1
keeps all), write them renamed; <out>.stats.tsv holds the counts.
screen: every genome separately (one index each: same-species genomes would steal each other's primaries):
minimap2 -c -x map-hifi --secondary=no; primary alignments with >= 1000 aligned query bases. Tables (1-based closed):
hits.tsv, screen_reads.tsv, screen_breadth.tsv, gate.tsv (species_absent = chromosome breadth of full alignments at
identity >= 0.95 below GATE_BREADTH).
cases: <ROOT>/cases_<arm>/pair_<code>_<host>_<rel>/af.._d.._bg<0|1>_s../ with absolute symlinks to the source case's real
files; arm ctrl links reads.fq, a background arm gets reads.parts (the pair reads.fq and the bg fq, one path per line; the
SLURM wrapper scripts/run_metabg_grid_slurm.sh concatenates them at task start and removes them afterwards).
manifest.tsv in build_pair_case.MANIFEST_COLS.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_strain_case import fastq_records, keep_read, log  # noqa: E402
import build_pair_case as bpc  # noqa: E402

# fixed before the runs (plan 2026-12-18)
GATE_BREADTH = 0.02
MIN_ALN = 1000
LINK_FILES = ("ref.fa", "ref.fa.fai", "contigs.txt", "sources.tsv", "truth.tsv", "truth_events.fa", "zones.tsv")
CLEAN_COLS = ["code", "host", "rel", "bin", "ani", "n_core", "n_ge10k_core", "n_ge50k_core", "collinearity",
              "host_clean", "rel_clean"]


# ------------------------------------------------------------------------------------------------------------- select
def parse_quota(s: str) -> dict:
    q = {}
    for part in s.split(","):
        k, v = part.split("=")
        q[k.strip()] = int(v)
    return q


def select_pairs(clean: pd.DataFrame, quota: dict) -> pd.DataFrame:
    out = []
    for code, n in quota.items():
        t = clean[clean.code == code].copy()
        t["_c"] = pd.to_numeric(t.n_core)
        t["_g"] = pd.to_numeric(t.n_ge10k_core)
        t = t.sort_values(["_c", "_g", "host", "rel"], ascending=[False, False, True, True]).head(n)
        out.append(t.drop(columns=["_c", "_g"]))
    return pd.concat(out) if out else clean.iloc[0:0]


def cmd_select(a) -> None:
    clean = pd.read_csv(a.clean, sep="\t", dtype=str, keep_default_na=False)
    sel = select_pairs(clean, parse_quota(a.quota))
    sel.to_csv(a.out, sep="\t", index=False)
    log(f"select: {len(sel)} pairs -> {a.out}")


# ----------------------------------------------------------------------------------------------------------------- bg
def bg_stream(sample: str, reads: str, out: str, fraction: float, seed: int) -> dict:
    key = f"metabg_v1:bg:{sample}:{seed}"
    tmp = out + ".tmp"
    n = b = sn = sb = 0
    with open(tmp, "w") as fh:
        for name, seq, qual in fastq_records(reads):
            sn += 1; sb += len(seq)
            if fraction >= 1 or keep_read(key, name, fraction):
                fh.write(f"@bg_{sample}_{name}\n{seq}\n+\n{qual}\n")
                n += 1; b += len(seq)
    os.replace(tmp, out)
    st = {"sample": sample, "source": reads, "fraction": fraction, "seed": seed, "reads": n, "bases": b,
          "source_reads": sn, "source_bases": sb}
    with open(out + ".stats.tsv", "w") as fh:
        for k, v in st.items():
            fh.write(f"{k}\t{v}\n")
    return st


def cmd_bg(a) -> None:
    if os.path.exists(a.out) and not a.force:
        raise SystemExit(f"{a.out} exists (use --force)")
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    st = bg_stream(a.sample, a.reads, a.out, a.fraction, a.seed)
    log(f"bg {a.sample}: {st['reads']} / {st['source_reads']} reads, {st['bases']} bases -> {a.out}")


# ------------------------------------------------------------------------------------------------------------- screen
def id_class(identity: float) -> str:
    if identity >= 0.98:
        return "ge98"
    if identity >= 0.95:
        return "95-98"
    if identity >= 0.90:
        return "90-95"
    return "lt90"


def parse_paf_line(line: str):
    """A kept primary alignment as a dict (1-based closed coordinates), or None (non-primary / short / no de tag)."""
    f = line.rstrip("\n").split("\t")
    if len(f) < 12:
        return None
    tags = {t[:2]: t[5:] for t in f[12:] if len(t) > 5}
    if tags.get("tp") != "P" or "de" not in tags:
        return None
    qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
    if qe - qs < MIN_ALN:
        return None
    ident = 1.0 - float(tags["de"])
    return {"read": f[0], "read_len": qlen, "qstart": qs + 1, "qend": qe, "contig": f[5], "tstart": int(f[7]) + 1,
            "tend": int(f[8]), "identity": ident, "id_class": id_class(ident),
            "full": 1 if (qe - qs) / qlen >= 0.8 else 0}


def interval_union_bp(intervals) -> int:
    """Total length of the union of 1-based closed intervals."""
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                tot += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s + 1
    return tot


def gate_species_absent(breadth_frac: float) -> int:
    return 1 if breadth_frac < GATE_BREADTH else 0


def read_contig_lens(fa: str) -> list:
    fai = fa + ".fai"
    if not os.path.exists(fai):
        subprocess.run(["samtools", "faidx", fa], check=True)
    return [(f[0], int(f[1])) for f in (ln.split("\t") for ln in open(fai))]


def label_of(contig: str) -> str:
    return contig.rsplit("_", 2)[0]


def tables_for_genome(sample: str, isolate: str, hits: list, contigs: list) -> tuple:
    """(screen_reads rows, breadth rows, gate row) of one genome from its kept alignments."""
    reads = {}
    for h in hits:
        k = (h["id_class"], "full" if h["full"] else "part")
        r = reads.setdefault(k, [0, 0])
        r[0] += 1; r[1] += h["qend"] - h["qstart"] + 1
    rrows = [[sample, isolate, k[0], k[1], v[0], v[1]] for k, v in sorted(reads.items())]
    chrom = max(contigs, key=lambda c: c[1])[0]
    brows, gate = [], None
    for c, L in contigs:
        hc = [h for h in hits if h["contig"] == c]
        b95 = interval_union_bp([(h["tstart"], h["tend"]) for h in hc if h["full"] and h["identity"] >= 0.95])
        b98 = interval_union_bp([(h["tstart"], h["tend"]) for h in hc if h["identity"] >= 0.98])
        a98 = sum(h["qend"] - h["qstart"] + 1 for h in hc if h["identity"] >= 0.98)
        brows.append([sample, isolate, c, L, int(c == chrom), b95, b95 / L, b98, b98 / L, a98])
        if c == chrom:
            gate = [sample, isolate, c, L, b95 / L, gate_species_absent(b95 / L)]
    return rrows, brows, gate


def minimap_hits(genome: str, bg: str, threads: int):
    cmd = ["minimap2", "-t", str(threads), "-c", "-x", "map-hifi", "--secondary=no", genome, bg]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        h = parse_paf_line(line)
        if h:
            yield h
    if p.wait() != 0:
        raise SystemExit(f"minimap2 failed for {genome}")


def cmd_screen(a) -> None:
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    hit_cols = ["sample", "isolate", "read", "read_len", "qstart", "qend", "contig", "tstart", "tend", "identity",
                "id_class", "full"]
    rr, bb, gg = [], [], []
    with open(out / "hits.tsv", "w") as hf:
        hf.write("\t".join(hit_cols) + "\n")
        for g in a.genome:
            lab, path = g.split("=", 1) if "=" in g else (None, g)
            contigs = read_contig_lens(path)
            iso = lab or label_of(max(contigs, key=lambda c: c[1])[0])
            hits = []
            for h in minimap_hits(path, a.bg, a.threads):
                hits.append(h)
                hf.write("\t".join(str(x) for x in [a.sample, iso, h["read"], h["read_len"], h["qstart"], h["qend"],
                         h["contig"], h["tstart"], h["tend"], f"{h['identity']:.4f}", h["id_class"], h["full"]]) + "\n")
            r, b, g_ = tables_for_genome(a.sample, iso, hits, contigs)
            rr += r; bb += b; gg.append(g_)
            log(f"screen {a.sample} vs {iso}: {len(hits)} alignments, chromosome breadth {g_[4]:.4f}")
    cols = {
        "screen_reads.tsv": (["sample", "isolate", "id_class", "full_or_part", "reads", "aligned_bp"], rr),
        "screen_breadth.tsv": (["sample", "isolate", "contig", "contig_len", "is_chromosome", "breadth_bp_full95",
                                "breadth_frac_full95", "breadth_bp_ge98", "breadth_frac_ge98", "aligned_bp_ge98"], bb),
        "gate.tsv": (["sample", "isolate", "chrom", "chrom_len", "breadth_frac_full95", "species_absent"], gg)}
    for fn, (c, rows) in cols.items():
        pd.DataFrame(rows, columns=c).to_csv(out / fn, sep="\t", index=False)


# -------------------------------------------------------------------------------------------------------------- cases
def read_readme(path: Path) -> list:
    return [tuple(ln.rstrip("\n").split("\t", 1)) for ln in open(path) if "\t" in ln]


def read_stats(path: str) -> dict:
    return dict(ln.rstrip("\n").split("\t", 1) for ln in open(path) if "\t" in ln)


def build_case(row, src_root: Path, root: Path, arm: str, bg_fq: str | None, af, depth, seed) -> tuple:
    rel_dir = bpc.case_rel(row.code, row.host, row.rel, af, depth, 0 if arm == "ctrl" else 1, seed)
    src = src_root / bpc.case_rel(row.code, row.host, row.rel, af, depth, 0, seed)
    if not (src / "reads.fq").exists():
        raise SystemExit(f"source case has no reads.fq: {src}")
    case = root / f"cases_{arm}" / rel_dir
    src_readme = dict(read_readme(src / "README.tsv"))
    status = "built"
    if (case / "README.tsv").exists():
        status = "exists"
    else:
        case.mkdir(parents=True, exist_ok=True)
        for f in LINK_FILES:
            s = src / f
            if not (s.exists() or s.is_symlink()):
                continue
            dst = case / f
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            dst.symlink_to(os.path.realpath(s))
        reads = os.path.realpath(src / "reads.fq")
        if arm == "ctrl":
            dst = case / "reads.fq"
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            dst.symlink_to(reads)
        else:
            (case / "reads.parts").write_text(f"{reads}\n{os.path.abspath(bg_fq)}\n")
        rows = [(k, v) for k, v in read_readme(src / "README.tsv") if k != "bg"]
        rows.insert(6, ("bg", "0" if arm == "ctrl" else "1"))
        rows += [("metabg_arm", arm), ("src_case", str(src))]
        if arm != "ctrl":
            st = read_stats(bg_fq + ".stats.tsv")
            rows += [("bg_sample", arm), ("bg_fq", os.path.abspath(bg_fq)), ("bg_reads", st["reads"]),
                     ("bg_bases", st["bases"])]
        (case / "README.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in rows))
    return [row.code, row.host, row.rel, row.bin, row.ani, bpc.fmt(af), bpc.fmt(depth), 0 if arm == "ctrl" else 1, seed, str(case),
            src_readme.get("truth_dir", ""), status]


def cmd_cases(a) -> None:
    if a.arm != "ctrl" and not a.bg_fq:
        raise SystemExit("a background arm needs --bg-fq")
    if a.arm != "ctrl" and not os.path.exists(a.bg_fq + ".stats.tsv"):
        raise SystemExit(f"{a.bg_fq}.stats.tsv missing (run `bg` first)")
    pairs = pd.read_csv(a.pairs, sep="\t", dtype=str, keep_default_na=False)
    root = Path(a.root)
    mrows = [build_case(r, Path(a.src_root), root, a.arm, a.bg_fq, a.af, a.depth, a.seed)
             for r in pairs.itertuples()]
    (root / f"cases_{a.arm}").mkdir(parents=True, exist_ok=True)
    pd.DataFrame(mrows, columns=bpc.MANIFEST_COLS).to_csv(root / f"cases_{a.arm}" / "manifest.tsv", sep="\t", index=False)
    log(f"cases {a.arm}: {len(mrows)} rows ({sum(m[-1] == 'built' for m in mrows)} built)")


def cmd_link_ctrl(a) -> None:
    """A control tree that RUNS nothing: every case dir is a link to the finished case of an older tree (the figure's
    cases, e.g. iso_pair_v1/cases_main_c8a0d24), so the control is the published result itself and the background
    arms are run with that tree's commit."""
    pairs = pd.read_csv(a.pairs, sep="\t", dtype=str, keep_default_na=False)
    tree = Path(a.root) / f"cases_{a.name}"
    mrows = []
    for r in pairs.itertuples():
        rel_dir = bpc.case_rel(r.code, r.host, r.rel, a.af, a.depth, 0, a.seed)
        old = Path(a.old_tree) / rel_dir
        st = (old / "STATUS").read_text() if (old / "STATUS").exists() else ""
        if not st.startswith("DONE"):
            raise SystemExit(f"old case is not DONE: {old}")
        dst = tree / rel_dir
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.is_symlink():
            dst.unlink()
        elif dst.exists():
            raise SystemExit(f"{dst} exists and is not a link")
        dst.symlink_to(os.path.realpath(old), target_is_directory=True)
        truth_dir = dict(read_readme(old / "README.tsv")).get("truth_dir", "")
        mrows.append([r.code, r.host, r.rel, r.bin, r.ani, bpc.fmt(a.af), bpc.fmt(a.depth), 0, a.seed, str(dst), truth_dir, "linked"])
    pd.DataFrame(mrows, columns=bpc.MANIFEST_COLS).to_csv(tree / "manifest.tsv", sep="\t", index=False)
    log(f"link-ctrl {a.name}: {len(mrows)} cases linked to {a.old_tree}")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    s = sp.add_parser("select"); s.add_argument("--clean", required=True); s.add_argument("--quota", required=True)
    s.add_argument("--out", required=True); s.set_defaults(f=cmd_select)
    s = sp.add_parser("bg"); s.add_argument("--sample", required=True); s.add_argument("--reads", required=True)
    s.add_argument("--out", required=True); s.add_argument("--fraction", type=float, default=1.0)
    s.add_argument("--seed", type=int, default=1); s.add_argument("--force", action="store_true"); s.set_defaults(f=cmd_bg)
    s = sp.add_parser("screen"); s.add_argument("--sample", required=True); s.add_argument("--bg", required=True)
    s.add_argument("--genome", nargs="+", required=True); s.add_argument("--out", required=True)
    s.add_argument("--threads", type=int, default=4); s.set_defaults(f=cmd_screen)
    s = sp.add_parser("cases"); s.add_argument("--pairs", required=True); s.add_argument("--src-root", required=True)
    s.add_argument("--root", required=True); s.add_argument("--arm", required=True); s.add_argument("--bg-fq")
    s.add_argument("--af", type=float, default=0.5); s.add_argument("--depth", type=float, default=30)
    s.add_argument("--seed", type=int, default=1); s.set_defaults(f=cmd_cases)
    s = sp.add_parser("link-ctrl"); s.add_argument("--pairs", required=True); s.add_argument("--old-tree", required=True)
    s.add_argument("--root", required=True); s.add_argument("--name", required=True)
    s.add_argument("--af", type=float, default=0.5); s.add_argument("--depth", type=float, default=30)
    s.add_argument("--seed", type=int, default=1); s.set_defaults(f=cmd_link_ctrl)
    a = ap.parse_args(argv)
    a.f(a)


if __name__ == "__main__":
    main()
