#!/usr/bin/env python
"""Build the isolate folder of the Nanopore isolate-pair benchmark from PUBLIC complete assemblies (no assembly by us).

Input, per study folder (--study-dir, repeatable; default PRJEB93885):
  <STUDY>/isolates.tsv   assembly (GCA, no version), level, sample (BioSample), species, assembly_name
                         (`<isolate>_long_read_assembly`), ont_runs (ENA runs, `;`), ont_bases (sum); an optional column
                         `isolate` is the isolate name (it wins over assembly_name)
  <STUDY>/ncbi/<GCA>/    `*_genomic.fna` (found by glob, the version suffix is not always .1) and `sequence_report.jsonl`
                         (genbankAccession, length, assignedMoleculeLocationType Chromosome / Plasmid, ...)

Output under --out-root (default /groups/banfield/projects/multienv/findel/ont_isolates):
  iso/<iso>/<iso>.asm.rename.fa (+ .fai)   sequences renamed `<iso>_<k>_C` (circular) or `<iso>_<k>_L` (linear), k = running
                                           number, chromosomes first (by decreasing length), then the rest by decreasing
                                           length (the style of the hifiasm rename files)
  iso/<iso>/contigs.tsv                    new_name, genbank_accession, length, molecule, topology
  isolates_public.tsv                      one row per isolate (study, isolate, species, assembly, level, biosample,
                                           ont_runs, ont_bases, asm_size, n_contigs, chrom, chrom_len, chrom_circular,
                                           est_depth). est_depth = ont_bases / asm_size is an ESTIMATE; the real depth comes
                                           after the reads are mapped.
  species_choice.tsv                       the species table of the `ont` layout (bench/iso_layout.py): sample, contamination,
                                           completeness (from iso/<iso>/checkM2/quality_report.tsv when it exists, else NA),
                                           classification (NA), species, phylum (NA), chrom, chrom_len, chrom_depth (= est_depth),
                                           chosen (True)
  topology_cache.tsv                       accession -> topology answers of NCBI nuccore esummary (a rerun asks only for the
                                           accessions it has not seen)
  prepare_report.txt                       name fallbacks, sequences without a topology answer, counts

Topology: NCBI nuccore esummary (`topology` field: circular / linear), <= 100 accessions per request, 0.5 s between
requests, a generic User-Agent, no e-mail, no API key. A sequence without an answer is `_L` and is listed in the report;
nothing is guessed.

Isolate names: the `isolate` column, else assembly_name without `_long_read_assembly`. A name must be file-name safe
([A-Za-z0-9][A-Za-z0-9_-]*: no dot, because skani's isolate key is the file name up to the first dot) and unique across ALL
studies; otherwise the isolate falls back to its GCA accession (every member of a clash falls back) and is listed.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter

import pandas as pd

ROOT = "/groups/banfield/projects/multienv/findel/ont_isolates"
DEFAULT_STUDY = f"{ROOT}/PRJEB93885"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
SAFE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
UA = "curl/8.5.0"


def fetch_topology(accs: list[str], cache_path: str, log: list[str]) -> dict[str, str]:
    """accession (with version) -> topology string ('' = no answer), cached in cache_path."""
    cache = {}
    if os.path.exists(cache_path):
        for ln in open(cache_path):
            f = ln.rstrip("\n").split("\t")
            if len(f) == 2:
                cache[f[0]] = f[1]
    todo = sorted({a for a in accs if a not in cache})
    for i in range(0, len(todo), 100):
        batch = todo[i:i + 100]
        url = ESUMMARY + "?" + urllib.parse.urlencode({"db": "nuccore", "id": ",".join(batch), "retmode": "json"})
        for attempt in range(5):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=60) as r:
                    js = json.load(r)
                break
            except Exception as e:  # noqa: BLE001
                log.append(f"esummary batch {i // 100} attempt {attempt + 1} failed: {e}")
                time.sleep(2 * (attempt + 1))
        else:
            sys.exit("esummary failed 5 times; nothing guessed, rerun later")
        res = js.get("result", {})
        by_acc = {}
        for uid in res.get("uids", []):
            r = res[uid]
            by_acc[r.get("accessionversion", "")] = str(r.get("topology", "") or "").lower()
        for a in batch:
            cache[a] = by_acc.get(a, "")
        time.sleep(0.5)
    if todo:
        with open(cache_path, "w") as f:
            f.writelines(f"{a}\t{t}\n" for a, t in sorted(cache.items()))
    return {a: cache.get(a, "") for a in accs}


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


def load_studies(study_dirs: list[str]) -> pd.DataFrame:
    parts = []
    for sd in study_dirs:
        t = pd.read_csv(os.path.join(sd, "isolates.tsv"), sep="\t", dtype=str)
        t.insert(0, "study", os.path.basename(os.path.normpath(sd)))
        t["study_dir"] = sd
        parts.append(t)
    t = pd.concat(parts, ignore_index=True)
    if t["assembly"].duplicated().any():
        sys.exit(f"duplicate assemblies across studies: {t['assembly'][t['assembly'].duplicated()].tolist()}")
    return t


def choose_names(t: pd.DataFrame, report: list[str]) -> list[str]:
    """Isolate name per row (see the module docstring); every fallback is listed in the report."""
    want = []
    for r in t.itertuples():
        n = getattr(r, "isolate", None)
        if not isinstance(n, str) or not n.strip():
            n = re.sub(r"_long_read_assembly$", "", str(r.assembly_name))
        want.append(n.strip())
    cnt = Counter(want)
    names = []
    for r, n in zip(t.itertuples(), want):
        if not SAFE.match(n):
            report.append(f"NAME FALLBACK (unsafe name {n!r}): {r.assembly} -> {r.assembly}")
            names.append(r.assembly)
        elif cnt[n] > 1:
            report.append(f"NAME FALLBACK (name {n!r} used {cnt[n]}x): {r.assembly} -> {r.assembly}")
            names.append(r.assembly)
        else:
            names.append(n)
    if len(set(names)) != len(names):
        sys.exit("fallback names are not unique either: " + str([n for n, c in Counter(names).items() if c > 1]))
    return names


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--study-dir", action="append", help=f"study folder (repeatable; default {DEFAULT_STUDY})")
    ap.add_argument("--out-root", default=ROOT)
    ap.add_argument("--no-network", action="store_true", help="use the topology cache only (no esummary request)")
    a = ap.parse_args()
    studies = a.study_dir or [DEFAULT_STUDY]
    report: list[str] = []
    t = load_studies(studies)
    names = choose_names(t, report)
    t["iso"] = names

    # sequences of every assembly
    seqs = {}
    for r in t.itertuples():
        d = os.path.join(r.study_dir, "ncbi", r.assembly)
        fa = sorted(glob.glob(os.path.join(d, "*_genomic.fna")))
        if len(fa) != 1:
            sys.exit(f"{r.assembly}: {len(fa)} *_genomic.fna in {d}")
        rep = [json.loads(x) for x in open(os.path.join(d, "sequence_report.jsonl")) if x.strip()]
        seqs[r.assembly] = (fa[0], rep)
    all_acc = [s["genbankAccession"] for _, rep in seqs.values() for s in rep]
    cache_path = os.path.join(a.out_root, "topology_cache.tsv")
    os.makedirs(a.out_root, exist_ok=True)
    if a.no_network:
        topo = {}
        for ln in open(cache_path):
            k, v = ln.rstrip("\n").split("\t")
            topo[k] = v
    else:
        topo = fetch_topology(all_acc, cache_path, report)

    rows = []
    n_no_topo = 0
    for r in t.itertuples():
        fa, rep = seqs[r.assembly]
        fasta = read_fasta(fa)
        for s in rep:
            if s["genbankAccession"] not in fasta:
                sys.exit(f"{r.assembly}: {s['genbankAccession']} of sequence_report.jsonl not in {fa}")
        if set(fasta) != {s["genbankAccession"] for s in rep}:
            sys.exit(f"{r.assembly}: FASTA and sequence_report.jsonl disagree")
        order = sorted(rep, key=lambda s: (s["assignedMoleculeLocationType"] != "Chromosome", -int(s["length"])))
        d = os.path.join(a.out_root, "iso", r.iso)
        os.makedirs(d, exist_ok=True)
        contigs = []
        with open(os.path.join(d, f"{r.iso}.asm.rename.fa"), "w") as f:
            for k, s in enumerate(order, 1):
                acc = s["genbankAccession"]
                tp = topo.get(acc, "")
                circ = tp == "circular"
                if tp not in ("circular", "linear"):
                    n_no_topo += 1
                    report.append(f"NO TOPOLOGY ANSWER ({tp!r}): {r.iso} {acc} len {s['length']} {s['assignedMoleculeLocationType']} -> _L")
                nm = f"{r.iso}_{k}_{'C' if circ else 'L'}"
                seq = fasta[acc]
                if len(seq) != int(s["length"]):
                    sys.exit(f"{r.iso} {acc}: FASTA length {len(seq)} != report {s['length']}")
                f.write(f">{nm}\n" + "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
                contigs.append((nm, acc, len(seq), s["assignedMoleculeLocationType"], tp if tp else "NA"))
        pd.DataFrame(contigs, columns=["new_name", "genbank_accession", "length", "molecule", "topology"]).to_csv(
            os.path.join(d, "contigs.tsv"), sep="\t", index=False)
        subprocess.run(["samtools", "faidx", os.path.join(d, f"{r.iso}.asm.rename.fa")], check=True)
        chroms = [c for c in contigs if c[3] == "Chromosome"]
        ch = max(chroms, key=lambda c: c[2]) if chroms else None
        size = sum(c[2] for c in contigs)
        rows.append(dict(study=r.study, isolate=r.iso, species=r.species, assembly=r.assembly, level=r.level, biosample=r.sample,
                         ont_runs=r.ont_runs, ont_bases=int(r.ont_bases), asm_size=size, n_contigs=len(contigs),
                         chrom=ch[0] if ch else "NA", chrom_len=ch[2] if ch else "NA",
                         chrom_circular=bool(ch and ch[0].endswith("_C")),
                         est_depth=round(int(r.ont_bases) / size, 2)))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(a.out_root, "isolates_public.tsv"), sep="\t", index=False)

    # species table of the ont layout
    def qc(iso, col):
        p = os.path.join(a.out_root, "iso", iso, "checkM2", "quality_report.tsv")
        try:
            return float(pd.read_csv(p, sep="\t")[col].iloc[0])
        except Exception:  # noqa: BLE001
            return float("nan")
    sp = pd.DataFrame(dict(sample=out["isolate"], contamination=[qc(i, "Contamination") for i in out["isolate"]],
                           completeness=[qc(i, "Completeness") for i in out["isolate"]], classification="NA",
                           species=out["species"], phylum="NA", chrom=out["chrom"], chrom_len=out["chrom_len"],
                           chrom_depth=out["est_depth"], chosen=True))
    sp.to_csv(os.path.join(a.out_root, "species_choice.tsv"), sep="\t", index=False, na_rep="NA")

    lines = [f"studies: {', '.join(studies)}", f"isolates: {len(out)}", f"sequences: {sum(out['n_contigs'])}",
             f"sequences without a topology answer (written _L): {n_no_topo}",
             f"circular chromosomes: {int(out['chrom_circular'].sum())} of {len(out)}",
             f"species: {out['species'].value_counts().to_dict()}", ""] + report
    open(os.path.join(a.out_root, "prepare_report.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[:7]), f"\n({len(report)} report lines in prepare_report.txt)")


if __name__ == "__main__":
    main()
