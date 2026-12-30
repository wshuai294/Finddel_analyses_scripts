#!/usr/bin/env python
"""Supplementary table of the public HiFi metagenomes of a release, with the publication of each data set.

One row per public sample that has at least one genome in the release (the samples of the 2026-11-11 public
round, source `public` of datasets.tsv, plus the samples of the lab's batch data set that carry a BioProject and
are metagenomes: mouse gut, sugarcane). Pure-culture isolates are not metagenomes and are left out.

Inputs
  --datasets   <data>/public/datasets.tsv (bench/dataset_table.py)
  --release    a release folder (genomes.tsv)
  --citations  docs/public_data_citations.tsv: bioproject, doi (empty = no publication found), evidence (how the
               paper was tied to the accession), submitter_or_note. Kept by hand.
Outputs (prefix --out)
  <out>.tsv              the table
  <out>_references.tsv   doi, key (first author + year), formatted reference; metadata from Crossref
                         (https://api.crossref.org/works/<doi>), cached in <out>_crossref.json
  <out>_summary.txt      the counts the Methods paragraph quotes

Usage: python bench/supp_public_datasets.py --out docs/supp_public_datasets
"""
import argparse
import csv
import json
import os
import re
import urllib.request
from collections import Counter, defaultdict

DATA = "/groups/banfield/projects/multienv/findel"


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def crossref(doi, cache):
    if doi not in cache:
        req = urllib.request.Request("https://api.crossref.org/works/" + doi,
                                     headers={"User-Agent": "citation-check/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            cache[doi] = json.load(r)["message"]
    return cache[doi]


def initials(given):
    return "".join(p[0] + "." for p in re.split(r"[\s\-]+", given.replace(".", " ").strip()) if p)


def format_reference(m):
    authors = [f"{a.get('family', a.get('name', ''))} {initials(a.get('given', ''))}".strip()
               for a in m.get("author", [])]
    who = ", ".join(authors) if len(authors) <= 6 else f"{authors[0]} et al."
    title = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", m["title"][0])).strip().rstrip(".")
    journal = (m.get("container-title") or [""])[0] or (m.get("institution") or [{}])[0].get("name", "")
    year = m["issued"]["date-parts"][0][0]
    place = m.get("volume") or ""
    locator = m.get("page") or m.get("article-number") or ""
    if place and locator:
        place = f"{place}, {locator}"
    elif locator:
        place = locator
    tail = f" {place}" if place else ""
    kind = " (preprint)" if m.get("type") == "posted-content" else ""
    return (f"{m['author'][0].get('family', '')} {year}",
            f"{who} {title}. {journal}{tail} ({year}){kind}. https://doi.org/{m['DOI']}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", default=f"{DATA}/public/datasets.tsv")
    ap.add_argument("--release", default=f"{DATA}/release/complete_indels_2026-11-24")
    ap.add_argument("--citations", default="docs/public_data_citations.tsv")
    ap.add_argument("--out", default="docs/supp_public_datasets")
    args = ap.parse_args()

    genomes = Counter()                      # prokaryote genomes per sample (the phage category is not counted)
    habitat = {}
    for g in read_tsv(os.path.join(args.release, "genomes.tsv")):
        if g["dataset"] in ("phage", "isolate"):
            continue
        genomes[g["sample"]] += 1
        habitat[g["sample"]] = g["habitat"]

    cite = {r["bioproject"]: {k: (v or "") for k, v in r.items()} for r in read_tsv(args.citations)}
    cache_path = args.out + "_crossref.json"
    cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
    refs = {}
    for r in cite.values():
        if r["doi"]:
            refs[r["doi"]] = format_reference(crossref(r["doi"], cache))
    json.dump(cache, open(cache_path, "w"))
    twice = [k for k, n in Counter(k for k, _ in refs.values()).items() if n > 1]
    for key in twice:                        # two papers of one first author and year: 2026a, 2026b by DOI
        for letter, doi in zip("abcdefgh", sorted(d for d, (k, _) in refs.items() if k == key)):
            refs[doi] = (key + letter, refs[doi][1])

    rows, missing = [], set()
    for d in read_tsv(args.datasets):
        s = d["sample"]
        if s not in genomes or not d["bioproject"]:
            continue
        if d["source"] != "public" and d["environment"] == "isolate":
            continue
        c = cite.get(d["bioproject"])
        if c is None:
            missing.add(d["bioproject"])
            c = dict(doi="", evidence="NOT IN THE CITATION TABLE", submitter_or_note="")
        kept = re.search(r"([\d.]+) Gb kept", d["host_removed"] or "")
        hosts = re.sub(r"\s*\(.*", "", d["host_removed"] or "")
        rows.append(dict(
            environment=habitat[s], sample=s, bioproject=d["bioproject"],
            runs=d["runs"].replace(" ", ""), instrument=d["instrument"],
            raw_gb=d["Gb"], gb_after_host_removal=kept.group(1) if kept else "",
            host_references=hosts, circular_genomes_in_release=genomes[s],
            publication=refs[c["doi"]][0] if c["doi"] else "none found",
            doi=c["doi"], publication_evidence=c["evidence"], submitter=c["submitter_or_note"]))
    rows.sort(key=lambda r: (r["environment"], r["bioproject"], r["sample"]))
    with open(args.out + ".tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    used = sorted({r["doi"] for r in rows if r["doi"]}, key=lambda x: refs[x][0].lower())
    with open(args.out + "_references.tsv", "w") as fh:
        fh.write("doi\tkey\treference\n")
        for doi in used:
            fh.write(f"{doi}\t{refs[doi][0]}\t{refs[doi][1]}\n")

    by_bp = defaultdict(list)
    for r in rows:
        by_bp[r["bioproject"]].append(r)
    with_pub = [b for b, v in by_bp.items() if v[0]["doi"]]
    jgi = [b for b, v in by_bp.items() if "Joint Genome Institute" in v[0]["submitter"]]
    lines = [
        f"samples {len(rows)}, BioProjects {len(by_bp)}, environments {len({r['environment'] for r in rows})}",
        f"raw Gb {sum(float(r['raw_gb']) for r in rows):.0f}, circular genomes {sum(r['circular_genomes_in_release'] for r in rows)}",
        "instruments " + ", ".join(f"{k} {v}" for k, v in Counter(r["instrument"] for r in rows).most_common()),
        f"BioProjects with a publication {len(with_pub)} ({sum(len(by_bp[b]) for b in with_pub)} samples, {len(used)} references)",
        f"BioProjects without a publication {len(by_bp) - len(with_pub)} ({sum(len(v) for b, v in by_bp.items() if b not in with_pub)} samples)",
        f"of them JGI {len(jgi)} BioProjects ({sum(len(by_bp[b]) for b in jgi)} samples)",
        "BioProjects not in the citation table: " + (", ".join(sorted(missing)) or "none"),
        "", "per environment (samples, genomes):"]
    env = defaultdict(lambda: [0, 0])
    for r in rows:
        env[r["environment"]][0] += 1
        env[r["environment"]][1] += r["circular_genomes_in_release"]
    lines += [f"  {e}: {n}, {g}" for e, (n, g) in sorted(env.items())]
    with open(args.out + "_summary.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
