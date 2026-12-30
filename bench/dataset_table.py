#!/usr/bin/env python
"""The dataset table: every HiFi metagenome / isolate sample of the Finddel batch dataset (ours) and every public
sample of the 2026-11-11 round (bench/public_hifi/), one row per sample, same columns (shuai 2026-11-11: "one table
with all the data: size, environment, run, protocol, ours included").

Sources
  own    batch/*/manifest.tsv (sample, category, genomes, reads file), run2/sample_count_summary.csv (environment),
         MODIFI prefix tables (raw BAM -> @RG header: instrument, kits, barcoding), own_reads_stats.tsv (seqkit, made
         by scripts/run_dataset_stats_slurm.sh), ENA for the samples that are public runs (isolates, mouse, sugarcane)
  public bench/public_hifi/{samples,backups,rejected}.tsv, the ENA portal API (cached), and the sample folders under
         <data>/public/<environment>/<sample>/ (stage .done files, dehost.tsv, the assembly .fai)
Writes <data>/public/datasets.tsv (all columns) and docs/DATASETS.md (a readable subset); prints the Markdown.
Usage: python bench/dataset_table.py
Env DATASET_TABLE_OUT=<dir>: write datasets.tsv and DATASETS.md there instead (a trial run).
shuai 2026-11-20: the asthma cohort (release_complete_indels.EXCLUDED_SAMPLE_PREFIXES) is excluded from every analysis;
its rows stay as a record of what exists, with status "excluded (shuai 2026-11-20)" instead of "in dataset".
"""
import csv, glob, gzip, json, os, re, subprocess, sys, urllib.request, urllib.parse
from collections import defaultdict, OrderedDict

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from release_complete_indels import excluded_sample   # noqa: E402
EXCLUDED_STATUS = "excluded (shuai 2026-11-20)"
DATA = "/groups/banfield/projects/multienv/findel"
PUB = f"{DATA}/public"
RUN2 = "/home/shuaiw/borg/paper/run2"
MODIFI = "/home/shuaiw/MODIFI/assembly_pipe"
CACHE = f"{PUB}/ena_cache.json"
COLS = ["source", "status", "environment", "sample", "runs", "bioproject", "instrument", "protocol", "reads", "Gb",
        "mean_len", "N50", "host_removed", "assembler", "contigs", "circular", "genomes_in_batch", "reference", "path"]


def tsv(path):
    with open(path) as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip() and not l.startswith("#")]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def ena(runs, cache):
    """ENA read_run metadata of the given run accessions (cached in CACHE)."""
    need = [r for r in runs if r not in cache]
    fields = "run_accession,study_accession,instrument_model,library_selection,library_name,base_count,read_count,first_public,study_title,sample_title"
    for i in range(0, len(need), 40):
        q = ",".join(need[i:i + 40])
        url = ("https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&includeAccessions=" + q +
               "&fields=" + fields + "&format=tsv&limit=0")
        try:
            txt = urllib.request.urlopen(url, timeout=120).read().decode()
        except Exception as e:                      # the table is still written, with empty ENA fields
            print("ENA lookup failed:", e, file=sys.stderr); continue
        lines = [l.split("\t") for l in txt.strip().split("\n")]
        for r in lines[1:]:
            cache[r[0]] = dict(zip(lines[0], r))
    if need:
        json.dump(cache, open(CACHE, "w"), indent=0)
    return cache


def rg_header(bam):
    """instrument and protocol words from the first @RG line of a PacBio BAM."""
    try:
        out = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True, timeout=120).stdout
    except Exception:
        return "", ""
    rg = next((l for l in out.split("\n") if l.startswith("@RG")), "")
    if not rg:
        return "", ""
    ds = dict(kv.split("=", 1) for kv in re.search(r"DS:([^\t]*)", rg).group(1).split(";") if "=" in kv) if "DS:" in rg else {}
    movie = (re.search(r"PU:(\S+)", rg) or re.search(r"(m\d{5}e?_\d{6}_\d{6}(?:_s\d)?)", rg) or [None, ""])[1]
    inst = instrument_of(movie) or instrument_of(ds.get("RUNID", "").replace("r", "m", 1))
    words = [f"movie {movie}" if movie else "", f"binding kit {ds['BINDINGKIT']}" if "BINDINGKIT" in ds else "",
             f"sequencing kit {ds['SEQUENCINGKIT']}" if "SEQUENCINGKIT" in ds else "",
             f"SMRT Cell kit {ds['SMRTCELLKIT']}" if "SMRTCELLKIT" in ds else "",
             f"multiplexed ({ds['BarcodeCount']}-barcode set)" if "BarcodeCount" in ds else ""]
    return inst, "; ".join(w for w in words if w)


def instrument_of(movie):
    m = re.match(r"m(\d{2})\d{3}(e?)", movie or "")
    if not m:
        return ""
    return {"84": "Revio", "64": "Sequel IIe" if m.group(2) else "Sequel II", "54": "Sequel"}.get(m.group(1), "")


def first_read_movie(fq):
    try:
        with gzip.open(fq, "rt") as fh:
            return fh.readline()[1:].split("/")[0].split()[0]
    except Exception:
        return ""


def own_rows(cache):
    env = {r["sample"]: r["environment"] for r in csv.DictReader(open(f"{RUN2}/sample_count_summary.csv"))}
    raw = {}
    for t in ("prefix_table.tab", "prefix_table_soil.tab"):
        for l in open(f"{MODIFI}/{t}"):
            f = l.split()
            if len(f) >= 3:
                raw.setdefault(f[1], f[2])
    stats = {}
    sp = f"{PUB}/own_reads_stats.tsv"
    if os.path.exists(sp):
        for r in csv.DictReader(open(sp), delimiter="\t"):
            stats[r["file"]] = r
    public = {r["sample"] for r in tsv(f"{REPO}/bench/public_hifi/samples.tsv")}   # public samples run in batch/ too
    samples = OrderedDict()
    for m in sorted(glob.glob(f"{DATA}/batch/*/manifest.tsv")):
        cat = os.path.basename(os.path.dirname(m))
        for r in csv.DictReader(open(m), delimiter="\t"):
            if r["sample"] in public:
                continue
            s = samples.setdefault(r["sample"], {"cats": defaultdict(int), "reads": set()})
            s["cats"][cat] += 1
            s["reads"].add(os.path.realpath(r["reads_fq"]))
    catenv = {"mine": "mine (CoronaMine)", "rice": "rice (RES)", "isolate": "isolate", "CPR": "soil", "DPANN": "soil"}
    pub = [s for s in samples if re.match(r"^[SED]RR\d+", s)]
    ena([re.match(r"^([SED]RR\d+)", s).group(1) for s in pub], cache)
    rows = []
    for s, d in samples.items():
        e = env.get(s) or ("mine (CoronaMine)" if s.startswith("susan") else next((catenv[c] for c in d["cats"] if c in catenv), ""))
        reads = sorted(d["reads"])
        st = next((stats[f] for f in reads if f in stats), None)
        inst, prot = rg_header(raw[s]) if s in raw and os.path.exists(raw[s]) else ("", "")
        acc = re.match(r"^([SED]RR\d+)", s)
        runs, proj, ref = (os.path.basename(raw[s]) if s in raw else ""), "", ""
        if acc and acc.group(1) in cache:
            c = cache[acc.group(1)]
            runs, proj, ref = acc.group(1), c["study_accession"], c["study_title"]
            inst = inst or c["instrument_model"]
        if not inst:
            inst = instrument_of(first_read_movie(reads[0]))
            prot = prot or (f"movie {first_read_movie(reads[0])}" if inst else "")
        fa = f"{RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa.fai"
        asm = "hifiasm-meta" if os.path.exists(fa) else ("metaMDBG (ggkbase)" if re.match(r"soil_\d{2,3}$", s) else "hifiasm (isolate)" if "isolate" in d["cats"] else "hifiasm-meta")
        nctg = ncirc = ""
        if os.path.exists(fa):
            names = [l.split("\t")[0] for l in open(fa)]
            nctg, ncirc = len(names), sum(n.endswith("_C") for n in names)
        hr = "human, mouse, cow, chicken, sugarcane (MODIFI all_hosts.fa)" if any(".HR." in f for f in reads) else "none"
        rows.append(dict(source="own", status=EXCLUDED_STATUS if excluded_sample(s) else "in dataset", environment=e, sample=s, runs=runs, bioproject=proj,
                         instrument=inst, protocol=prot,
                         reads=st["num_seqs"] if st else "", Gb=f"{int(st['sum_len']) / 1e9:.1f}" if st else "",
                         mean_len=f"{float(st['avg_len']):.0f}" if st else "", N50=st["N50"] if st else "",
                         host_removed=hr, assembler=asm, contigs=nctg, circular=ncirc,
                         genomes_in_batch=", ".join(f"{c} {n}" for c, n in sorted(d["cats"].items())),
                         reference=ref, path=reads[0]))
    return rows


def public_rows(cache):
    S, B, R = (tsv(f"{REPO}/bench/public_hifi/{n}.tsv") for n in ("samples", "backups", "rejected"))
    allruns = [r for s in S for r in s["runs"].split(";")] + [b["run"] for b in B] + [r["run"] for r in R]
    ena(allruns, cache)
    rows = []

    def meta(runs):
        c = [cache.get(r, {}) for r in runs]
        g = lambda k: "; ".join(OrderedDict.fromkeys(x.get(k, "") for x in c if x.get(k)))
        reads = sum(int(x.get("read_count") or 0) for x in c); bases = sum(int(x.get("base_count") or 0) for x in c)
        return dict(bioproject=g("study_accession"), instrument=g("instrument_model"),
                    protocol="; ".join(w for w in (f"{len(runs)} runs merged" if len(runs) > 1 else "",
                                                   "library selection " + g("library_selection") if g("library_selection") else "",
                                                   "public since " + g("first_public")) if w),
                    reads=reads or "", Gb=f"{bases / 1e9:.1f}" if bases else "",
                    mean_len=f"{bases / reads:.0f}" if reads else "", reference=g("study_title"))

    for s in S:
        runs = s["runs"].split(";"); w = f"{PUB}/{s['environment']}/{s['sample']}"; p = f"{w}/{s['sample']}"
        stage = [k for k in ("fetch", "dehost", "assembly", "annotation") if os.path.exists(f"{w}/{k}.done")]
        status = {"": "queued", "fetch": "downloaded", "dehost": "host removed", "assembly": "assembled",
                  "annotation": "assembled + CheckM2 + GTDB"}[stage[-1] if stage else ""]
        r = dict(source="public", status=status, environment=s["environment"], sample=s["sample"], runs="; ".join(runs),
                 host_removed="human" + ("" if s["hosts"] in ("-", "") else ", " + s["hosts"].replace(";", ", ")),
                 assembler="hifiasm-meta", N50="", contigs="", circular="", genomes_in_batch="", path=w, **meta(runs))
        if os.path.exists(f"{w}/dehost.tsv"):
            d = {x["step"]: x for x in csv.DictReader(open(f"{w}/dehost.tsv"), delimiter="\t")}
            if "raw" in d and "host_removed" in d:
                rm = sum(int(v["reads"]) for k, v in d.items() if k.startswith("removed:"))
                r["host_removed"] += f" ({rm} reads removed, {int(d['host_removed']['bases']) / 1e9:.1f} Gb kept)"
        if os.path.exists(f"{p}.hifiasm.p_ctg.rename.fa.fai"):
            names = [l.split("\t")[0] for l in open(f"{p}.hifiasm.p_ctg.rename.fa.fai")]
            r["contigs"], r["circular"] = len(names), sum(n.endswith("_C") for n in names)
        m = f"{DATA}/batch/{s['environment']}/manifest.tsv"
        if os.path.exists(m):
            n = sum(x["sample"] == s["sample"] for x in csv.DictReader(open(m), delimiter="\t"))
            r["genomes_in_batch"] = f"{s['environment']} {n}" if n else ""
        r["reference"] = (s["note"] + " | " + r["reference"]).strip(" |")
        rows.append(r)
    for b in B:
        rows.append(dict(source="public", status="backup", environment=b["environment"], sample="", runs=b["run"],
                         host_removed="", assembler="", N50="", contigs="", circular="", genomes_in_batch="", path="",
                         **{**meta([b["run"]]), "reference": b["note"]}))
    for x in R:
        rows.append(dict(source="public", status="rejected", environment=x["environment"], sample="", runs=x["run"],
                         host_removed="", assembler="", N50="", contigs="", circular="", genomes_in_batch="", path="",
                         **{**meta([x["run"]]), "reference": "REJECTED: " + x["reason"]}))
    return rows


def main():
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    rows = own_rows(cache) + public_rows(cache)
    order = {"in dataset": 0, EXCLUDED_STATUS: 0, "backup": 2, "rejected": 3}      # the excluded rows keep their place
    rows.sort(key=lambda r: (r["source"], order.get(r["status"], 1), r["environment"], r["sample"], r["runs"]))
    OUTD = os.environ.get("DATASET_TABLE_OUT")
    tsv_out, md_out = (f"{OUTD}/datasets.tsv", f"{OUTD}/DATASETS.md") if OUTD else (f"{PUB}/datasets.tsv", f"{REPO}/docs/DATASETS.md")
    with open(tsv_out, "w") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    show = ["source", "status", "environment", "sample", "runs", "instrument", "protocol", "reads", "Gb", "mean_len",
            "host_removed", "assembler", "genomes_in_batch", "reference"]
    md = ["# Datasets", "",
          "Every HiFi sample of the Finddel batch dataset (source `own`) and every public sample of the 2026-11-11 round",
          "(source `public`: chosen, backup and rejected runs). Written by `bench/dataset_table.py`; all columns in",
          f"`{PUB}/datasets.tsv`. Reads / Gb of own samples = the reads file Finddel uses (after QC and host removal",
          "where the name holds `.HR.`); of public samples = the raw runs at ENA.", "",
          f"Own samples: {sum(r['source'] == 'own' for r in rows)}. Public samples chosen: "
          f"{sum(r['source'] == 'public' and r['status'] not in ('backup', 'rejected') for r in rows)} in "
          f"{len({r['environment'] for r in rows if r['source'] == 'public' and r['status'] not in ('backup', 'rejected')})} environments; "
          f"backups {sum(r['status'] == 'backup' for r in rows)}, rejected {sum(r['status'] == 'rejected' for r in rows)}.", "",
          "| " + " | ".join(show) + " |", "|" + "---|" * len(show)]
    for r in rows:
        md.append("| " + " | ".join(str(r.get(c, "")).replace("|", "/") for c in show) + " |")
    open(md_out, "w").write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
