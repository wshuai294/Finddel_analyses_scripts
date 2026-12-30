#!/usr/bin/env python
"""Scout public Oxford Nanopore whole-genome runs of bacterial isolates at ENA.

Purpose: find candidates for an isolate-pair benchmark (two isolates of one species, ANI 98-99.98 %, Nanopore
R10.4.1, >= 60x each). ENA does not record the chemistry, so `probe` reads the first 3 MB of a few runs per study
and reports header strings and the read-quality distribution.

Usage (python with pandas; standard library otherwise):
  scout_ena.py search          # ENA portal query per species -> candidates.tsv, studies.tsv
  scout_ena.py probe           # HTTP-Range read of fastq starts -> probe.tsv, merged into studies.tsv
  scout_ena.py other-platforms # Illumina / PacBio runs on the same samples of the best studies -> studies.tsv
  Common option: --out DIR (default /groups/banfield/projects/multienv/findel/ont_isolates/scout)

Outputs in DIR: candidates.tsv (one row per kept run; extra columns species, depth_est, mean_read_len),
studies.tsv (one row per study x species), probe.tsv (one row per probed run).
Kept runs: one fastq file, not an amplicon / PCR selection, mean read length >= 2,000 bp.
"""
import argparse, io, math, os, random, re, sys, time, urllib.parse, urllib.request, zlib
import pandas as pd

OUT = "/groups/banfield/projects/multienv/findel/ont_isolates/scout"
API = "https://www.ebi.ac.uk/ena/portal/api/search"
UA = "python-urllib"
SPECIES = [  # code, name, taxid, genome size (Mb)
    ("eco", "Escherichia coli", 562, 5.0), ("kpn", "Klebsiella pneumoniae", 573, 5.5),
    ("sen", "Salmonella enterica", 28901, 4.8), ("sau", "Staphylococcus aureus", 1280, 2.8),
    ("pae", "Pseudomonas aeruginosa", 287, 6.5), ("efm", "Enterococcus faecium", 1352, 2.9),
    ("lmo", "Listeria monocytogenes", 1639, 2.9)]
FIELDS = ("run_accession,sample_accession,study_accession,secondary_study_accession,experiment_accession,tax_id,"
          "scientific_name,instrument_model,library_selection,library_layout,library_name,base_count,read_count,"
          "first_public,fastq_ftp,fastq_bytes,fastq_md5,study_title,sample_alias,sample_title,strain,isolate,"
          "center_name,country,collection_date,host").split(",")
AMPLICON = re.compile(r"pcr|amplicon|restriction|cdna|rt-pcr", re.I)


def get(url, data=None, headers=None, tries=3, timeout=600):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, **(headers or {})})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read(), r.status
        except Exception as e:
            last = e
            time.sleep(5 * (i + 1))
    raise RuntimeError(f"failed {url[:120]}: {last}")


def ena_query(query, fields):
    body = urllib.parse.urlencode({"result": "read_run", "query": query, "fields": ",".join(fields),
                                   "format": "tsv", "limit": 0}).encode()
    txt, _ = get(API, data=body)
    return pd.read_csv(io.StringIO(txt.decode()), sep="\t", dtype=str, keep_default_na=False)


def cmd_search(a):
    os.makedirs(a.out, exist_ok=True)
    frames = []
    for code, name, taxid, gb in SPECIES:
        q = (f'tax_tree({taxid}) AND instrument_platform="OXFORD_NANOPORE" AND library_source="GENOMIC" AND '
             f'library_strategy="WGS" AND first_public>=2023-06-01 AND base_count>={int(60 * gb * 1e6)}')
        df = ena_query(q, FIELDS)
        n0 = len(df)
        df["base_count"] = pd.to_numeric(df["base_count"], errors="coerce")
        df["read_count"] = pd.to_numeric(df["read_count"], errors="coerce")
        df = df[df["fastq_ftp"].str.len() > 0]
        df = df[~df["fastq_ftp"].str.contains(";")]
        df = df[~df["library_selection"].str.contains(AMPLICON)]
        df["mean_read_len"] = df["base_count"] / df["read_count"]
        df = df[df["mean_read_len"] >= 2000].copy()
        df.insert(0, "species", code)
        df["depth_est"] = df["base_count"] / (gb * 1e6)
        print(f"{code} {name}: {n0} runs from ENA, {len(df)} kept, {df['study_accession'].nunique()} studies", flush=True)
        frames.append(df)
    cand = pd.concat(frames, ignore_index=True)
    cand.to_csv(f"{a.out}/candidates.tsv", sep="\t", index=False)
    rows = []
    for (sp, st), g in cand.groupby(["species", "study_accession"]):
        rows.append(dict(species=sp, study_accession=st, n_runs=len(g), n_samples=g["sample_accession"].nunique(),
                         study_title=g["study_title"].iloc[0], center=";".join(sorted(set(g["center_name"]))),
                         first_public_min=g["first_public"].min(), first_public_max=g["first_public"].max(),
                         instruments=";".join(f"{k}:{v}" for k, v in g["instrument_model"].value_counts().items()),
                         median_base_count=g["base_count"].median(), median_depth=g["depth_est"].median(),
                         median_mean_read_len=g["mean_read_len"].median(),
                         countries=";".join(f"{k}:{v}" for k, v in g[g["country"] != ""]["country"].str.split(":").str[0].value_counts().items()),
                         fastq_bytes_total=pd.to_numeric(g["fastq_bytes"], errors="coerce").sum()))
    st = pd.DataFrame(rows).sort_values(["species", "n_runs"], ascending=[True, False])
    st.to_csv(f"{a.out}/studies.tsv", sep="\t", index=False)
    print("wrote candidates.tsv and studies.tsv")


def probe_run(url, nbytes=3_000_000):
    data, status = get(url, headers={"Range": f"bytes=0-{nbytes - 1}"}, timeout=120)
    d = zlib.decompressobj(31)
    try:
        txt = d.decompress(data).decode(errors="replace")
    except zlib.error as e:
        return dict(note=f"zlib error {e}")
    lines = txt.split("\n")
    nrec = len(lines) // 4
    recs = [lines[4 * i:4 * i + 4] for i in range(nrec)]
    recs = [r for r in recs if len(r[1]) == len(r[3]) and r[0].startswith("@")]
    if not recs:
        return dict(note="no complete record")
    headers = [r[0] for r in recs]
    strings = set()
    for h in headers[:200]:
        strings.update(m.lower() for m in re.findall(r"[\w.@-]*(?:r10|r9|sup|hac|fast|dorado|guppy)[\w.@-]*", h, re.I))
    qs, lens = [], []
    for r in recs:
        lens.append(len(r[1]))
        if len(r[1]) >= 1000:
            ph = [ord(c) - 33 for c in r[3]]
            qs.append(-10 * math.log10(sum(10 ** (-q / 10) for q in ph) / len(ph)))
    allsame = all(len(set(r[3])) == 1 for r in recs[:50])
    s = pd.Series(qs)
    out = dict(n_reads=len(recs), header=headers[0], model_string=";".join(sorted(strings)[:6]),
               mean_len=sum(lens) / len(lens), note="qualities stripped (single value)" if allsame else "")
    if len(s) >= 5 and not allsame:
        out.update(median_read_q=s.median(), q10=s.quantile(0.1), q90=s.quantile(0.9))
    elif len(s) < 5:
        out["note"] += f" only {len(s)} reads >= 1 kb"
    return out


def cmd_probe(a):
    cand = pd.read_csv(f"{a.out}/candidates.tsv", sep="\t", dtype=str, keep_default_na=False)
    st = pd.read_csv(f"{a.out}/studies.tsv", sep="\t", dtype={"study_accession": str}, keep_default_na=False)
    st["n_runs"] = pd.to_numeric(st["n_runs"])
    sel = set()
    for sp, g in st.groupby("species"):
        sel.update(map(tuple, g.nlargest(a.top, "n_runs")[["species", "study_accession"]].values))
    sel.update(map(tuple, st[st["n_runs"] >= 20][["species", "study_accession"]].values))
    sel = sorted(sel)
    print(len(sel), "studies to probe", flush=True)
    rng = random.Random(1)
    rows = []
    for sp, studyacc in sel:
        g = cand[(cand["species"] == sp) & (cand["study_accession"] == studyacc)]
        pick = g.iloc[sorted(rng.sample(range(len(g)), min(a.per, len(g))))]
        for _, r in pick.iterrows():
            row = dict(study=studyacc, species=sp, run=r["run_accession"], n_reads="", header="", model_string="",
                       mean_len="", median_read_q="", q10="", q90="", note="")
            try:
                row.update(probe_run("https://" + r["fastq_ftp"]))
            except Exception as e:
                row["note"] = f"error {str(e)[:100]}"
            rows.append(row)
            print(row["study"], row["run"], row["median_read_q"], row["header"][:60], row["note"], flush=True)
            time.sleep(3)
        pd.DataFrame(rows).to_csv(f"{a.out}/probe.partial.tsv", sep="\t", index=False)
    pr = pd.DataFrame(rows)
    pr.to_csv(f"{a.out}/probe.tsv", sep="\t", index=False)
    pr["median_read_q"] = pd.to_numeric(pr["median_read_q"], errors="coerce")
    agg = pr.groupby(["species", "study"]).agg(
        probe_n=("run", "count"), probe_median_q=("median_read_q", "median"),
        probe_models=("model_string", lambda x: ";".join(sorted(set(";".join(x).split(";")) - {""}))[:150]),
        probe_header=("header", "first")).reset_index().rename(columns={"study": "study_accession"})
    st = st.drop(columns=[c for c in agg.columns if c in st.columns and c not in ("species", "study_accession")])
    st = st.merge(agg, on=["species", "study_accession"], how="left")
    st.to_csv(f"{a.out}/studies.tsv", sep="\t", index=False)
    print("wrote probe.tsv, merged into studies.tsv")


def cmd_other(a):
    cand = pd.read_csv(f"{a.out}/candidates.tsv", sep="\t", dtype=str, keep_default_na=False)
    st = pd.read_csv(f"{a.out}/studies.tsv", sep="\t", dtype={"study_accession": str}, keep_default_na=False)
    for c in ("n_runs", "probe_median_q"):
        st[c] = pd.to_numeric(st[c], errors="coerce")
    best = st[st["n_runs"] >= 5].copy()
    best = pd.concat([best[best["probe_median_q"] >= a.minq], best[best["probe_median_q"].isna()]]).drop_duplicates()
    best = best.sort_values("n_runs", ascending=False).head(a.n)
    res = {}
    for _, s in best.iterrows():
        samples = sorted(set(cand[(cand["species"] == s["species"]) & (cand["study_accession"] == s["study_accession"])]["sample_accession"]))
        ill, pb = set(), set()
        for i in range(0, len(samples), 50):
            q = "(" + " OR ".join(f'sample_accession="{x}"' for x in samples[i:i + 50]) + ") AND (instrument_platform=\"ILLUMINA\" OR instrument_platform=\"PACBIO_SMRT\")"
            try:
                df = ena_query(q, ["run_accession", "sample_accession", "instrument_platform"])
            except Exception as e:
                print("fail", s["study_accession"], e); continue
            for _, r in df.iterrows():
                (ill if r["instrument_platform"] == "ILLUMINA" else pb).add(r["sample_accession"])
            time.sleep(0.5)
        res[(s["species"], s["study_accession"])] = (len(ill), len(pb))
        print(s["species"], s["study_accession"], len(samples), "samples; illumina", len(ill), "pacbio", len(pb), flush=True)
    st["samples_with_illumina"] = [res.get((r.species, r.study_accession), (None, None))[0] for r in st.itertuples()]
    st["samples_with_pacbio"] = [res.get((r.species, r.study_accession), (None, None))[1] for r in st.itertuples()]
    st.to_csv(f"{a.out}/studies.tsv", sep="\t", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", default=OUT)
    sp = p.add_subparsers(dest="cmd", required=True)
    sp.add_parser("search").set_defaults(f=cmd_search)
    q = sp.add_parser("probe"); q.add_argument("--top", type=int, default=15); q.add_argument("--per", type=int, default=3); q.set_defaults(f=cmd_probe)
    o = sp.add_parser("other-platforms"); o.add_argument("--n", type=int, default=30)
    o.add_argument("--minq", type=float, default=15.0); o.set_defaults(f=cmd_other)
    a = p.parse_args(); a.f(a)
