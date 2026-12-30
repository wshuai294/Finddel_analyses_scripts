"""One GTDB release (r232) for every circular genome of the release (shuai 2026-12-13: "全部统一到 r232").

Mechanism of the mixture: the taxonomy of a genome is the GTDB-Tk output of its SOURCE folder, and the sources were
classified at three times with whatever `latest` pointed to: run2 except soil_2 and the isolates with GTDB-Tk 2.4.0 /
r220 (/shared/db/gtdb/latest until 2025-11-21), run2 soil_2 and the SR-VP assemblies of gg_run3 with 2.4.0 / r226
(the same link afterwards), CoronaMine, rice and every public set with 2.7.2 / r232 (/shared/db/gtdbtk/latest). The
release table carried the three spellings side by side (17 CPR genomes as p__Patescibacteria, c__Paceibacteria /
c__ABY1) and the figures patched the CPR class only.

inputs   <release dir> <out dir>
         writes the two GTDB-Tk input folders and their tables:
         release/      every genome of genomes.tsv whose source log is not r232 (symlink <genome_id>.fa to its FASTA)
         candidates/   every circle >= 500 kb of a run2 environment sample or an SR-VP assembly that is NOT in the
                       release: the CPR / DPANN rule of bench/batch_select_genomes.py selects by GTDB phylum, so a
                       new classification can add a genome (file <source>__<sample>__<contig>.fa)
         inputs.tsv    set, user_genome, dataset, sample, genome_id, contig, length, old_release, old_classification
compare  <out dir>
         old against r232 for the release set (per rank, host_group), the candidates that enter the CPR / DPANN rule,
         and the release genomes that the rule would no longer select; writes gtdb_r232.tsv (genome_id ->
         classification, the table the release reads), changes.tsv, candidates_entering.tsv, summary.txt

manifests <out dir> <batch dir>
         the columns classification / phylum of batch/<dataset>/manifest.tsv for the genomes of gtdb_r232.tsv (line
         copies, the other columns byte-identical; the old file stays beside it as manifest.pre_gtdb_r232.tsv). The
         scripts that read a manifest instead of the release then see the same lineage as the release, and
         bench/batch_select_genomes.py applies the same table when it writes a manifest again.

usage: python bench/gtdb_r232_unify.py inputs|compare|manifests ...
"""
import collections
import csv
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import batch_select_genomes as b  # noqa: E402

ROOT = "/groups/banfield/projects/multienv/findel"
ISO = "/home/shuaiw/borg/paper/isolation/batch2_results"
RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")


def log_release(path):
    try:
        for line in open(path):
            m = re.search(r"reference data version (r\d+)", line)
            if m:
                return m.group(1)
    except OSError:
        pass
    return None


def source_release(ds, sample):
    """GTDB release of the GTDB-Tk run that gave this genome its classification (read from that run's log)."""
    run2, gg = f"{b.RUN2}/{sample}/GTDB/gtdbtk.log", f"{b.GG_RUN3}/{sample}/GTDB/gtdbtk.log"
    logs = [gg, run2] if ds in ("CPR", "DPANN") else [run2, f"{ROOT}/public/{ds}/{sample}/GTDB/gtdbtk.log",
                                                      f"{ISO}/{sample}/GTDB/gtdbtk.log"]
    if sample == "susan":
        logs = [f"{ROOT}/results/susan_nc/gtdb_out/gtdbtk.log"]
    if sample == "susan2":
        logs = [f"{ROOT}/results/susan2/gtdb_out/gtdbtk.log"]
    if ds == "rice":
        logs = [f"{ROOT}/batch/rice/qc/gtdb/gtdbtk.log"]
    return next((v for v in map(log_release, logs) if v), "unknown")


def tsv(fn):
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_fasta(fa, contig, path):
    seq = fa.fetch(contig)
    with open(path, "w") as fh:
        fh.write(f">{os.path.basename(path)[:-3]}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i:i + 80] + "\n")


def inputs(release, out):
    import pysam
    os.makedirs(f"{out}/release", exist_ok=True)
    os.makedirs(f"{out}/candidates", exist_ok=True)
    rows, held, cache = [], set(), {}
    for g in tsv(f"{release}/genomes.tsv"):
        held.add((g["sample"], g["contig"]))
        if g["taxonomy_source"] != "GTDB":
            continue
        k = (g["dataset"], g["sample"])
        if k not in cache:
            cache[k] = source_release(*k)
        if cache[k] == "r232":
            continue
        dst = f"{out}/release/{g['genome_id']}.fa"
        if not os.path.lexists(dst):
            os.symlink(g["genome_fasta"], dst)
        rows.append(dict(set="release", user_genome=g["genome_id"], dataset=g["dataset"], sample=g["sample"],
                         genome_id=g["genome_id"], contig=g["contig"], length=g["genome_length"],
                         old_release=cache[k], old_classification=g["taxonomy"]))
    # candidates: the circles the CPR / DPANN rule reads (>= 500 kb) and that the release does not hold
    for s in sorted(os.listdir(b.RUN2)):
        if b.run2_env_of(s) is None or not os.path.isdir(f"{b.RUN2}/{s}"):
            continue
        ref = f"{b.RUN2}/{s}/{s}.hifiasm.p_ctg.rename.fa"
        old = b.read_gtdb(f"{b.RUN2}/{s}/GTDB/gtdbtk.bac120.summary.tsv", f"{b.RUN2}/{s}/GTDB/gtdbtk.ar53.summary.tsv")
        fa = pysam.FastaFile(ref)
        for contig, length in b.read_fai(ref + ".fai").items():
            if not contig.endswith("_C") or length < b.MIN_LEN_CPR_DPANN or (s, contig) in held:
                continue
            name = f"run2__{s}__{contig}"
            if not os.path.exists(f"{out}/candidates/{name}.fa"):
                write_fasta(fa, contig, f"{out}/candidates/{name}.fa")
            rows.append(dict(set="candidates", user_genome=name, dataset=b.run2_env_of(s), sample=s, genome_id=contig,
                             contig=contig, length=length, old_release=log_release(f"{b.RUN2}/{s}/GTDB/gtdbtk.log"),
                             old_classification=old.get(contig, "NOT_IN_GTDB")))
    for s, base in b.GG_SOIL.items():
        ref = f"{b.GG_UNIQUE}/{base}.contigs.fa"
        old = b.read_gtdb(f"{b.GG_RUN3}/{s}/GTDB/gtdbtk.bac120.summary.tsv", f"{b.GG_RUN3}/{s}/GTDB/gtdbtk.ar53.summary.tsv")
        fa = pysam.FastaFile(ref)
        for contig, length in b.read_fai(ref + ".fai").items():
            circular = contig.endswith(("_C", "_RC")) or contig.endswith("complete")
            if not circular or length < b.MIN_LEN_CPR_DPANN or (s, contig) in held:
                continue
            name = f"gg__{s}__{b.short_name(contig)}"
            if not os.path.exists(f"{out}/candidates/{name}.fa"):
                write_fasta(fa, contig, f"{out}/candidates/{name}.fa")
            rows.append(dict(set="candidates", user_genome=name, dataset="CPR/DPANN", sample=s,
                             genome_id=f"{s}_{b.short_name(contig)}", contig=contig, length=length,
                             old_release=log_release(f"{b.GG_RUN3}/{s}/GTDB/gtdbtk.log"),
                             old_classification=old.get(contig, "NOT_IN_GTDB")))
    assert len({r["user_genome"] for r in rows}) == len(rows), "user_genome is not unique"
    with open(f"{out}/inputs.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    n = collections.Counter((r["set"], r["old_release"]) for r in rows)
    print("inputs:", dict(n), "->", f"{out}/inputs.tsv")
    for d in ("release", "candidates"):
        print(d, len(os.listdir(f"{out}/{d}")), "FASTA files")


def ranks_of(cl):
    t = {r: "" for r in RANKS}
    for p in cl.split(";"):
        if "__" in p:
            k, v = p.split("__", 1)
            key = dict(zip("dpcofgs", RANKS)).get(k)
            if key:
                t[key] = v
    return t


def group_of(cl):
    t = ranks_of(cl)
    ph = f"p__{t['phylum']}"
    return "CPR" if ph in b.CPR_PHYLA else "DPANN" if ph in b.DPANN_PHYLA else \
        "archaea (other)" if t["domain"] == "Archaea" else "bacteria (other)" if t["domain"] == "Bacteria" else "unknown"


def compare(out):
    rows = tsv(f"{out}/inputs.tsv")
    new = {}
    for d in sorted(glob.glob(f"{out}/gtdb_*/chunk_*/gtdb")):   # the array of scripts/run_gtdb_r232_unify_slurm.sh
        new.update(b.read_gtdb(f"{d}/gtdbtk.bac120.summary.tsv", f"{d}/gtdbtk.ar53.summary.tsv"))
    lines, changes, entering = [], [], []
    rel = [r for r in rows if r["set"] == "release"]
    miss = [r["user_genome"] for r in rows if r["user_genome"] not in new]
    lines.append(f"release genomes reclassified: {len(rel)}; candidates: {len(rows) - len(rel)}; "
                 f"without an r232 row: {len(miss)} {miss[:10]}")
    nrank, grp = collections.Counter(), collections.Counter()
    with open(f"{out}/gtdb_r232.tsv", "w") as fh:
        fh.write("genome_id\tclassification\told_release\told_classification\n")
        for r in rel:
            cl = new.get(r["user_genome"], "NOT_IN_GTDB")
            fh.write(f"{r['genome_id']}\t{cl}\t{r['old_release']}\t{r['old_classification']}\n")
            o, n = ranks_of(r["old_classification"]), ranks_of(cl)
            diff = [k for k in RANKS if o[k] != n[k]]
            for k in diff:
                nrank[(r["old_release"], k)] += 1
            go, gn = group_of(r["old_classification"]), group_of(cl)
            grp[(go, gn)] += 1
            if diff:
                changes.append(dict(genome_id=r["genome_id"], dataset=r["dataset"], sample=r["sample"],
                                    old_release=r["old_release"], ranks_changed=",".join(diff), host_group_old=go,
                                    host_group_new=gn, **{f"old_{k}": o[k] for k in RANKS},
                                    **{f"new_{k}": n[k] for k in RANKS}))
    for r in rows:
        if r["set"] == "candidates":
            cl = new.get(r["user_genome"], "NOT_IN_GTDB")
            if b.category_of(cl) is not None or b.category_of(r["old_classification"]) is not None:
                entering.append(dict(r, new_classification=cl, old_group=group_of(r["old_classification"]),
                                     new_group=group_of(cl)))
    for name, tab in (("changes.tsv", changes), ("candidates_entering.tsv", entering)):
        with open(f"{out}/{name}", "w", newline="") as fh:
            if tab:
                w = csv.DictWriter(fh, fieldnames=list(tab[0]), delimiter="\t")
                w.writeheader()
                w.writerows(tab)
    lines.append(f"release genomes with a changed name at any rank: {len(changes)} of {len(rel)}")
    for rel_name in sorted({r["old_release"] for r in rel}):
        lines.append(f"  {rel_name} ({sum(r['old_release'] == rel_name for r in rel)} genomes): " + ", ".join(
            f"{k} {nrank[(rel_name, k)]}" for k in RANKS))
    lines.append("host_group old -> new: " + "; ".join(f"{o} -> {n}: {c}" for (o, n), c in sorted(grp.items())))
    lines.append(f"candidates with a CPR / DPANN phylum before or after: {len(entering)} "
                 f"(new only: {sum(e['old_group'] not in ('CPR', 'DPANN') for e in entering)})")
    for nm in ("phylum", "class"):
        c = collections.Counter((x[f"old_{nm}"], x[f"new_{nm}"]) for x in changes if nm in x["ranks_changed"].split(","))
        lines.append(f"{nm} renames: " + "; ".join(f"{o or '-'} -> {n or '-'}: {k}" for (o, n), k in c.most_common(60)))
    with open(f"{out}/summary.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def manifests(out, batch):
    rel = {r["genome_id"]: r for r in tsv(f"{out}/inputs.tsv") if r["set"] == "release"}
    new = {r["genome_id"]: r["classification"] for r in tsv(f"{out}/gtdb_r232.tsv")}
    seen = set()
    for ds in sorted({r["dataset"] for r in rel.values()}):
        path, keep = f"{batch}/{ds}/manifest.tsv", f"{batch}/{ds}/manifest.pre_gtdb_r232.tsv"
        lines = open(path, "rb").readlines()
        cols = lines[0].decode().rstrip("\r\n").split("\t")
        gi, ci, pi = cols.index("genome_id"), cols.index("classification"), cols.index("phylum")
        outl, n = [lines[0]], 0
        for raw in lines[1:]:
            s = raw.decode()
            body = s.rstrip("\r\n")
            f = body.split("\t")
            g = f[gi]
            if g in new and rel[g]["dataset"] == ds:
                seen.add(g)
                assert f[ci] in (rel[g]["old_classification"], new[g]), f"{ds} {g}: the manifest is not the release's lineage"
                if f[ci] != new[g]:
                    assert b.category_of(new[g]) == b.category_of(f[ci]), g
                    f[ci], f[pi] = new[g], b.phylum_of(new[g])
                    n += 1
                    raw = ("\t".join(f) + s[len(body):]).encode()
            outl.append(raw)
        if n:
            if not os.path.exists(keep):
                os.rename(path, keep)
            with open(path + ".tmp", "wb") as fh:
                fh.writelines(outl)
            os.replace(path + ".tmp", path)
        print(f"{ds}: {len(lines) - 1} rows, {n} rewritten -> {path}" + (f" (old: {keep})" if n else ""))
    print(f"genomes of gtdb_r232.tsv found in a manifest: {len(seen)} of {len(new)}")


if __name__ == "__main__":
    if len(sys.argv) >= 4 and sys.argv[1] == "inputs":
        inputs(sys.argv[2], sys.argv[3])
    elif len(sys.argv) >= 3 and sys.argv[1] == "compare":
        compare(sys.argv[2])
    elif len(sys.argv) >= 4 and sys.argv[1] == "manifests":
        manifests(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
