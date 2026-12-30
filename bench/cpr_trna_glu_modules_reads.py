#!/usr/bin/env python
"""Read-level screen for the tRNA-Glu(TTC) LSR modules A-D in raw HiFi reads.

screen <sample> <fastq> <outdir>
    (a) minimap2 map-hifi of the reads against the four modules; keep reads with an alignment >= 500 bp at
        >= 0.95 identity. (b) the parts of each kept read not covered by a module alignment and >= 500 bp long are
        flanks; they are mapped to the six curated genomes and to the sample's own assembly and classified:
        PB_species, Sacchari_B, own_assembly:<contig>, unplaced.
summary <outdir> <report.md>
    All-sample report: per module counts, flank classes per sample, every read whose flank is not the PB species.

All coordinates are 1-based closed. Read intervals refer to the read as stored in the fastq.
"""
import csv
import os
import subprocess
import sys
from collections import Counter, defaultdict

BASE = "/groups/banfield/projects/multienv/findel/curated_cpr/summary/2026-11-06_50c1fe7/trna_glu_synteny/modules_elsewhere"
MODULES = f"{BASE}/tRNA_Glu_modules_ABCD.fna"
CURATED = f"{BASE}/curated6.fa"
ASSEMBLIES = f"{BASE}/assemblies.txt"
LOCI = f"{BASE}/module_loci_RES.tsv"
MIN_ALN = 500
MIN_ID = 0.95
MIN_FLANK = 500
MINIMAP2 = "/home/shuaiw/miniconda3/envs/finddel/bin/minimap2"


def threads():
    return int(os.environ.get("SLURM_CPUS_ON_NODE", "8"))


def paf_rows(cmd, stdin=None):
    """Run minimap2 and yield parsed PAF rows (0-based half-open as in PAF)."""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stdin=stdin, text=True)
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        yield dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5], tlen=int(f[6]),
                   ts=int(f[7]), te=int(f[8]), match=int(f[9]), blk=int(f[10]), mapq=int(f[11]))
    if p.wait() != 0:
        raise RuntimeError("minimap2 failed: " + " ".join(cmd))


def module_name(header):
    return header.split()[0]


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def union_len(ivs):
    tot, end = 0, -1
    for s, e in sorted(ivs):
        if e <= end:
            continue
        tot += e - max(s, end)
        end = e
    return tot


def merge(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def classify_flanks(fa, assembly, nthreads):
    """Map flanks to the curated genomes and the assembly. Returns {flank_id: dict}."""
    flen = {n: len(s) for n, s in read_fasta(fa)}
    cur = defaultdict(lambda: defaultdict(list))  # flank -> group -> [(qs, qe, match, blk, target)]
    for r in paf_rows([MINIMAP2, "-x", "map-hifi", "-c", "--secondary=no", "-t", str(nthreads), CURATED, fa]):
        if r["match"] / r["blk"] < MIN_ID:
            continue
        grp = "PB_species" if "Complete_PB" in r["t"] else "Sacchari_B"
        cur[r["q"]][grp].append((r["qs"], r["qe"], r["match"], r["blk"], r["t"]))
    own = defaultdict(lambda: defaultdict(list))  # flank -> contig -> [...]
    for r in paf_rows([MINIMAP2, "-x", "map-hifi", "-c", "--secondary=no", "-t", str(nthreads), assembly, fa]):
        own[r["q"]][r["t"]].append((r["qs"], r["qe"], r["match"], r["blk"], r["tlen"]))
    res = {}
    for f, L in flen.items():
        d = dict(cls="unplaced", target="", ident=0.0, cov=0.0, contig_len="", contig_pb_like="")
        best = None
        for grp, hits in cur.get(f, {}).items():
            cov = union_len([(h[0], h[1]) for h in hits]) / L
            ident = sum(h[2] for h in hits) / sum(h[3] for h in hits)
            tg = Counter()
            for h in hits:
                tg[h[4]] += h[1] - h[0]
            if cov >= 0.8 and (best is None or cov > best[2]):
                best = (grp, tg.most_common(1)[0][0], cov, ident)
        if best:
            d.update(cls=best[0], target=best[1], cov=best[2], ident=best[3])
        # own assembly hit (reported as extra information even when the curated class won)
        ob = None
        for c, hits in own.get(f, {}).items():
            cov = union_len([(h[0], h[1]) for h in hits]) / L
            ident = sum(h[2] for h in hits) / sum(h[3] for h in hits)
            if ob is None or cov > ob[1] or (cov == ob[1] and ident > ob[2]):
                ob = (c, cov, ident, hits[0][4])
        d["own_contig"] = ob[0] if ob else ""
        d["own_cov"] = ob[1] if ob else 0.0
        d["own_ident"] = ob[2] if ob else 0.0
        d["own_len"] = ob[3] if ob else ""
        if d["cls"] == "unplaced" and ob and ob[1] >= 0.8 and ob[2] >= MIN_ID:
            d.update(cls="own_assembly:" + ob[0], target=ob[0], cov=ob[1], ident=ob[2], contig_len=ob[3])
        res[f] = d
    return res


def contig_pb_like(assembly, contigs, nthreads):
    """Fraction of each contig aligned to the PB genomes at >= 0.95 identity (asm20)."""
    import pysam
    fai = pysam.FastaFile(assembly)
    out = {}
    tmp = None
    for c in contigs:
        out[c] = 0.0
    if not contigs:
        return out
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fh:
        tmp = fh.name
        for c in contigs:
            fh.write(f">{c}\n{fai.fetch(c)}\n")
    ivs = defaultdict(list)
    for r in paf_rows([MINIMAP2, "-x", "asm20", "-c", "--secondary=no", "-t", str(nthreads), CURATED, tmp]):
        if "Complete_PB" in r["t"] and r["match"] / r["blk"] >= MIN_ID:
            ivs[r["q"]].append((r["qs"], r["qe"]))
    for c in contigs:
        out[c] = union_len(ivs[c]) / fai.get_reference_length(c)
    os.unlink(tmp)
    return out


def assembly_path(sample):
    for line in open(ASSEMBLIES):
        p = line.strip()
        if p and os.path.basename(p).startswith(sample + "_hifiasm"):
            return p
    raise SystemExit(f"no assembly for {sample}")


def screen(sample, fastq, outdir):
    import pysam
    os.makedirs(outdir, exist_ok=True)
    nt = threads()
    pre = f"{outdir}/{sample}"
    # (a) reads against the modules, straight from the (gz) fastq
    zc = subprocess.Popen(["zcat", fastq] if fastq.endswith(".gz") else ["cat", fastq], stdout=subprocess.PIPE)
    alns = defaultdict(list)
    n_aln = 0
    for r in paf_rows([MINIMAP2, "-x", "map-hifi", "-c", "--secondary=no", "-t", str(nt), MODULES, "-"], stdin=zc.stdout):
        ident = r["match"] / r["blk"]
        if r["qe"] - r["qs"] >= MIN_ALN and ident >= MIN_ID:
            alns[r["q"]].append(r)
            n_aln += 1
    zc.wait()
    with open(pre + ".module_alignments.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["read", "read_len", "read_start", "read_end", "strand", "module", "module_len", "module_start",
                    "module_end", "identity", "mapq"])
        for q, rs in alns.items():
            for r in sorted(rs, key=lambda x: x["qs"]):
                w.writerow([q, r["qlen"], r["qs"] + 1, r["qe"], r["strand"], r["t"], r["tlen"], r["ts"] + 1, r["te"],
                            f"{r['match'] / r['blk']:.4f}", r["mapq"]])
    # kept read sequences (second pass over the fastq, names only)
    seqs = {}
    if alns:
        for e in pysam.FastxFile(fastq):
            if e.name in alns:
                seqs[e.name] = e.sequence
                if len(seqs) == len(alns):
                    break
    with open(pre + ".module_reads.fa", "w") as fh:
        for q, s in seqs.items():
            fh.write(f">{q}\n{s}\n")
    # (b) flanks
    flanks = {}  # id -> (read, side, start0, end0)
    with open(pre + ".flanks.fa", "w") as fh:
        for q, rs in alns.items():
            L = len(seqs[q])
            cov = merge([(r["qs"], r["qe"]) for r in rs])
            gaps = []
            pos = 0
            for s, e in cov:
                gaps.append((pos, s))
                pos = e
            gaps.append((pos, L))
            for i, (s, e) in enumerate(gaps):
                if e - s >= MIN_FLANK:
                    side = "left" if i == 0 else "right" if i == len(gaps) - 1 else "between"
                    fid = f"{q}|{s + 1}-{e}"
                    flanks[fid] = (q, side, s, e)
                    fh.write(f">{fid}\n{seqs[q][s:e]}\n")
    asm = assembly_path(sample)
    cls = classify_flanks(pre + ".flanks.fa", asm, nt) if flanks else {}
    pbl = contig_pb_like(asm, sorted({c["own_contig"] for c in cls.values() if c["own_contig"]}), nt) if cls else {}
    with open(pre + ".flanks.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["read", "side", "flank_start", "flank_end", "flank_len", "class", "target", "identity", "coverage",
                    "own_contig", "own_contig_len", "own_cov", "own_ident", "own_contig_pb_fraction"])
        for fid, (q, side, s, e) in flanks.items():
            c = cls[fid]
            w.writerow([q, side, s + 1, e, e - s, c["cls"], c["target"], f"{c['ident']:.4f}", f"{c['cov']:.3f}",
                        c["own_contig"], c["own_len"], f"{c['own_cov']:.3f}", f"{c['own_ident']:.4f}",
                        f"{pbl.get(c['own_contig'], 0):.3f}" if c["own_contig"] else ""])
    with open(pre + ".reads.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["read", "length", "modules_in_order", "arrangement", "module_intervals(read:module)", "identity",
                    "n_flanks", "flanks(side:len:class:target:identity)", "flank_classes", "uncovered_left",
                    "uncovered_right"])
        for q, rs in alns.items():
            L = len(seqs[q])
            rs = sorted(rs, key=lambda x: x["qs"])
            names = [r["t"].replace("module_", "") for r in rs]
            order = []
            for n in names:
                if not order or order[-1] != n:
                    order.append(n)
            if len(order) == 1 and len(rs) == 1:
                arr = "single"
            elif len(set(order)) == 1:
                arr = "same_module_repeated"
            else:
                arr = "different_modules"
            cov = merge([(r["qs"], r["qe"]) for r in rs])
            fl = [(k, v) for k, v in flanks.items() if v[0] == q]
            fs = ";".join(f"{v[1]}:{v[3] - v[2]}:{cls[k]['cls']}:{cls[k]['target']}:{cls[k]['ident']:.3f}" for k, v in fl)
            fc = ",".join(sorted({cls[k]["cls"].split(":")[0] for k, v in fl})) or "module_only"
            ivs = ";".join(f"{r['qs'] + 1}-{r['qe']}{r['strand']}:{r['t'].replace('module_', '')}"
                           f"({r['ts'] + 1}-{r['te']})" for r in rs)
            ident = sum(r["match"] for r in rs) / sum(r["blk"] for r in rs)
            w.writerow([q, L, ",".join(order), arr, ivs, f"{ident:.4f}", len(fl), fs, fc, cov[0][0],
                        L - cov[-1][1]])
    open(pre + ".DONE", "w").write("done\n")


def load_loci():
    """(sample, contig) -> set of modules found there by the assembly screen."""
    d = defaultdict(set)
    with open(LOCI) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d[(r["sample"], r["contig"])].add(r["query"].split("_")[1])
    return d


def summary(outdir, report):
    loci = load_loci()
    samples = sorted(f[:-5] for f in os.listdir(outdir) if f.endswith(".DONE"))
    reads = []
    flanks = defaultdict(list)
    per = {}
    for s in samples:
        with open(f"{outdir}/{s}.reads.tsv") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                r["sample"] = s
                reads.append(r)
        with open(f"{outdir}/{s}.flanks.tsv") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                r["sample"] = s
                flanks[r["read"]].append(r)
    rd = {(r["sample"], r["read"]): r for r in reads}
    L = []
    L.append("# tRNA-Glu(TTC) modules A-D in raw HiFi reads\n")
    L.append(f"Samples finished: {len(samples)}. A read is kept with a module alignment >= {MIN_ALN} bp at >= {MIN_ID} "
             f"identity; a flank is an uncovered stretch >= {MIN_FLANK} bp. Coordinates 1-based closed.\n")
    mods = ["A", "B", "C", "D"]
    L.append("## Per module\n")
    L.append("| module | reads | reads with a flank | module only | flank classes (flanks) |")
    L.append("|---|---|---|---|---|")
    stat = {}
    for m in mods:
        mr = [r for r in reads if m in r["modules_in_order"].split(",")]
        wf = [r for r in mr if int(r["n_flanks"]) > 0]
        cc = Counter()
        for r in mr:
            for f in flanks[r["read"]]:
                cc[f["class"].split(":")[0]] += 1
        stat[m] = mr
        L.append(f"| {m} | {len(mr)} | {len(wf)} | {len(mr) - len(wf)} | " +
                 ", ".join(f"{k} {v}" for k, v in sorted(cc.items())) + " |")
    L.append("\n## Per sample: reads with a module and a PB-species flank (depth context at the PB site)\n")
    L.append("| sample | module reads | PB-site reads (any module) | Sacchari_B flank | own_assembly flank | unplaced flank | "
             "tandem / multi-module reads |")
    L.append("|---|---|---|---|---|---|---|")
    for s in samples:
        rs = [r for r in reads if r["sample"] == s]
        cc = Counter()
        pbreads = set()
        for r in rs:
            for f in flanks[r["read"]]:
                k = f["class"].split(":")[0]
                cc[k] += 1
                if k == "PB_species":
                    pbreads.add(r["read"])
        multi = sum(1 for r in rs if r["arrangement"] != "single")
        L.append(f"| {s} | {len(rs)} | {len(pbreads)} | {cc['Sacchari_B']} | {cc['own_assembly']} | {cc['unplaced']} | {multi} |")
    L.append("\n## Per module and sample: reads with the module and a PB-species flank\n")
    L.append("| sample | " + " | ".join(mods) + " |")
    L.append("|---|" + "---|" * len(mods))
    for s in samples:
        row = []
        for m in mods:
            n = sum(1 for r in stat[m] if r["sample"] == s and any(f["class"] == "PB_species" for f in flanks[r["read"]]))
            row.append(str(n))
        L.append(f"| {s} | " + " | ".join(row) + " |")
    L.append("\n## Reads whose flank is not the PB species (module D: also not Sacchari_B)\n")
    odd = []
    for r in reads:
        mset = set(r["modules_in_order"].split(","))
        for f in flanks[r["read"]]:
            k = f["class"].split(":")[0]
            ok = k == "PB_species" or (k == "Sacchari_B" and mset == {"D"})
            if not ok:
                odd.append((r, f))
    if not odd:
        L.append("None.\n")
    else:
        L.append("| sample | read | modules | arrangement | flank (side, len) | class | target | ident | own contig | contig len | "
                 "contig PB fraction | contig carries (assembly screen) |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r, f in odd:
            carry = ""
            if f["own_contig"]:
                carry = ",".join(sorted(loci.get((r["sample"], f["own_contig"]), []))) or "no module"
            L.append(f"| {r['sample']} | {r['read']} | {r['modules_in_order']} | {r['arrangement']} | "
                     f"{f['side']} {f['flank_len']} | {f['class']} | {f['target']} | {f['identity']} | "
                     f"{f['own_contig']} | {f['own_contig_len']} | {f['own_contig_pb_fraction']} | {carry} |")
    L.append("\n## Multi-module or repeated-module reads\n")
    mm = [r for r in reads if r["arrangement"] != "single"]
    if not mm:
        L.append("None.\n")
    else:
        L.append("| sample | read | length | arrangement | intervals | flank classes |")
        L.append("|---|---|---|---|---|---|")
        for r in mm:
            L.append(f"| {r['sample']} | {r['read']} | {r['length']} | {r['arrangement']} | "
                     f"{r['module_intervals(read:module)']} | {r['flank_classes']} |")
    text = "\n".join(L) + "\n"
    open(report, "w").write(text)
    print(text)


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "screen":
        screen(*sys.argv[2:5])
    elif len(sys.argv) == 4 and sys.argv[1] == "summary":
        summary(*sys.argv[2:4])
    else:
        sys.exit(__doc__)
