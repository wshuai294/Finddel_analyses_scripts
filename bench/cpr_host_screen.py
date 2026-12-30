#!/usr/bin/env python
"""Host screen for CPR bacteria: sequence blocks shared between CPR genomes and non-CPR contigs.

Usage: python bench/cpr_host_screen.py <run dir>

Input (run dir R): paf/NNN.<sample>.paf (+ .done), assemblies.tsv, cpr_genomes.tsv, cpr_all.fa.
Output (in R): blocks.tsv, families.tsv, host_pairs.tsv, contig_class_counts.tsv, assembly_gtdb.tsv,
and the report /home/shuaiw/Finddel/ladder/reports/cpr_host_screen_2026-11-21.md (written by this script, so the
numbers can be regenerated after any rerun).

Coordinates: all 1-based closed (PAF start is 0-based, +1 once when read).
"""
import csv
import glob
import hashlib
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

RELEASE = "/groups/banfield/projects/multienv/findel/release/complete_indels_2026-11-20"
FINDDEL = "/groups/banfield/projects/multienv/findel"
RUN2 = "/home/shuaiw/borg/paper/run2"
OLD_TSV = "/home/shuaiw/Finddel/ladder/reports/cpr_cross_phylum_shared_blocks_2026-11-16.tsv"
RRNA_CM_SRC = ("/tmp/claude-2011/-home-shuaiw-Findel/9f26b4dd-e694-4965-b50e-04bfbabed556/scratchpad/mixed2/"
               "screen/work/rrna.cm")
REPORT = "/home/shuaiw/Finddel/ladder/reports/cpr_host_screen_2026-11-21.md"
CMSCAN = shutil.which("cmscan") or "/shared/software/bin/cmscan"

csv.field_size_limit(1 << 30)
MAX_GAP = 2000
N_CHUNKS = 16
MIN_BLOCK = 1000
MIN_ID = 0.85
CPR_COVER = 0.5
MIN_FLANK = 5000
RELIABLE_LEN = 300000
RELIABLE_CIRC_LEN = 200000
CPR_PHYLA = ("Patescibacteriota", "Patescibacteria")


# ---------------------------------------------------------------- small helpers
def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def phylum_of(cls):
    """GTDB phylum name of a classification string, '' when absent or empty."""
    for f in (cls or "").split(";"):
        if f.startswith("p__"):
            return f[3:]
    return ""


def rank_name(cls, prefix):
    for f in (cls or "").split(";"):
        if f.startswith(prefix):
            return f[len(prefix):]
    return ""


def lowest_named(cls):
    for p in ("s__", "g__", "f__", "o__", "c__", "p__", "d__"):
        n = rank_name(cls, p)
        if n:
            return p + n
    return ""


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0) + 1)


def union_len(ivs):
    tot = 0
    cur0 = cur1 = None
    for s, e in sorted(ivs):
        if cur1 is None or s > cur1 + 1:
            if cur1 is not None:
                tot += cur1 - cur0 + 1
            cur0, cur1 = s, e
        else:
            cur1 = max(cur1, e)
    if cur1 is not None:
        tot += cur1 - cur0 + 1
    return tot


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[b] = a


# ---------------------------------------------------------------- GTDB tables
def gtdb_files(sample_field, asm):
    """Candidate per-contig GTDB-Tk summary files for one assembly."""
    dirs = []
    d = os.path.dirname(asm)
    dirs += sorted(glob.glob(os.path.join(d, "GTDB*")))
    for s in sample_field.split(","):
        dirs += sorted(glob.glob(os.path.join(RUN2, s, "GTDB*")))
        dirs += sorted(glob.glob(os.path.join(FINDDEL, "public", "*", s, "GTDB*")))
        if s == "susan":
            dirs.append(FINDDEL + "/results/susan_nc/gtdb_out")
        if s == "susan2":
            dirs.append(FINDDEL + "/results/susan2/gtdb_out")
        if s.startswith("RES_"):
            dirs += [FINDDEL + "/batch/rice/qc/gtdb", FINDDEL + "/batch/rice/qc_RHA_A58/gtdb"]
    files = []
    for g in dirs:
        a = os.path.join(g, "gtdbtk.all.summary.tsv")
        if os.path.exists(a):
            files.append(a)
        else:
            files += [f for f in (os.path.join(g, "gtdbtk.bac120.summary.tsv"),
                                  os.path.join(g, "gtdbtk.ar53.summary.tsv")) if os.path.exists(f)]
    seen = []
    for f in files:
        if f not in seen:
            seen.append(f)
    return seen


_gtdb_cache = {}


def load_gtdb(path):
    if path not in _gtdb_cache:
        d = {}
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                d[r["user_genome"]] = r["classification"]
        _gtdb_cache[path] = d
    return _gtdb_cache[path]


# ---------------------------------------------------------------- inputs
def read_fasta(path):
    seqs = {}
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def read_paf(path):
    """Alignments with 1-based closed query / target intervals."""
    out = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            cols = int(f[10])
            if cols < 1000:
                continue
            out.append(dict(q=f[0], qlen=int(f[1]), qs=int(f[2]) + 1, qe=int(f[3]), strand=f[4], t=f[5],
                            ts=int(f[7]) + 1, te=int(f[8]), matches=int(f[9]), cols=cols))
    return out


def merge_blocks(alns):
    """Alignments of one (query, target, strand) closer than MAX_GAP on both sequences form one block."""
    groups = defaultdict(list)
    for a in alns:
        groups[(a["q"], a["t"], a["strand"])].append(a)
    blocks = []
    for (q, t, st), lst in groups.items():
        d = DSU(len(lst))
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                a, b = lst[i], lst[j]
                gq = max(a["qs"], b["qs"]) - min(a["qe"], b["qe"]) - 1
                gt = max(a["ts"], b["ts"]) - min(a["te"], b["te"]) - 1
                if gq < MAX_GAP and gt < MAX_GAP:
                    d.union(i, j)
        comp = defaultdict(list)
        for i in range(len(lst)):
            comp[d.find(i)].append(lst[i])
        for c in comp.values():
            m = sum(x["matches"] for x in c)
            n = sum(x["cols"] for x in c)
            blocks.append(dict(q=q, t=t, strand=st, qlen=c[0]["qlen"],
                               qs=min(x["qs"] for x in c), qe=max(x["qe"] for x in c),
                               ts=min(x["ts"] for x in c), te=max(x["te"] for x in c),
                               ident=m / n, n_aln=len(c)))
    for b in blocks:
        b["len"] = b["qe"] - b["qs"] + 1
    return blocks


# ---------------------------------------------------------------- rRNA
def run_rrna(fam_reps, workdir):
    """fam_reps: {family: (name, seq)}. Returns {family: 'model1,model2'} ('' = none)."""
    os.makedirs(workdir, exist_ok=True)
    if not os.path.exists(CMSCAN):
        return {f: "NA" for f in fam_reps}
    for p in glob.glob(RRNA_CM_SRC + "*"):
        dst = os.path.join(workdir, os.path.basename(p))
        if not os.path.exists(dst):
            shutil.copy(p, dst)
    # cache by sequence hash: a rerun only scans representatives not seen before
    cache_path = os.path.join(workdir, "rrna_cache.tsv")
    cache = {}
    if os.path.exists(cache_path):
        with open(cache_path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                cache[f[0]] = f[1] if len(f) > 1 else ""
    key = {f: hashlib.md5(seq.encode()).hexdigest() for f, (_, seq) in fam_reps.items()}
    todo = {f: v for f, v in fam_reps.items() if key[f] not in cache}
    if todo:
        # cmscan scales poorly with --cpu (sequences are searched one at a time), so run N_CHUNKS single-thread
        # processes on disjoint chunks of the representatives
        items = list(todo.items())
        procs, tbls = [], []
        for c in range(N_CHUNKS):
            part = items[c::N_CHUNKS]
            if not part:
                continue
            fa = os.path.join(workdir, "family_reps.%d.fa" % c)
            with open(fa, "w") as fh:
                for f, (_, seq) in part:
                    fh.write(">%s\n%s\n" % (key[f], seq))
            tbl = os.path.join(workdir, "family_reps.%d.rrna.tbl" % c)
            cmd = [CMSCAN, "--rfam", "--cut_ga", "--nohmmonly", "--cpu", "1", "--tblout", tbl, "--fmt", "2",
                   os.path.join(workdir, "rrna.cm"), fa]
            procs.append(subprocess.Popen(cmd, stdout=subprocess.DEVNULL))
            tbls.append(tbl)
        for pr in procs:
            if pr.wait() != 0:
                raise RuntimeError("cmscan failed")
        found = defaultdict(set)
        for tbl in tbls:
            with open(tbl) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.split()
                    found[f[3]].add(f[1])      # fmt 2: idx target_name accession query_name ...
        with open(cache_path, "a") as fh:
            for f in todo:
                k = key[f]
                cache[k] = ",".join(sorted(found.get(k, ())))
                fh.write("%s\t%s\n" % (k, cache[k]))
    hits = {f: set(filter(None, cache[key[f]].split(","))) for f in fam_reps}
    return {f: ",".join(sorted(hits.get(f, ()))) for f in fam_reps}


# ---------------------------------------------------------------- main
def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    R = sys.argv[1].rstrip("/")
    os.makedirs(R + "/work", exist_ok=True)

    asm_rows = []
    with open(R + "/assemblies.tsv") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                asm_rows.append((f[0], f[1]))
    n_total = len(asm_rows)

    cpr_rows = read_tsv(R + "/cpr_genomes.tsv")
    cpr = {r["genome_id"]: r for r in cpr_rows}

    genomes = read_tsv(RELEASE + "/genomes.tsv")
    rel_by_contig = {g["contig"]: g for g in genomes}
    rel_by_id = {g["genome_id"]: g for g in genomes}
    recs = defaultdict(list)
    for r in read_tsv(RELEASE + "/complete_indels_ge500bp.tsv"):
        recs[r["genome_id"]].append(r)

    def records_in(genome_id, s, e):
        out = []
        for r in recs.get(genome_id, ()):
            rs, re_ = int(r["start"]), int(r["end"])
            if overlap(s, e, rs, re_) > 0:
                out.append("%s/%s/%d-%d/AF%s" % (r["record_id"], r["type"], rs, re_, r["af"] or "NA"))
        return ";".join(out)

    # ---- which PAF files are done
    done = []
    for i, (sample, asm) in enumerate(asm_rows, 1):
        for p in sorted(glob.glob("%s/paf/%03d.*.paf" % (R, i))):
            if os.path.exists(p + ".done"):
                done.append((i, sample, asm, p))
    n_done = len(done)
    print("PAF files done: %d / %d" % (n_done, n_total))

    # ---- per assembly: alignments, GTDB
    alns_by_asm = {}
    gtdb_info = []
    contig_gtdb = {}      # (asm index, contig) -> classification or None
    for i, sample, asm, p in done:
        alns = [a for a in read_paf(p)]
        alns_by_asm[i] = alns
        files = gtdb_files(sample, asm)
        table = {}
        for f in files:
            for k, v in load_gtdb(f).items():
                table.setdefault(k, v)
        aligned = {a["q"] for a in alns}
        matched = sum(1 for c in aligned if c in table)
        gtdb_info.append(dict(index=i, sample=sample, assembly=asm, n_tables=len(files),
                              tables=",".join(files), n_aligned_contigs=len(aligned), n_in_gtdb=matched))
        for c in aligned:
            contig_gtdb[(i, c)] = table.get(c)

    with open(R + "/assembly_gtdb.tsv", "w") as fh:
        cols = ["index", "sample", "assembly", "n_tables", "n_aligned_contigs", "n_in_gtdb", "tables"]
        fh.write("\t".join(cols) + "\n")
        for g in gtdb_info:
            fh.write("\t".join(str(g[c]) for c in cols) + "\n")
    no_gtdb = [g for g in gtdb_info if g["n_tables"] == 0]
    zero_match = [g for g in gtdb_info if g["n_tables"] > 0 and g["n_aligned_contigs"] > 0 and g["n_in_gtdb"] == 0]

    # ---- classify contigs, build blocks
    block_rows = []
    class_counts = Counter()   # (class, reliable)
    cpr_contig_union = {}
    contig_meta = {}           # (asm i, contig) -> dict
    for i, sample, asm, p in done:
        alns = alns_by_asm[i]
        bycontig = defaultdict(list)
        for a in alns:
            if a["matches"] / a["cols"] >= MIN_ID:
                bycontig[a["q"]].append(a)
        for q, lst in bycontig.items():
            qlen = lst[0]["qlen"]
            union = union_len([(a["qs"], a["qe"]) for a in lst])
            rel = rel_by_contig.get(q)
            gt = contig_gtdb.get((i, q))
            ph = phylum_of(gt)
            circ = q.endswith("_C")
            # self = a CPR genome of the release only: a complete NON-CPR release genome is a host contig (2026-11-21:
            # the first version dropped every release genome here, i.e. the seven non-CPR genomes of F1-F8)
            if rel is not None and rel["sample"] in sample.split(",") and rel["tax_phylum"] in CPR_PHYLA:
                cls = "self"
            elif ph in CPR_PHYLA or (rel is not None and rel["tax_phylum"] in CPR_PHYLA) \
                    or union / qlen >= CPR_COVER:
                cls = "cpr"
            elif qlen - union < MIN_FLANK:
                cls = "no_flank"
            elif rel is not None and rel["tax_phylum"]:
                cls = "non_cpr"
            elif ph:
                cls = "non_cpr"
            else:
                cls = "unclassified"
            reliable = cls == "non_cpr" and (qlen >= RELIABLE_LEN or (circ and qlen >= RELIABLE_CIRC_LEN))
            full_gtdb = rel["taxonomy"] if rel is not None and rel["taxonomy"] else (gt or "")
            contig_meta[(i, q)] = dict(cls=cls, reliable=reliable, qlen=qlen, circ=circ, gtdb=full_gtdb,
                                       rel=rel, sample=sample)
            class_counts[(cls, reliable)] += 1

        for b in merge_blocks([a for a in alns if a["matches"] / a["cols"] >= 0.0]):
            if b["len"] < MIN_BLOCK or b["ident"] < MIN_ID:
                continue
            m = contig_meta.get((i, b["q"]))
            if m is None or m["cls"] in ("self", "cpr"):
                continue
            c = cpr[b["t"]]
            rel = m["rel"]
            block_rows.append(dict(
                cpr_genome=b["t"], cpr_sample=c["sample"], cpr_taxonomy=c["taxonomy"],
                cpr_start=b["ts"], cpr_end=b["te"], host_contig=b["q"], host_sample=m["sample"],
                host_start=b["qs"], host_end=b["qe"], strand=b["strand"], block_len=b["len"],
                identity=round(b["ident"], 4), host_contig_len=m["qlen"], circular="yes" if m["circ"] else "no",
                reliable="yes" if m["reliable"] else "no", host_class=m["cls"], host_gtdb=m["gtdb"],
                host_release_genome_id=rel["genome_id"] if rel else "",
                same_sample="yes" if c["sample"] in m["sample"].split(",") else "no",
                n_alignments=b["n_aln"],
                cpr_records=records_in(b["t"], b["ts"], b["te"]),
                host_records=records_in(rel["genome_id"], b["qs"], b["qe"]) if rel else "",
                _asm=i))

    # ---- families
    n = len(block_rows)
    dsu = DSU(n)
    by_cpr = defaultdict(list)
    by_host = defaultdict(list)
    for k, b in enumerate(block_rows):
        by_cpr[b["cpr_genome"]].append(k)
        by_host[(b["_asm"], b["host_contig"])].append(k)

    def likewise(a0, a1, b0, b1):
        return overlap(a0, a1, b0, b1) >= 0.5 * min(a1 - a0 + 1, b1 - b0 + 1)

    for ks in by_cpr.values():
        for x in range(len(ks)):
            for y in range(x + 1, len(ks)):
                a, b = block_rows[ks[x]], block_rows[ks[y]]
                if likewise(a["cpr_start"], a["cpr_end"], b["cpr_start"], b["cpr_end"]):
                    dsu.union(ks[x], ks[y])
    for ks in by_host.values():
        for x in range(len(ks)):
            for y in range(x + 1, len(ks)):
                a, b = block_rows[ks[x]], block_rows[ks[y]]
                if likewise(a["host_start"], a["host_end"], b["host_start"], b["host_end"]):
                    dsu.union(ks[x], ks[y])
    comps = defaultdict(list)
    for k in range(n):
        comps[dsu.find(k)].append(k)
    ordered = sorted(comps.values(),
                     key=lambda ks: -max(block_rows[k]["identity"] * block_rows[k]["block_len"] for k in ks))
    fam_members = {}
    for j, ks in enumerate(ordered, 1):
        fid = "H%03d" % j
        fam_members[fid] = ks
        for k in ks:
            block_rows[k]["family"] = fid

    # ---- rRNA on the CPR side of one representative block per family
    cpr_fa_cache = {}
    fam_reps = {}
    for fid, ks in fam_members.items():
        rep = max((block_rows[k] for k in ks), key=lambda b: b["identity"] * b["block_len"])
        g = rep["cpr_genome"]
        if g not in cpr_fa_cache:
            cpr_fa_cache[g] = read_fasta(cpr[g]["fasta"])
        seqs = cpr_fa_cache[g]
        seq = seqs.get(cpr[g]["contig"]) or next(iter(seqs.values()))
        fam_reps[fid] = (g, seq[rep["cpr_start"] - 1:rep["cpr_end"]])
    rrna = run_rrna(fam_reps, R + "/work") if fam_reps else {}
    for b in block_rows:
        b["rrna"] = ""
    for fid, ks in fam_members.items():
        rep = max(ks, key=lambda k: block_rows[k]["identity"] * block_rows[k]["block_len"])
        block_rows[rep]["rrna"] = rrna.get(fid, "")

    # ---- known families F1-F8
    known = []
    for r in read_tsv(OLD_TSV):
        known.append((r["family"], r["CPR_genome"], int(r["CPR_start"]), int(r["CPR_end"])))

    def known_of(ks):
        out = set()
        for k in ks:
            b = block_rows[k]
            for f, g, s, e in known:
                if g == b["cpr_genome"] and likewise(s, e, b["cpr_start"], b["cpr_end"]):
                    out.add(f)
        return ",".join(sorted(out))

    # ---- write blocks.tsv
    bcols = ["family", "cpr_genome", "cpr_sample", "cpr_taxonomy", "cpr_start", "cpr_end", "host_contig",
             "host_sample", "host_start", "host_end", "strand", "block_len", "identity", "host_contig_len",
             "circular", "reliable", "host_class", "host_gtdb", "host_release_genome_id", "same_sample",
             "n_alignments", "cpr_records", "host_records", "rrna"]
    block_rows.sort(key=lambda b: (b["family"], -b["identity"] * b["block_len"]))
    with open(R + "/blocks.tsv", "w") as fh:
        fh.write("\t".join(bcols) + "\n")
        for b in block_rows:
            fh.write("\t".join(str(b[c]) for c in bcols) + "\n")

    # ---- families.tsv
    def tax_label(b):
        g = b["host_gtdb"]
        return rank_name(g, "g__") or lowest_named(g) or "unclassified"

    def cpr_class(b):
        return rank_name(b["cpr_taxonomy"], "c__") or "NA"

    def counts(vals):
        return ";".join("%s:%d" % kv for kv in Counter(vals).most_common())

    fam_rows = []
    for fid, ks in fam_members.items():
        bs = [block_rows[k] for k in ks]
        nonc = [b for b in bs if b["host_class"] == "non_cpr"]
        fam_rows.append(dict(
            family=fid, n_blocks=len(bs),
            cpr_genomes=counts(b["cpr_genome"] for b in bs),
            cpr_classes=counts(cpr_class(b) for b in bs),
            host_classes=counts(b["host_class"] for b in bs),
            host_phyla=counts(phylum_of(b["host_gtdb"]) or "NA" for b in bs),
            host_classes_gtdb=counts((rank_name(b["host_gtdb"], "c__") or "NA") for b in bs),
            host_genera=counts(tax_label(b) for b in bs),
            max_identity=max(b["identity"] for b in bs), max_len=max(b["block_len"] for b in bs),
            n_same_sample=sum(1 for b in bs if b["same_sample"] == "yes"),
            n_reliable_nonCPR_contigs=len({(b["_asm"], b["host_contig"]) for b in nonc if b["reliable"] == "yes"}),
            n_nonCPR_blocks=len(nonc),
            rrna=",".join(sorted({b["rrna"] for b in bs if b["rrna"]})),
            known_family=known_of(ks)))
    fcols = ["family", "n_blocks", "cpr_genomes", "cpr_classes", "host_classes", "host_phyla", "host_classes_gtdb",
             "host_genera", "max_identity", "max_len", "n_same_sample", "n_reliable_nonCPR_contigs",
             "n_nonCPR_blocks", "rrna", "known_family"]
    with open(R + "/families.tsv", "w") as fh:
        fh.write("\t".join(fcols) + "\n")
        for r in fam_rows:
            fh.write("\t".join(str(r[c]) for c in fcols) + "\n")

    # ---- host_pairs.tsv (non_cpr blocks only)
    pairs = defaultdict(list)
    for b in block_rows:
        if b["host_class"] == "non_cpr":
            pairs[(b["cpr_genome"], tax_label(b), phylum_of(b["host_gtdb"]) or "NA")].append(b)
    prows = []
    for (g, tax, ph), bs in pairs.items():
        prows.append(dict(
            cpr_genome=g, cpr_taxonomy=cpr[g]["taxonomy"], host_taxon=tax, host_phylum=ph,
            n_families=len({b["family"] for b in bs}), n_blocks=len(bs),
            shared_bp=sum(b["block_len"] for b in bs), max_identity=max(b["identity"] for b in bs),
            same_sample="yes" if any(b["same_sample"] == "yes" for b in bs) else "no",
            reliable="yes" if any(b["reliable"] == "yes" for b in bs) else "no",
            host_contigs=";".join(sorted({b["host_contig"] for b in bs}))))
    prows.sort(key=lambda r: (r["reliable"] != "yes", -r["shared_bp"]))
    pcols = ["cpr_genome", "cpr_taxonomy", "host_taxon", "host_phylum", "n_families", "n_blocks", "shared_bp",
             "max_identity", "same_sample", "reliable", "host_contigs"]
    with open(R + "/host_pairs.tsv", "w") as fh:
        fh.write("\t".join(pcols) + "\n")
        for r in prows:
            fh.write("\t".join(str(r[c]) for c in pcols) + "\n")

    # ---- contig_class_counts.tsv
    with open(R + "/contig_class_counts.tsv", "w") as fh:
        fh.write("host_class\treliable\tn_contigs\n")
        for (cls, rel), v in sorted(class_counts.items()):
            fh.write("%s\t%s\t%d\n" % (cls, "yes" if rel else "no", v))

    write_report(R, n_done, n_total, done, no_gtdb, zero_match, class_counts, block_rows, fam_rows, prows, fam_members)
    print("blocks %d, families %d, host pairs %d" % (len(block_rows), len(fam_rows), len(prows)))


# ---------------------------------------------------------------- report
def top(field, k=3):
    """Shorten a 'name:count;name:count' field to the k most frequent names plus the number of distinct ones."""
    items = [x for x in field.split(";") if x]
    if len(items) <= k:
        return ";".join(items)
    return "%s (+%d more, %d distinct)" % (";".join(items[:k]), len(items) - k, len(items))


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def write_report(R, n_done, n_total, done, no_gtdb, zero_match, class_counts, blocks, fams, prows, fam_members):
    partial = n_done < n_total
    cls_tot = Counter()
    for (c, rel), v in class_counts.items():
        cls_tot[c] += v
    L = []
    L.append("# CPR host screen: blocks shared between CPR genomes and contigs of all source assemblies")
    L.append("")
    if partial:
        L.append("**PARTIAL: %d of %d PAF files done at generation time.** All numbers below cover only those "
                 "samples; rerun `python bench/cpr_host_screen.py %s` after the mapping finishes." % (n_done, n_total, R))
    else:
        L.append("Complete: %d of %d PAF files." % (n_done, n_total))
    L.append("")
    L.append("Run dir: %s. Tables: blocks.tsv, families.tsv, host_pairs.tsv, contig_class_counts.tsv, "
             "assembly_gtdb.tsv. Generated by /home/shuaiw/Finddel/bench/cpr_host_screen.py. "
             "All coordinates 1-based closed." % R)
    L.append("")
    L.append("## Method and limits")
    L.append("")
    L.append("- Every contig of each source assembly was mapped with minimap2 -cx asm20 -N 50 against the 190 CPR "
             "genomes; alignments with >= 1000 alignment columns were kept. Alignments of one (contig, CPR genome, "
             "strand) less than 2 kb apart on both sequences were merged into a block; identity = sum matches / sum "
             "columns. Blocks >= 1 kb and >= 85 %% identity are kept. The asm20 preset has a floor of roughly 80-85 %% "
             "identity, so divergent homologs are not seen.")
    L.append("- Contig classes, in order: self (the contig is a CPR genome of the release in the same sample), cpr "
             "(GTDB phylum Patescibacteriota / Patescibacteria, or the union of its alignments to CPR genomes at "
             ">= 85 %% identity covers >= 50 %% of its length: a strain of a CPR genome), no_flank (contig length minus "
             "aligned union < 5 kb: no host information), non_cpr (GTDB phylum not CPR; reliable = length >= 300 kb, or "
             "circular `_C` and >= 200 kb), unclassified (no GTDB phylum). The taxonomy of a release genome wins over "
             "the per-contig table.")
    L.append("- Per-contig GTDB-Tk needs marker genes, so short contigs are mostly unclassified; a non_cpr call on a "
             "short contig is weak, hence the reliable flag. Contigs absent from every GTDB table of their assembly "
             "are unclassified.")
    L.append("- A shared block shows gene flow (phage, plasmid, IS, integrative element, or a transfer) and is only "
             "indirect evidence for a host. Block boundaries are not verified by reads yet. Families group blocks whose "
             "CPR intervals (same CPR genome) or host intervals (same contig) overlap by >= 50 %% of the shorter, "
             "transitively. Class counts count contigs with at least one alignment >= 1 kb and >= 85 %% identity.")
    L.append("- rRNA: Infernal cmscan, Rfam rRNA models, GA cutoff, on the CPR-side sequence of the best block of each "
             "family; rRNA-only families are flagged, not removed.")
    L.append("")
    L.append("## Counts")
    L.append("")
    L.append("PAF files done: %d / %d." % (n_done, n_total))
    L.append("")
    L.append(md_table(["host_class", "reliable", "contigs"],
                      [(c, "yes" if r else "no", v) for (c, r), v in sorted(class_counts.items())]))
    L.append("")
    nb = Counter(b["host_class"] for b in blocks)
    L.append("Blocks (>= 1 kb, >= 85 %% identity) with a non-dropped host contig: %d (%s). Families: %d; families with "
             "at least one non_cpr block: %d; with a reliable non_cpr contig: %d." % (
                 len(blocks), ", ".join("%s %d" % kv for kv in sorted(nb.items())), len(fams),
                 sum(1 for f in fams if f["n_nonCPR_blocks"] > 0),
                 sum(1 for f in fams if f["n_reliable_nonCPR_contigs"] > 0)))
    L.append("")
    L.append("Assemblies done with no GTDB table (host contigs unclassified): %s." % (
        ", ".join("%03d %s" % (g["index"], g["sample"]) for g in no_gtdb) or "none"))
    L.append("")
    L.append("Assemblies with a table but none of their aligned contigs in it (name mismatch or other assembly): %s." % (
        ", ".join("%03d %s" % (g["index"], g["sample"]) for g in zero_match) or "none"))
    L.append("")
    L.append("## Families with a non-CPR host (reliable first)")
    L.append("")
    sel = [f for f in fams if f["n_nonCPR_blocks"] > 0]
    sel.sort(key=lambda f: (f["n_reliable_nonCPR_contigs"] == 0, -float(f["max_identity"]) * int(f["max_len"])))
    rows = []
    for f in sel:
        nonc = Counter()
        for k in fam_members[f["family"]]:
            b = blocks[k]
            if b["host_class"] == "non_cpr":
                nonc[(phylum_of(b["host_gtdb"]) or "NA") + "/" + (rank_name(b["host_gtdb"], "g__") or lowest_named(b["host_gtdb"]) or "NA")] += 1
        rows.append((f["family"], f["n_blocks"], top(f["cpr_genomes"]), top(f["cpr_classes"]),
                     top(";".join("%s:%d" % kv for kv in nonc.most_common()), 4),
                     f["max_identity"], f["max_len"], f["n_same_sample"],
                     f["n_reliable_nonCPR_contigs"], f["rrna"] or "-", f["known_family"] or "new"))
    L.append("Lists are shortened (full lists in families.tsv); host column = non_cpr blocks only, phylum/genus:blocks. "
             "Large families with hundreds of blocks are repeat or IS families that chain many genomes together "
             "through transitive grouping.")
    L.append("")
    L.append(md_table(["family", "blocks", "CPR genomes", "CPR classes", "non_cpr host phylum/genus",
                       "max id", "max bp", "same-sample blocks", "reliable contigs", "rRNA", "known (F1-F8)"], rows))
    L.append("")
    new = [f["family"] for f in sel if not f["known_family"]]
    old = sorted({f["known_family"] for f in sel if f["known_family"]})
    L.append("Families with a non_cpr host that overlap a known family of 2026-11-16 (%s): %d. New: %d (%s)." % (
        ", ".join(old) or "none", len(sel) - len(new), len(new), ", ".join(new) or "none"))
    L.append("")
    L.append("## CPR genome to candidate partner taxon (non_cpr blocks)")
    L.append("")
    L.append(md_table(["CPR genome", "CPR class", "host taxon", "host phylum", "families", "blocks", "shared bp",
                       "max id", "same sample", "reliable", "host contigs"],
                      [(r["cpr_genome"], rank_name(r["cpr_taxonomy"], "c__") or "NA", r["host_taxon"], r["host_phylum"],
                        r["n_families"], r["n_blocks"], r["shared_bp"], r["max_identity"], r["same_sample"],
                        r["reliable"], top(r["host_contigs"])) for r in prows]))
    L.append("")
    os.makedirs(os.path.dirname(REPORT), exist_ok=True)
    with open(REPORT, "w") as fh:
        fh.write("\n".join(L).replace("%%", "%") + "\n")


if __name__ == "__main__":
    main()
