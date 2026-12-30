"""Screen for satellite-like (parasitic) elements INSIDE phage genomes (shuai 2026-11-12; plan and numbers:
ladder/reports/phage_inside_screen_2026-11-12.md, rubric docs/DESIGN.md "Mobile elements inside phage genomes").

The 2026-11-09 screen of the phage set asked "does the InDel carry a known satellite module" (integrase + >= 2 core
markers, no virion gene in reach; a definition made for bacterial chromosomes) and found none. This one asks whether a
piece of a phage genome BEHAVES like an independent mobile element, whatever its markers. Nothing is recomputed: the
universe is <src>/elements (collect_elements.py --sets phage --all-records), <src>/hmm/pfam36.domtbl and <src>/calls.tsv.
Size is never a criterion, depth is never evidence, and no single group decides.

Evidence groups, one column group each (a gene belongs to the element when >= 90 % of it lies inside; the records
below 5 kb carry the whole genes overlapping them, so a gene cut by the record is an EDGE gene, never the element's):
  A recombinase    tyrosine / serine recombinase (bench/cpr_elements/pattern_common.classify_protein on the Pfam 36
                   names + the proMGE subfamily, db/promge/hmm/subfamilies_all.hmm --cut_ga; Xer = cellular, not
                   counted), transposase (IS family by Pfam, or bakta's product where the record was annotated: a
                   gene bakta names a transposase is one, whatever its fold; TnpB alone counts, the IS1341 type;
                   IstB_IS21 without an IstA in the element does not, it is the DnaC helicase-loader fold of a
                   phage replication module), homing endonuclease / intron domain
  B ends           direct repeat between the element's ends and its flanks (att / target-site duplication; the att
                   test fires at >= 8 bp; the whole repeat is measured, a long one = two copies of a sequence, and
                   an element that is >= 90 % repeat is a tandem copy of its flank), terminal inverted repeat, tRNA
                   within 200 bp of a boundary
  C excised form   reads over the element's circle junction (helper_evidence.circle_reads; fires at >= 2 reads, the
                   project's minimum support; elements below 500 bp are not tested). Over a direct repeat the circle
                   junction equals the reference junction, so a read must cross the whole repeat + the margin. Reads
                   of a tandem array give the same junction: the read names are kept for the read-level check.
  D second context the sample's own assembly mapped onto the elements (scripts/run_phage_inside_screen_slurm.sh,
                   minimap2 asm10): a hit >= 0.95 identity over >= 80 % of the element away from the record's own
                   locus; the 2 kb flanks of the hit are compared with the carrier's flanks: both alike = the same
                   site in a related genome (an allele), none alike = an independent context. Elements below 200 bp
                   are not testable.
  E content        virion genes, satellite core markers (finddel/satellite.py vocabulary, unchanged), the genome gene
                   the record sits in (from the whole-genome gene calls of phage_genome_modules.py)
Calls (first match; every counter behind a call is in the row):
  module_exchange                a virion gene inside the element
  phage_borne_element_candidate  recombinase inside, no virion gene, and >= 1 of B / C / D-independent
                                 (label satellite_like: >= 1 satellite core marker inside)
  recombinase_unproven           recombinase inside, no virion gene, none of B / C / D
  is_or_transposon               transposase inside (TIR / target-site duplication reported, not required: IS200 /
                                 IS605 / IS110 have neither)
  homing_element                 homing endonuclease / intron domain inside
  module_exchange                a REP whose two sides both hold whole genes, or a gene-carrying element found at the
                                 same site of a related contig
  no_mobility_gene               the rest
The 84 tails of LOWER_BOUND records are not candidates (a part of an insertion; the phage's integrated form shows the
host there): tails_excluded.tsv gives each tail's placement in the sample assembly.

Stages (env finddel):
  tasks     per-sample element FASTAs + context/tasks.tsv for the mapping array
  evidence  B and C per complete element -> ends.tsv, evidence/<element>/ (SLURM, -c 24)
  cluster   mmseqs easy-cluster of the complete elements (95 % identity, 80 % of both) -> clusters/clu_cluster.tsv;
            a copy without a named mobility gene takes the class of its cluster (label by_cluster:<element>)
  call      everything -> screen.tsv, tails_excluded.tsv, summary.tsv
usage: python bench/satellite_screen/phage_inside_screen.py <stage> [--src DIR] [--out DIR] [--only E1,E2] [--threads N]
"""
import argparse, collections, csv, multiprocessing, os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "cpr_elements"))
sys.path.insert(0, os.environ.get("FINDDEL_ROOT", os.path.dirname(os.path.dirname(HERE))))
import helper_evidence as HE                      # att repeats, tRNA scan, circle reads, carrier lookup
from pattern_common import classify_protein      # Pfam names -> (serine recombinase type, tyrosine, IS family)
from finddel import satellite as SAT

R = "/groups/banfield/projects/multienv/findel"
ap = argparse.ArgumentParser()
ap.add_argument("stage", choices=("tasks", "evidence", "cluster", "call"))
ap.add_argument("--src", default=f"{R}/satellites/2026-11-09/phage_all_sizes")
ap.add_argument("--out", default=f"{R}/satellites/2026-11-12_phage_inside")
ap.add_argument("--genomes", default="", help="whole-genome root of phage_genome_modules.py (default <out>/genomes)")
ap.add_argument("--only", default="", help="comma list of element ids (controls)")
ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_ON_NODE", 8)))
a = ap.parse_args()
SRC, OUT = a.src, a.out
GEN = a.genomes or f"{OUT}/genomes"
FLANK = 2000
MIN_COV, MIN_ID = 0.80, 0.95
HEG_RE = re.compile(r"^(HNH|HNH_\d+|LAGLIDADG_\d+|GIY-YIG|GIY_YIG_\d*|NUMOD\d|Hom_end|Hom_end_hint|Intein_splicing|"
                    r"Hint|Hint_2|T5orf172|Endonuclease_7|HNHc_6)$")
INTRON_RE = re.compile(r"^(GIIM|Intron_maturas2|RVT_N|Group_II_RT_mat)$")
VIRION = set(SAT.VIRION_FORBIDDEN) | {"terL"}
RVE = {"rve", "rve_2", "rve_3"}
TNPB = {"OrfB_IS605", "OrfB_Zn_ribbon", "HTH_OrfB_IS605"}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(s):
    return s.translate(COMP)[::-1]


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def write_tsv(path, rows, cols=None):
    cols = cols or (list(rows[0].keys()) if rows else [])
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def load_elements():
    els = tsv(f"{SRC}/elements/elements.tsv")
    if a.only:
        want = set(a.only.split(","))
        els = [r for r in els if r["element"] in want]
    for r in els:
        r["pos"] = int(r["pos"]); r["size"] = int(r["size"])
        r["end"] = int(r["end"]) if r["end"] else (r["pos"] + r["size"] if r["svtype"] == "DEL" else r["pos"])
        if r["svtype"] == "INS":
            r["end"] = r["pos"]
    return els


_manifest = {}


def manifest(set_name):
    """genome_id -> manifest row (ref_fa = the sample's whole assembly, contig, length) of a batch category."""
    cat = {"phage_genome": "phage"}.get(set_name, set_name)
    if cat not in _manifest:
        p = f"{R}/batch/{cat}/manifest.tsv"
        _manifest[cat] = {r["genome_id"]: r for r in tsv(p)} if os.path.exists(p) else {}
    return _manifest[cat]


# ------------------------------------------------------------------------------------------------ stage: tasks
def stage_tasks():
    os.makedirs(f"{OUT}/context", exist_ok=True)
    seqs = HE.read_fasta(f"{SRC}/elements/elements.fna")
    by = collections.defaultdict(list)
    for r in load_elements():
        m = manifest(r["set"]).get(r["genome_id"])
        if m is None:
            print("no manifest row:", r["element"], r["set"], r["genome_id"], file=sys.stderr); continue
        by[(r["sample"], m["ref_fa"])].append(r["element"])
    rows = []
    for (sample, asm), ids in sorted(by.items()):
        fa = f"{OUT}/context/{sample}.elements.fa"
        with open(fa, "w") as fh:
            for e in ids:
                fh.write(f">{e}\n{seqs[e]}\n")
        rows.append(dict(sample=sample, assembly=asm, elements_fa=fa, paf=f"{OUT}/context/{sample}.paf", n=len(ids)))
    write_tsv(f"{OUT}/context/tasks.tsv", rows)
    print(f"{len(rows)} samples, {sum(r['n'] for r in rows)} elements -> {OUT}/context/tasks.tsv")


# --------------------------------------------------------------------------------------------- stage: evidence
def tir(seq, window=60, reach=15, min_score=12):
    """terminal inverted repeat: the best ungapped local match (+1 / -2) between the element's first `window` bases
    and the reverse complement of its last ones, starting within `reach` bases of both ends. -> (length, matches)."""
    x, y = seq[:window].upper(), revcomp(seq[-window:]).upper()
    best = (0, 0, 0)
    for i0 in range(min(reach + 1, len(x))):
        for j0 in range(min(reach + 1, len(y))):
            if i0 and j0:
                continue            # every diagonal once, from its first cell inside the reach
            score = n = m = 0
            i, j = i0, j0
            while i < len(x) and j < len(y):
                if x[i] == y[j]:
                    score += 1; m += 1
                else:
                    score -= 2
                n += 1
                if score < 0:
                    break            # the repeat must start at the first cell: it sits at the element's end
                if score > best[0]:
                    best = (score, n, m)
                i += 1; j += 1
    return (best[1], best[2]) if best[0] >= min_score else (0, 0)


def prefix_repeat(x, y, reach=6000):
    """Length of the common prefix of x and y read as an alignment: an ungapped extension that stops where 5 of the
    last 20 columns mismatch, and for a long repeat with indels the mappy alignment that starts at both origins.
    (helper_evidence.att_repeats stops at 60 exact bases: enough for an att core, not for two copies of an IS.)"""
    import mappy
    x, y = x[:reach].upper(), y[:reach].upper()
    n, miss, good = min(len(x), len(y)), [], 0
    for i in range(n):
        if x[i] == y[i]:
            good = i + 1
        else:
            miss.append(i)
            if len(miss) >= 5 and miss[-5] > i - 20:
                good = miss[-5]            # the repeat ended where the mismatch cluster began
                break
    while good and miss and miss[-1] >= good:
        miss.pop()
    if good >= 100 and len(y) >= 200:
        for h in mappy.Aligner(seq=y, preset="asm20").map(x):
            if h.strand == 1 and h.q_st <= 30 and h.r_st <= 30:
                good = max(good, h.q_en)
    return good


def fetch_circ(fa, contig, start, end):
    """0-based [start, end) of a circular genome (every reference of the phage set is a circular contig)."""
    L = fa.get_reference_length(contig)
    if end - start >= L:
        return fa.fetch(contig, max(0, start), min(L, end))
    if start < 0:
        return fa.fetch(contig, L + start, L) + fa.fetch(contig, 0, end)
    if end > L:
        return fa.fetch(contig, start, L) + fa.fetch(contig, 0, end - L)
    return fa.fetch(contig, start, end)


def ev_one(r):
    import pysam
    eid, seq = r["element"], r["seq"]
    d = f"{OUT}/evidence/{eid}"
    os.makedirs(d, exist_ok=True)
    ref, bam, rec = HE.genome_of(r)
    o = dict(element=eid, end_repeat_start=0, end_repeat_end=0, repeat_long_start=0, repeat_long_end=0, tir_len=0,
             tir_matches=0, trna_in_element=0, trna_at_edge="", circle_tested=0, reads_tested=0, circle_reads=0,
             circle_read_names="", error="")
    r1 = r2 = 0
    try:
        if ref and os.path.exists(ref):
            k1, k2 = HE.att_repeats(seq, ref, r["contig"], r["pos"], r["end"], r["svtype"], mink=2)
            o["end_repeat_start"], o["end_repeat_end"] = k1, k2
            fa = pysam.FastaFile(ref)
            circ = r["contig"].endswith("_C")
            L = fa.get_reference_length(r["contig"])
            get = (lambda s, e: fetch_circ(fa, r["contig"], s, e)) if circ else \
                (lambda s, e: fa.fetch(r["contig"], max(0, min(L, s)), max(0, min(L, s), min(L, e))))
            # the whole direct repeat: element start = right flank (r1), element end = left flank (r2)
            r1 = prefix_repeat(seq, get(r["end"], r["end"] + 6000))
            r2 = prefix_repeat(seq[::-1], get(r["pos"] - 6000, r["pos"])[::-1])
            o["repeat_long_start"], o["repeat_long_end"] = r1, r2
            left, right = get(r["pos"] - 1000, r["pos"]), get(r["end"], r["end"] + 1000)
            hits = HE.trna_scan(left + seq + right, d)
            lo, hi = len(left), len(left) + len(seq)
            edge = []
            for s, e, t in hits:
                s, e = min(s, e), max(s, e)
                if s > lo and e <= hi:
                    o["trna_in_element"] += 1
                for b, side in ((lo, "start"), (hi, "end")):
                    if s - 200 <= b <= e + 200:
                        edge.append(f"{side}:{t}:{s - lo}..{e - lo}")
            o["trna_at_edge"] = ";".join(edge)
        o["tir_len"], o["tir_matches"] = tir(seq) if len(seq) >= 120 else (0, 0)
        # circle junction = element end -> element start. Where the element's start repeats the right flank over r1
        # bases (its end the left flank over r2), that junction equals the reference junction over the repeat, so a
        # read must cross the repeat plus the margin; an element that is one repeat (a tandem copy of its flank)
        # cannot be tested at all.
        margin = min(500, len(seq) // 4)
        if len(seq) >= 500 and r1 + r2 + 2 * margin <= len(seq):
            k = min(len(seq) // 2, max(2000, r1 + margin, r2 + margin))
            row = dict(r, pos=str(r["pos"]), end=str(r["end"]))
            n_src, n_circ, names = HE.circle_reads(seq, row, bam, rec, d, margin=margin, k=k,
                                                   need_left=r2 + margin, need_right=r1 + margin)
            o.update(circle_tested=1, reads_tested=n_src, circle_reads=n_circ, circle_read_names=names)
            if os.path.exists(f"{d}/reads.fa") and not n_circ:
                os.remove(f"{d}/reads.fa")      # the reads are in the BAM; kept only where a circle read was found
    except Exception as e:   # one unreadable carrier must not stop the screen; the row says so
        o["error"] = f"{type(e).__name__}: {e}"
    return o


def stage_evidence():
    HE.configure(OUT, threads=1)
    seqs = HE.read_fasta(f"{SRC}/elements/elements.fna")
    els = [dict(r, seq=seqs[r["element"]]) for r in load_elements() if r["flag"] not in ("partial_tail", "rep_ref_side")]
    os.makedirs(f"{OUT}/evidence", exist_ok=True)
    with multiprocessing.Pool(a.threads) as pool:
        rows = []
        for i, o in enumerate(pool.imap_unordered(ev_one, els, chunksize=4), 1):
            rows.append(o)
            if i % 100 == 0:
                print(f"{i} / {len(els)} elements", file=sys.stderr, flush=True)
    rows.sort(key=lambda o: o["element"])
    write_tsv(f"{OUT}/ends.tsv", rows)
    print(f"{len(rows)} elements -> {OUT}/ends.tsv; errors {sum(1 for o in rows if o['error'])}")


# ---------------------------------------------------------------------------------------------- stage: cluster
def stage_cluster():
    """mmseqs easy-cluster of the complete elements, collect_elements.py's parameters (95 % identity, 80 % coverage
    of both sequences): `--all-records` left every phage row its own cluster. One element recorded from two genomes
    (an INS here, a DEL there) can carry an intact gene in one copy and a fragmented one in the other; the call
    stage gives such a copy the class of its cluster."""
    d = f"{OUT}/clusters"
    os.makedirs(d, exist_ok=True)
    seqs = HE.read_fasta(f"{SRC}/elements/elements.fna")
    with open(f"{d}/complete.fna", "w") as fh:
        for r in load_elements():
            if r["flag"] not in ("partial_tail", "rep_ref_side"):
                fh.write(f">{r['element']}\n{seqs[r['element']]}\n")
    subprocess.run(f"/shared/software/bin/mmseqs easy-cluster {d}/complete.fna {d}/clu {d}/tmp --min-seq-id 0.95 -c 0.8 "
                   f"--cov-mode 0 --threads {a.threads} > {d}/mmseqs.log 2>&1", shell=True, check=True)
    shutil.rmtree(f"{d}/tmp", ignore_errors=True)
    n = collections.Counter(l.split()[0] for l in open(f"{d}/clu_cluster.tsv"))
    print(f"{sum(n.values())} elements in {len(n)} clusters, {sum(1 for v in n.values() if v > 1)} with > 1 member")


# ------------------------------------------------------------------------------------------------- stage: call
def pfam_names(path):
    """protein -> Pfam names (GA cut-offs were applied at search)."""
    out = collections.defaultdict(list)
    if os.path.exists(path):
        for line in open(path):
            if line[0] != "#":
                f = line.split()
                if len(f) >= 22 and f[3] not in out[f[0]]:
                    out[f[0]].append(f[3])
    return out


def promge_best(path):
    """protein -> best proMGE subfamily (full-sequence score)."""
    best = {}
    if os.path.exists(path):
        for line in open(path):
            if line[0] != "#":
                f = line.split()
                if len(f) >= 22 and (f[0] not in best or float(f[7]) > best[f[0]][1]):
                    best[f[0]] = (f[3], float(f[7]))
    return {k: v[0] for k, v in best.items()}


def marker_cats(calls_row):
    """protein -> satellite-vocabulary categories, from the marker_genes column of call_satellites.py."""
    out = {}
    for item in filter(None, calls_row.get("marker_genes", "").split(";")):
        p, c = item.rsplit(":", 1)
        out[p] = set(c.split("/"))
    return out


_bakta = {}


def bakta_products(r, genes):
    """Give the context genes of an annotated record their bakta product (sv_genes.tsv of the record's annotation
    folder, coordinates on the element). A record below 5 kb carries pyrodigal context genes without a product, and
    Pfam alone does not name every transposase: bakta's IS call (ISfinder) named the IS30 and IS607 family elements
    that the Pfam GA cut-offs left unnamed, and an IS607 transposase IS a small serine recombinase, so without the
    product it reads as an integrative element. A bakta transposase no context gene overlaps is added as a gene."""
    d = r.get("annot_dir", "")
    if not d or not os.path.exists(f"{d}/sv_genes.tsv"):
        return genes
    if d not in _bakta:
        t = collections.defaultdict(list)
        for g in tsv(f"{d}/sv_genes.tsv"):
            if g["feature_type"] == "cds":
                t[g["sv_id"]].append((int(g["start"]), int(g["end"]), g["product"]))
        _bakta[d] = t
    out, used = [dict(g) for g in genes], set()
    for g in out:
        s, e = sorted((int(g["start"]), int(g["end"])))
        best = max(((min(e, be) - max(s, bs) + 1, i) for i, (bs, be, _) in enumerate(_bakta[d][r["sv_id"]])), default=(0, -1))
        if best[1] >= 0 and best[0] >= 0.5 * (e - s + 1):
            used.add(best[1])
            if not g.get("product"):
                g["product"] = _bakta[d][r["sv_id"]][best[1]][2]
    for i, (bs, be, prod) in enumerate(_bakta[d][r["sv_id"]]):
        if i not in used and re.search(r"transposase", prod, re.I):
            out.append(dict(element=r["element"], protein=f"{r['element']}_bakta{i + 1}", start=bs, end=be,
                            length_aa=(be - bs + 1) // 3, product=prod))
    return out


def gene_profile(genes, size, cats, names, promge):
    """Split an element's genes into inside (>= 90 % of the gene within 1..size) and edge, and name what they are."""
    P = dict(n_inside=0, n_edge=0, recombinase=[], transposase=[], heg=[], virion_inside=[], virion_edge=[],
             sat_core=set(), xer=[], edge_mobility=[], dnac_like=[])
    has_ista = any(set(names.get(g["protein"], [])) & RVE for g in genes)
    for g in genes:
        s, e = int(g["start"]), int(g["end"])
        s, e = min(s, e), max(s, e)
        frac = max(0, min(e, size) - max(s, 1) + 1) / (e - s + 1)
        inside = frac >= 0.9
        c = cats.get(g["protein"], set())
        nm = names.get(g["protein"], [])
        ssr, tyr, isf = classify_protein(nm, int(g["length_aa"] or 0))
        if isf == "IS21" and not has_ista:
            # IstB_IS21 is the AAA+ helper of IS21 and the fold of the DnaC helicase loader; a phage replication
            # module carries the loader. Without an IstA transposase (rve) in the element it is not an IS.
            isf = None
            P["dnac_like"].append(g["protein"])
        if isf is None and set(nm) & TNPB:
            isf = "IS200/IS605 TnpB (OrfB)"     # TnpB alone = the IS1341-type element, mobile without its own TnpA
        sub = promge.get(g["protein"], "")
        prod = g.get("product", "") or ""
        if isf is None and re.search(r"transposase|\bIS\d+", prod, re.I) and not re.search(r"integrase", prod, re.I):
            isf = re.sub(r"\s+", "_", prod)[:40]
        rec = ("LSR" if ssr and ssr.startswith("LSR") else "small_SR" if ssr else "tyr" if (tyr or "int_tyr" in c) else
               "ser" if "int_ser" in c else "")
        heg = [n for n in nm if HEG_RE.match(n) or INTRON_RE.match(n)]
        vir = sorted(c & VIRION)
        if not inside:
            P["n_edge"] += 1
            if vir:
                P["virion_edge"].append(f"{g['protein']}:{'/'.join(vir)}")
            if rec or isf:
                P["edge_mobility"].append(f"{g['protein']}:{rec or isf}")
            continue
        P["n_inside"] += 1
        if vir:
            P["virion_inside"].append(f"{g['protein']}:{'/'.join(vir)}")
        P["sat_core"] |= c & set(SAT.CORE)
        if rec and not isf:
            (P["xer"] if sub == "Xer" else P["recombinase"]).append(f"{g['protein']}:{rec}:{sub or '-'}")
        elif isf:
            P["transposase"].append(f"{g['protein']}:{isf}" + (f":{sub}" if sub else ""))
        if heg:
            P["heg"].append(f"{g['protein']}:{'/'.join(heg)}")
    return P


def read_paf(path):
    """element -> hits (assembly contig, contig length, strand, qs, qe, ts, te, element length, identity, coverage)."""
    out = collections.defaultdict(list)
    if not os.path.exists(path):
        return out
    for line in open(path):
        f = line.split("\t")
        qn, ql, qs, qe, st, tn, tl, ts, te, mt, bl = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[6]), \
            int(f[7]), int(f[8]), int(f[9]), int(f[10])
        out[tn].append(dict(contig=qn, clen=ql, strand=st, qs=qs, qe=qe, ts=ts, te=te, tlen=tl,
                            ident=mt / bl if bl else 0.0, cov=(te - ts) / tl))
    return out


class Assemblies:
    """flank fetch on the sample assemblies (pysam, circular `_C` contigs wrap)."""
    def __init__(self):
        self.fa = {}

    def fetch(self, asm, contig, start, end):
        import pysam
        if asm not in self.fa:
            self.fa[asm] = pysam.FastaFile(asm)
        fa = self.fa[asm]
        L = fa.get_reference_length(contig)
        if contig.endswith("_C") and L >= end - start:
            if start < 0:
                return fa.fetch(contig, L + start, L) + fa.fetch(contig, 0, max(0, end))
            if end > L:
                return fa.fetch(contig, start, L) + fa.fetch(contig, 0, end - L)
        s = max(0, min(L, start))               # a hit at the end of a linear contig has no flank beyond it
        return fa.fetch(contig, s, max(s, min(L, end)))


def flank_alike(carrier_l, carrier_r, hit_flank):
    """which carrier flank the hit's flank aligns to (>= 500 bp block): 'L', 'R', '' ; 'na' when too short to say."""
    import mappy
    if len(hit_flank) < 500:
        return "na"
    for name, ref in (("L", carrier_l), ("R", carrier_r)):
        if len(ref) < 500:
            continue
        al = mappy.Aligner(seq=ref, preset="asm20")
        if any(h.blen >= 500 for h in al.map(hit_flank)):
            return name
    return ""


def contig_kind(contig, start, end, phage_ids, virus):
    """what the place of a hit is: a genome of the phage set, a contig geNomad calls a virus as a whole, a geNomad
    provirus inside a longer contig, or anything else (a cellular contig as far as geNomad says)."""
    if contig in phage_ids:
        return "phage_set"
    if contig in virus:
        if not virus[contig]:
            return "genomad_virus"
        return "provirus" if any(s <= end and e >= start for s, e in virus[contig]) else "other"
    return "other"


def contexts(r, hits, asm, A, phage_ids, virus_ids):
    """Group D for one element: the hits away from the record's own locus, each compared with the carrier's flanks."""
    o = dict(d_testable=int(r["size"] >= 200), d_hits=0, d_same_site=0, d_one_flank=0, d_independent=0, d_unplaced=0,
             d_carrier_other=0, d_independent_kinds="", d_independent_where="", d_same_site_where="")
    good = [h for h in hits if h["cov"] >= MIN_COV and h["ident"] >= MIN_ID]
    own_ref = r["svtype"] == "DEL" or r["flag"] == "rep_ref_side"   # the element is a piece of the reference itself
    cl = A.fetch(asm, r["contig"], r["pos"] - FLANK, r["pos"])
    cr = A.fetch(asm, r["contig"], r["end"], r["end"] + FLANK)
    indep, same, kinds = [], [], collections.Counter()
    for h in good:
        if h["contig"] == r["contig"]:
            if own_ref and h["qs"] < r["end"] and h["qe"] > r["pos"]:
                continue                                           # the record's own locus
            o["d_carrier_other"] += 1
        if h["strand"] == "+":
            s0, e0 = h["qs"] - h["ts"], h["qe"] + (h["tlen"] - h["te"])
            hl, hr = A.fetch(asm, h["contig"], s0 - FLANK, s0), A.fetch(asm, h["contig"], e0, e0 + FLANK)
        else:
            s0, e0 = h["qs"] - (h["tlen"] - h["te"]), h["qe"] + h["ts"]
            hl, hr = revcomp(A.fetch(asm, h["contig"], e0, e0 + FLANK)), revcomp(A.fetch(asm, h["contig"], s0 - FLANK, s0))
        ml, mr = flank_alike(cl, cr, hl), flank_alike(cl, cr, hr)
        kind = contig_kind(h["contig"], s0 + 1, e0, phage_ids, virus_ids)
        where = f"{h['contig']}:{s0 + 1}-{e0}({h['strand']},{h['ident']:.3f},{kind},{h['clen']}bp)"
        o["d_hits"] += 1
        got = [m for m in (ml, mr) if m in ("L", "R")]
        if len(got) == 2 and ml != mr:
            o["d_same_site"] += 1; same.append(where)
        elif got:
            o["d_one_flank"] += 1
        elif "na" in (ml, mr):
            o["d_unplaced"] += 1                                   # the hit sits at a contig end: flanks unknown
        else:
            o["d_independent"] += 1; indep.append(where); kinds[kind] += 1
    o["d_independent_kinds"] = ";".join(f"{k}:{v}" for k, v in sorted(kinds.items()))
    o["d_independent_where"] = ";".join(indep[:8]) + (f";+{len(indep) - 8}" if len(indep) > 8 else "")
    o["d_same_site_where"] = ";".join(same[:5]) + (f";+{len(same) - 5}" if len(same) > 5 else "")
    return o


def site_genes(r, ggenes, gnames, gcats):
    """the genome gene the record sits in (INS) or cuts at its ends (DEL / REP), from the whole-genome gene calls."""
    out = []
    for g in ggenes:
        s, e = int(g["start"]), int(g["end"])
        s, e = min(s, e), max(s, e)
        cut = (s <= r["pos"] and e >= r["pos"] + 1) if r["svtype"] == "INS" else \
            ((s <= r["pos"] < e) or (s <= r["end"] < e))       # the gene crosses a boundary of the interval
        if cut:
            lab = "/".join(sorted(gcats.get(g["protein"], set()))) or "/".join(gnames.get(g["protein"], [])[:3]) or "no_pfam"
            out.append(f"{g['protein']}:{s}-{e}:{lab}")
    return ";".join(out) if out else "intergenic"


def stage_call():
    els = load_elements()
    calls = {r["element"]: r for r in tsv(f"{SRC}/calls.tsv")}
    prots = collections.defaultdict(list)
    for g in tsv(f"{SRC}/elements/proteins.tsv"):
        prots[g["element"]].append(g)
    names = pfam_names(f"{SRC}/hmm/pfam36.domtbl")
    promge = promge_best(f"{OUT}/promge.domtbl")
    ends = {o["element"]: o for o in tsv(f"{OUT}/ends.tsv")} if os.path.exists(f"{OUT}/ends.tsv") else {}
    phage_ids = set(manifest("phage"))
    tasks = {t["sample"]: t for t in tsv(f"{OUT}/context/tasks.tsv")}
    paf, virus = {}, {}
    A = Assemblies()
    # whole-genome gene calls (Part B) for the site gene
    ggenes, gnames, gcats = collections.defaultdict(list), {}, {}
    if os.path.exists(f"{GEN}/elements/proteins.tsv"):
        gid_of = {r["element"]: r["genome_id"] for r in tsv(f"{GEN}/elements/elements.tsv")}
        for g in tsv(f"{GEN}/elements/proteins.tsv"):
            ggenes[gid_of[g["element"]]].append(g)
        gnames = pfam_names(f"{GEN}/hmm/pfam36.domtbl")
        if os.path.exists(f"{GEN}/calls.tsv"):
            for c in tsv(f"{GEN}/calls.tsv"):
                gcats.update(marker_cats(c))
    ref_side = {r["sv_id"][:-4]: r for r in els if r["flag"] == "rep_ref_side"}   # keyed by (genome, sv_id) below
    ref_side = {(r["genome_id"], r["sv_id"][:-4]): r for r in els if r["flag"] == "rep_ref_side"}
    rows, tails = [], []
    for r in els:
        eid, sample = r["element"], r["sample"]
        if sample not in paf:
            paf[sample] = read_paf(tasks[sample]["paf"]) if sample in tasks else {}
            vs = f"/home/shuaiw/borg/paper/run2/{sample}/Genomad/{sample}.hifiasm.p_ctg.rename_summary/{sample}.hifiasm.p_ctg.rename_virus_summary.tsv"
            virus[sample] = collections.defaultdict(list)       # contig -> [] (a virus contig) or provirus intervals
            for x in (tsv(vs) if os.path.exists(vs) else []):
                c, _, pro = x["seq_name"].partition("|provirus_")
                if pro:
                    virus[sample][c].append(tuple(int(v) for v in pro.split("_")[:2]))
                else:
                    virus[sample][c] = virus[sample].get(c, [])
        asm = manifest(r["set"])[r["genome_id"]]["ref_fa"]
        hits = paf[sample].get(eid, [])
        if r["flag"] == "partial_tail":
            away = [h for h in hits if h["contig"] != r["contig"]]
            best = max(away, key=lambda h: (h["cov"] * h["ident"]), default=None)
            full = best is not None and best["cov"] >= MIN_COV and best["ident"] >= 0.99
            kind = "" if best is None else contig_kind(best["contig"], best["qs"] + 1, best["qe"], phage_ids, virus[sample])
            tails.append(dict(element=eid, genome_id=r["genome_id"], sample=sample, sv_id=r["sv_id"], size=r["size"],
                              filter=r["filter"], af=r["af"], n_hits=len(hits),
                              best_contig=best["contig"] if best else "", best_contig_len=best["clen"] if best else "",
                              best_cov=f"{best['cov']:.3f}" if best else "", best_identity=f"{best['ident']:.4f}" if best else "",
                              best_contig_kind=kind,
                              placement=("another contig of the assembly over its length" if full else
                                         "no full-length placement on another contig"),
                              reason="tail of a LOWER_BOUND record: a part of an insertion, not an element"))
            continue
        if r["flag"] == "rep_ref_side":
            continue
        P = gene_profile(bakta_products(r, prots[eid]), r["size"], marker_cats(calls[eid]), names, promge)
        o = dict(element=eid, genome_id=r["genome_id"], sample=sample, sv_id=r["sv_id"], svtype=r["svtype"],
                 contig=r["contig"], pos=r["pos"], end=r["end"], size=r["size"], af=r["af"], support=r["support"],
                 filter=r["filter"], sv_class=r["sv_class"], genome_len=manifest(r["set"])[r["genome_id"]]["length"],
                 n_genes_inside=P["n_inside"], n_genes_edge=P["n_edge"], recombinase=";".join(P["recombinase"]),
                 xer=";".join(P["xer"]), transposase=";".join(P["transposase"]), heg=";".join(P["heg"]),
                 virion_inside=";".join(P["virion_inside"]), virion_edge=";".join(P["virion_edge"]),
                 edge_mobility=";".join(P["edge_mobility"]), sat_core_inside=";".join(sorted(P["sat_core"])),
                 dnac_like=";".join(P["dnac_like"]))
        rs = ref_side.get((r["genome_id"], r["sv_id"]))
        if rs is not None:
            Pr = gene_profile(prots[rs["element"]], rs["size"], marker_cats(calls[rs["element"]]), names, promge)
            o.update(ref_side_size=rs["size"], ref_side_genes_inside=Pr["n_inside"],
                     ref_side_content=";".join(Pr["recombinase"] + Pr["transposase"] + Pr["heg"] + Pr["virion_inside"]))
        else:
            o.update(ref_side_size="", ref_side_genes_inside="", ref_side_content="")
        e = ends.get(eid, {})
        for k in ("end_repeat_start", "end_repeat_end", "repeat_long_start", "repeat_long_end", "tir_len", "tir_matches", "trna_in_element", "trna_at_edge",
                  "circle_tested", "reads_tested", "circle_reads", "circle_read_names"):
            o[k] = e.get(k, "")
        o.update(contexts(r, hits, asm, A, phage_ids, virus[sample]))
        o["site_genes"] = site_genes(r, ggenes.get(r["genome_id"], []), gnames, gcats) if ggenes else ""
        rep = max(int(o[k] or 0) for k in ("end_repeat_start", "end_repeat_end", "repeat_long_start", "repeat_long_end"))
        o["end_repeat_bp"] = rep
        o["tandem_copy_of_flank"] = int(rep >= 0.9 * r["size"])   # an INS that repeats its flank: a duplication
        fired = [n for n, ok in (("B_repeat", rep >= 8), ("B_tRNA", bool(o["trna_at_edge"])),
                                 ("C_circle", int(o["circle_reads"] or 0) >= 2), ("D_independent", o["d_independent"] >= 1)) if ok]
        o["support_groups"] = ";".join(fired)
        label = ""
        if P["virion_inside"]:
            call, why = "module_exchange", "virion gene(s) inside the element"
            label = "recombinase_with_virion_genes" if P["recombinase"] else ""   # kept visible: read with the candidates
        elif P["recombinase"]:
            call = "phage_borne_element_candidate" if fired else "recombinase_unproven"
            why = "recombinase inside, no virion gene" + (", " + " + ".join(fired) if fired else ", no end / circle / second-context evidence")
            label = "satellite_like" if P["sat_core"] else ""
        elif P["transposase"]:
            call, why = "is_or_transposon", "transposase inside"
        elif P["heg"]:
            call, why = "homing_element", "homing endonuclease / intron domain inside"
        elif r["svtype"] == "REP" and P["n_inside"] >= 1 and int(o["ref_side_genes_inside"] or 0) >= 1:
            call, why = "module_exchange", "REP: whole genes on both sides"
        elif P["n_inside"] >= 1 and o["d_same_site"] >= 1:
            call, why = "module_exchange", "gene-carrying element at the same site of a related contig"
        else:
            call, why = "no_mobility_gene", ""
        o.update(call=call, label=label, reason=why)
        rows.append(o)
    # one element, one class: a copy without a named mobility gene takes the class of its sequence cluster
    rep = {}
    if os.path.exists(f"{OUT}/clusters/clu_cluster.tsv"):
        rep = {m: c for c, m in (l.split() for l in open(f"{OUT}/clusters/clu_cluster.tsv"))}
    members = collections.defaultdict(list)
    for o in rows:
        o["cluster"] = rep.get(o["element"], o["element"])
        members[o["cluster"]].append(o)
    rank = ["phage_borne_element_candidate", "recombinase_unproven", "is_or_transposon", "homing_element"]
    for o in rows:
        mem = members[o["cluster"]]
        o["cluster_size"] = len(mem)
        o["cluster_genomes"] = len({m["genome_id"] for m in mem})
        o["call_own"] = o["call"]
    for o in rows:
        if o["call_own"] == "no_mobility_gene" or (o["call_own"] == "module_exchange" and not o["virion_inside"]):
            named = sorted((m for m in members[o["cluster"]] if m["call_own"] in rank), key=lambda m: rank.index(m["call_own"]))
            if named:
                o["call"] = named[0]["call_own"]
                o["label"] = f"by_cluster:{named[0]['element']}"
                o["reason"] = f"same sequence as {named[0]['element']} ({named[0]['genome_id']} {named[0]['sv_id']}): {named[0]['reason']}"
    write_tsv(f"{OUT}/screen.tsv", rows)
    write_tsv(f"{OUT}/tails_excluded.tsv", tails)
    tab = collections.Counter((o["call"], o["svtype"]) for o in rows)
    order = ["phage_borne_element_candidate", "recombinase_unproven", "is_or_transposon", "homing_element",
             "module_exchange", "no_mobility_gene"]
    summ = [dict(call=c, INS=tab[(c, "INS")], DEL=tab[(c, "DEL")], REP=tab[(c, "REP")],
                 total=sum(tab[(c, t)] for t in ("INS", "DEL", "REP"))) for c in order]
    summ.append(dict(call="all", INS=sum(s["INS"] for s in summ), DEL=sum(s["DEL"] for s in summ),
                     REP=sum(s["REP"] for s in summ), total=len(rows)))
    write_tsv(f"{OUT}/summary.tsv", summ)
    for s in summ:
        print(f"{s['call']:32s} INS {s['INS']:4d}  DEL {s['DEL']:4d}  REP {s['REP']:4d}  total {s['total']:5d}")
    print(f"tails excluded: {len(tails)} ({sum(1 for t in tails if t['placement'].startswith('another'))} placed on another contig)")
    for o in rows:
        if o["call"] in ("phage_borne_element_candidate", "recombinase_unproven") or o["label"]:
            print(o["call"], o["label"] or "-", o["element"], o["genome_id"], o["sv_id"], o["size"], "AF", o["af"],
                  "| rec", o["recombinase"], "| core", o["sat_core_inside"] or "-", "|", o["support_groups"] or "-",
                  "| rep", o["end_repeat_start"], o["end_repeat_end"], "circle", o["circle_reads"], "indep", o["d_independent"],
                  "same", o["d_same_site"])


if __name__ == "__main__":
    {"tasks": stage_tasks, "evidence": stage_evidence, "cluster": stage_cluster, "call": stage_call}[a.stage]()
