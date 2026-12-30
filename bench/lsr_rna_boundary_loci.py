#!/usr/bin/env python
"""LSR genes at a tRNA 3' end in the CPR metatranscriptome reference MAGs (shuai 2026-11-21): loci of the question
"does RNA continue from the LSR gene across the element boundary into the tRNA antisense strand?".

Usage (env finddel; hmmsearch / aragorn from bakta_env, tRNAscan-SE from /shared/software/bin):
  python bench/lsr_rna_boundary_loci.py [--root OUT] [--threads 6]
Stages (each resumable, skipped when its output exists): 1 genes+aragorn per genome (pool), 2 hmmsearch --cut_ga of Pfam 36
Resolvase / Recombinase / Zn_ribbon_recom, 3 tRNAscan-SE -B on 3 kb windows around the 3' end of every LSR gene, 4 loci.
Genomes: the 3 digester MAGs (L/refs/kuroda_digester) + 626 NZ groundwater MAGs (L/refs/nz_groundwater/fna), L = the
loot_rna/2026-11-13 root. Gene calling = pyrodigal meta, translation table as called. LSR = Resolvase AND (Recombinase or
Zn_ribbon_recom) (same rule as bench/lsr_tail_all_hosts.py). tRNAs: aragorn -t -gcbact -w (whole genome) and tRNAscan-SE -B
(windows only; a tRNA called by either is used, tRNAscan-SE wins ties).

Definitions (all positions 1-based closed). s = +1 / -1 = strand of the LSR gene. Its 3' end E3 = gene end (+) / gene begin (-).
A tRNA on the OPPOSITE strand has its 3' end at its lowest coordinate (tRNA on -, LSR on +) or highest coordinate (tRNA
on +, LSR on -): P. The LSR READS TOWARD the tRNA 3' end when the gene begins on the element side of P and E3 lies at most
300 nt before P or past it (E3 overlapping the tRNA). Boundary b = the last base before the tRNA 3' end on the LSR side
(b = P - s). rel(x) = (x - b) * s is the coordinate along the LSR strand: rel <= 0 element side, rel 1 = first tRNA base
(its 3' end), the tRNA occupies rel 1 .. tlen (tlen = its length; its 5' end is at rel tlen). The true boundary lies in the
2..10 bp shared core, i.e. b is exact only to within that core (the tRNA 3' end as called; CCA is not part of it).
Per locus: stop codon position = rel(E3) (rel_stop_end): <= 0 `inside_element` (frame closed on the element side), 1..tlen
`inside_tRNA`, > tlen `beyond_tRNA`; `contig_end_open` when the gene is partial at its 3' end. tail_nt = max(0, rel(E3)) =
nt of the frame beyond b. open_frame = tail_nt > 0. dist_contig_end = nt between b and the contig end in the direction
beyond b; flag contig_end_lt500 if < 500. Taxonomy: NO GTDB on disk; NCBI organism name of the assembly report
(refs/*/assemblies.tsv), class `Patescibacteria` by a fixed list of CPR candidate-phylum names (CPR_NAMES), `unresolved`
for a generic "bacterium" name, else `other`; the 33 LOOT-carrier genomes (study annot/loot_loci.tsv) are flagged baited
(only these are unbiased in the existing groundwater BAMs).
Controls (written alongside, same rule): every NON-LSR gene of a locus genome whose 3' end is convergent with an aragorn
tRNA (control_genes.tsv; kind `nonLSR_at_tRNA`) and every LSR gene of a locus genome with no convergent tRNA
(kind `LSR_not_at_tRNA`, b = rel 0 = its own 3' end E3, no tRNA: tlen 0).
Outputs in OUT: loci.tsv, controls.tsv, genes_locus_genomes.tsv (every gene of the locus genomes, for the quant script),
genomes.tsv (taxonomy + flags), per_genome/, lsr_genes.tsv (all LSR genes).
"""
import argparse
import collections
import csv
import gzip
import os
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

L = "/groups/banfield/projects/multienv/findel/loot_rna/2026-11-13"
OUTDEF = "/groups/banfield/projects/multienv/findel/lsr_rna_boundary/2026-11-21"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
BAKTA = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
TRNASCAN = "/shared/software/bin/tRNAscan-SE"
FINDDEL_BIN = "/home/shuaiw/miniconda3/envs/finddel/bin"
LSR_DOMS = ("Resolvase", "Recombinase", "Zn_ribbon_recom")
MAXD = 300
WIN = 1500                      # tRNAscan-SE window: E3 -1500 .. E3 +1500
COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
CPR_NAMES = ("Nomurabacteria Uhrbacteria Magasanikiibacteriota Harrisonbacteria Zambryskiibacteriota Kaiserbacteria "
             "Doudnaibacteriota Tayloriibacteriota Levyibacteriota Gottesmanbacteria Peribacteria Moraniibacteriota "
             "Liptonbacteria Woesebacteria Sungiibacteriota Staskawiczbacteria Peregrinibacteria Giovannonibacteria "
             "Falkowiibacteriota Parcubacteria Collierbacteria Yanofskyibacteriota Wolfebacteria Vogelbacteria "
             "Shapirobacteria Microgenomates Lindowiibacteriota Jacksonbacteria Coatesiibacteriota Berkelbacteria "
             "Adlerbacteria Microsyncoccus Minisyncoccus Yanofskyibacterium Saccharibacteria Gracilibacteria "
             "Absconditabacteria Patescibacteria Parcubacteria Doudnabacteria Roizmanbacteria Daviesbacteria").split()


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    d, k = {}, None
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                k = line[1:].split()[0]
                d[k] = []
            elif k:
                d[k].append(line.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def catalog():
    """[(study, genome, fasta, organism)]"""
    out = []
    org = {}
    for ln in open(f"{L}/refs/kuroda_digester/assemblies.tsv"):
        f = ln.rstrip("\n").split("\t")
        org[f[1]] = f[2]
    for g in sorted(org):
        fa = [p for p in os.listdir(f"{L}/refs/kuroda_digester") if p.startswith(g) and p.endswith("genomic.fna")][0]
        out.append(("digester", g, f"{L}/refs/kuroda_digester/{fa}", org[g]))
    # the complete genome of Minisyncoccus archaeiphilus PMX.108 (cultured with the digester MAGs; 99.0 % identical to the MAG
    # GCA_036987175.1 over 1.33 of 1.54 Mb): the digester reads are mapped to it IN PLACE of that MAG (two copies in one
    # index would give every read MAPQ 0)
    out.append(("digester", "GCF_047159735.1",
                "/groups/banfield/projects/multienv/findel/known_cpr_hosts/2026-11-21/genomes/GCF_047159735.1/genome.fna",
                "Minisyncoccus archaeiphilus PMX.108 (complete genome)"))
    org = {}
    for ln in list(open(f"{L}/refs/nz_groundwater/assemblies.tsv"))[1:]:
        f = ln.rstrip("\n").split("\t")
        org[f[0]] = f[1]
    for ln in open(f"{L}/study/nz_groundwater/genomes.tsv"):
        g, p = ln.split()[:2]
        out.append(("groundwater", g, p, org.get(g, "")))
    return out


def tax_class(org):
    if any(n in org for n in CPR_NAMES):
        return "Patescibacteria"
    if re.match(r"^(bacterium|archaeon)\b", org) or org in ("organism", ""):
        return "unresolved"
    return "other"


# --------------------------------------------------------------------------------------------- stage 1
def one_genome(args):
    import pyrodigal
    root, study, g, fa = args
    pg = f"{root}/per_genome"
    if os.path.exists(f"{pg}/{g}.done"):
        return g
    seqs = read_fasta(fa)
    gf = pyrodigal.GeneFinder(meta=True)
    with open(f"{pg}/{g}.genes.tsv", "w") as o, open(f"{pg}/{g}.faa", "w") as pf, open(f"{pg}/{g}.fna", "w") as nf:
        o.write("genome\tcontig\tgene\tbegin\tend\tstrand\tpartial_begin\tpartial_end\ttable\tcontig_len\n")
        for c, s in seqs.items():
            nf.write(f">{c}\n{s}\n")
            for i, gene in enumerate(gf.find_genes(s.encode()), 1):
                gid = f"{c}_g{i:04d}"
                o.write(f"{g}\t{c}\t{gid}\t{gene.begin}\t{gene.end}\t{'+' if gene.strand == 1 else '-'}\t"
                        f"{int(gene.partial_begin)}\t{int(gene.partial_end)}\t{gene.translation_table}\t{len(s)}\n")
                pf.write(f">{gid}\n{gene.translate().rstrip('*')}\n")
    subprocess.run(f"{BAKTA}/aragorn -t -gcbact -w -o {pg}/{g}.aragorn.txt {pg}/{g}.fna", shell=True, check=True)
    os.remove(f"{pg}/{g}.fna")
    open(f"{pg}/{g}.done", "w").close()
    return g


# --------------------------------------------------------------------------------------------- helpers
def parse_aragorn(path):
    calls, cur = [], None
    for ln in open(path):
        if ln.startswith(">"):
            cur = ln[1:].split()[0]
            continue
        m = re.match(r"\s*\d+\s+(tRNA-\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+\S+\s+\((\w+)\)", ln)
        if m:
            calls.append((cur, "aragorn", int(m[3]), int(m[4]), "-" if m[2] else "+", f"{m[1]}({m[5].upper()})"))
    return calls


def convergent(gene, trnas, clen):
    """Best tRNA convergent with the gene's 3' end under the module rule. gene = (begin, end, strand); trnas = list of
    (caller, start, end, strand, name). Returns (trna, b, rel_E3, P) or None."""
    begin, end, s = gene
    s1 = 1 if s == "+" else -1
    E3 = end if s == "+" else begin
    best = None
    for t in trnas:
        caller, a, z, ts, name = t
        if ts == s or a < 1 or z > clen:
            continue
        P = a if s == "+" else z                       # tRNA 3' end (opposite strand): lowest coordinate when it is on -
        b = P - s1
        relE = (E3 - b) * s1
        relbeg = ((begin if s == "+" else end) - b) * s1       # rel of the gene's 5' end
        if relE < 1 - MAXD or relbeg > 0:
            continue
        d = abs(1 - relE)
        key = (d, caller != "tRNAscan-SE")
        if best is None or key < best[0]:
            best = (key, t, b, relE, P)
    return None if best is None else best[1:]


# --------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=OUTDEF)
    ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    root = a.root
    pg = f"{root}/per_genome"
    os.makedirs(pg, exist_ok=True)
    cat = catalog()
    print(len(cat), "genomes", flush=True)

    # stage 1
    with ProcessPoolExecutor(a.threads) as ex:
        for i, g in enumerate(ex.map(one_genome, [(root, s, g, fa) for s, g, fa, _ in cat]), 1):
            if i % 100 == 0:
                print("stage1", i, flush=True)

    # stage 2
    hmm = f"{root}/lsr3.hmm"
    if not os.path.exists(hmm):
        buf, ok = [], False
        with open(hmm, "w") as o:
            for line in open(PFAM):
                buf.append(line)
                if line.startswith("NAME  "):
                    ok = line.split()[1] in LSR_DOMS
                if line.startswith("//"):
                    if ok:
                        o.writelines(buf)
                    buf, ok = [], False
    dom = f"{root}/lsr3.domtbl"
    if not os.path.exists(dom):
        with open(f"{root}/proteins_all.faa", "w") as o:
            for _, g, _, _ in cat:
                o.write(open(f"{pg}/{g}.faa").read())
        subprocess.run(f"{BAKTA}/hmmsearch -o /dev/null --domtblout {dom} --cut_ga --cpu {a.threads} {hmm} {root}/proteins_all.faa",
                       shell=True, check=True)
        os.remove(f"{root}/proteins_all.faa")
    pfams = collections.defaultdict(list)
    for ln in open(dom):
        if ln[0] == "#":
            continue
        f = ln.split()
        pfams[f[0]].append(f[3])

    genes = {}                      # genome -> contig -> [(begin,end,strand,pb,pe,table,gid)]
    glen, g2study = {}, {}
    for s, g, _, _ in cat:
        g2study[g] = s
        d = collections.defaultdict(list)
        for ln in list(open(f"{pg}/{g}.genes.tsv"))[1:]:
            f = ln.rstrip("\n").split("\t")
            d[f[1]].append((int(f[3]), int(f[4]), f[5], int(f[6]), int(f[7]), int(f[8]), f[2]))
            glen[(g, f[1])] = int(f[9])
        genes[g] = d
    lsr = {}                        # gid -> (genome, contig, gene tuple)
    for g, d in genes.items():
        for c, gl in d.items():
            for t in gl:
                have = set(pfams.get(t[6], ()))
                if "Resolvase" in have and ({"Recombinase", "Zn_ribbon_recom"} & have):
                    lsr[t[6]] = (g, c, t)
    print("LSR genes", len(lsr), flush=True)

    # stage 3: tRNAscan-SE windows around the 3' end of every LSR gene
    wfa, wtsv = f"{root}/lsr_windows.fna", f"{root}/lsr_windows.tsv"
    scan_out = f"{root}/lsr_windows.trnascan.out"
    if not os.path.exists(scan_out):
        path_of = {gg: p for _, gg, p, _ in cat}
        cur_g, cur = None, None
        with open(wfa, "w") as o, open(wtsv, "w") as w:
            for gid, (g, c, t) in sorted(lsr.items(), key=lambda kv: kv[1][0]):
                if g != cur_g:
                    cur_g, cur = g, read_fasta(path_of[g])
                s = cur[c]
                E3 = t[1] if t[2] == "+" else t[0]
                lo, hi = max(1, E3 - WIN), min(len(s), E3 + WIN)
                o.write(f">{gid}\n{s[lo - 1:hi]}\n")
                w.write(f"{gid}\t{g}\t{c}\t{lo}\t{hi}\n")
        subprocess.run(f"PATH={FINDDEL_BIN}:$PATH {TRNASCAN} -B -q --thread {a.threads} -o {scan_out} {wfa} < /dev/null",
                       shell=True, check=True)
    win = {}
    for ln in open(wtsv):
        gid, g, c, lo, hi = ln.split()
        win[gid] = (g, c, int(lo), int(hi))
    scan = collections.defaultdict(list)            # (genome, contig) -> [(caller, a, z, strand, name)]
    for ln in open(scan_out).read().splitlines()[3:]:
        f = [x.strip() for x in ln.split("\t")]
        if len(f) < 9 or f[0] not in win:
            continue
        g, c, lo, hi = win[f[0]]
        b, e = int(f[2]), int(f[3])
        scan[(g, c)].append(("tRNAscan-SE", lo + min(b, e) - 1, lo + max(b, e) - 1, "+" if b < e else "-",
                             f"tRNA-{f[4]}({f[5]})"))
    ara = collections.defaultdict(list)
    for _, g, _, _ in cat:
        for c, _, a1, z1, st, nm in parse_aragorn(f"{pg}/{g}.aragorn.txt"):
            ara[(g, c)].append(("aragorn", a1, z1, st, nm))

    # stage 4: loci + controls
    org = {g: o for _, g, _, o in cat}
    baited = set(r["genome"] for r in csv.DictReader(open(f"{L}/study/nz_groundwater/annot/loot_loci.tsv"), delimiter="\t"))
    loci_rows, ctrl_rows = [], []
    cols = ["locus", "kind", "study", "genome", "organism", "tax_class", "baited_33", "contig", "contig_len", "gene", "lsr_begin",
            "lsr_end", "strand", "aa", "table", "pfam", "trna_name", "trna_caller", "trna_start", "trna_end", "trna_strand",
            "tlen", "b", "dist_3p_to_trna3p", "rel_stop_end", "stop_position", "tail_nt", "open_frame", "dist_contig_end",
            "contig_end_lt500", "partial_3p"]

    def make_row(kind, g, c, t, hit, no):
        begin, end, s, pb, pe, tab, gid = t
        s1 = 1 if s == "+" else -1
        clen = glen[(g, c)]
        E3 = end if s == "+" else begin
        partial3 = pe if s == "+" else pb
        if hit is None:
            b, relE, tn, tc, ta, tz, tst, tl, P = E3, 0, "", "", "", "", "", 0, E3
        else:
            (caller, ta, tz, tst, tn), b, relE, P = hit[0], hit[1], hit[2], hit[3]
            tc, tl = caller, tz - ta + 1
        if partial3:
            stop = "contig_end_open"
        elif relE <= 0:
            stop = "inside_element"
        elif relE <= tl:
            stop = "inside_tRNA"
        else:
            stop = "beyond_tRNA"
        dce = (clen - b) if s == "+" else (b - 1)
        d3 = (1 - relE) if hit else ""
        return {"locus": no, "kind": kind, "study": g2study[g], "genome": g, "organism": org[g], "tax_class": tax_class(org[g]),
                "baited_33": int(g in baited), "contig": c, "contig_len": clen, "gene": gid, "lsr_begin": begin, "lsr_end": end,
                "strand": s, "aa": (end - begin + 1) // 3, "table": tab, "pfam": ",".join(sorted(set(pfams.get(gid, [])))),
                "trna_name": tn, "trna_caller": tc, "trna_start": ta, "trna_end": tz, "trna_strand": tst, "tlen": tl, "b": b,
                "dist_3p_to_trna3p": d3, "rel_stop_end": relE, "stop_position": stop, "tail_nt": max(0, relE),
                "open_frame": int(relE > 0), "dist_contig_end": dce, "contig_end_lt500": int(dce < 500),
                "partial_3p": partial3}

    n = 0
    for gid, (g, c, t) in sorted(lsr.items()):
        trn = scan[(g, c)] + ara[(g, c)]
        hit = convergent(t[:3], [(x[0], x[1], x[2], x[3], x[4]) for x in trn], glen[(g, c)])
        # convergent() takes (caller, a, z, strand, name); re-pack: hit = (t, b, relE, P)
        if hit:
            n += 1
            loci_rows.append(make_row("LSR_at_tRNA", g, c, t, hit, f"L{n:04d}"))
    locus_genomes = sorted(set(r["genome"] for r in loci_rows))
    lset = set(locus_genomes)
    k1 = k2 = 0
    for g in locus_genomes:
        for c, gl in genes[g].items():
            tr = ara[(g, c)]
            for t in gl:
                is_lsr = t[6] in lsr
                hit = convergent(t[:3], tr, glen[(g, c)]) if not is_lsr else None
                if not is_lsr and hit:
                    k1 += 1
                    ctrl_rows.append(make_row("nonLSR_at_tRNA", g, c, t, hit, f"C{k1:05d}"))
                elif is_lsr:
                    hit2 = convergent(t[:3], scan[(g, c)] + ara[(g, c)], glen[(g, c)])
                    if hit2 is None:
                        k2 += 1
                        ctrl_rows.append(make_row("LSR_not_at_tRNA", g, c, t, None, f"N{k2:04d}"))

    def wr(path, rows, cl):
        with open(path, "w") as o:
            o.write("\t".join(cl) + "\n")
            for r in rows:
                o.write("\t".join(str(r[k]) for k in cl) + "\n")
    wr(f"{root}/loci.tsv", loci_rows, cols)
    wr(f"{root}/controls.tsv", ctrl_rows, cols)
    with open(f"{root}/genes_locus_genomes.tsv", "w") as o:
        o.write("genome\tcontig\tgene\tbegin\tend\tstrand\tis_lsr\n")
        for g in locus_genomes:
            for c, gl in genes[g].items():
                for t in gl:
                    o.write(f"{g}\t{c}\t{t[6]}\t{t[0]}\t{t[1]}\t{t[2]}\t{int(t[6] in lsr)}\n")
    with open(f"{root}/lsr_genes.tsv", "w") as o:
        o.write("genome\tcontig\tgene\tbegin\tend\tstrand\tat_tRNA_locus\n")
        at = set(r["gene"] for r in loci_rows)
        for gid, (g, c, t) in sorted(lsr.items()):
            o.write(f"{g}\t{c}\t{gid}\t{t[0]}\t{t[1]}\t{t[2]}\t{int(gid in at)}\n")
    with open(f"{root}/genomes.tsv", "w") as o:
        o.write("study\tgenome\torganism\ttax_class\tbaited_33\tn_lsr\tn_loci\tn_open_frame_loci\n")
        for s, g, _, og in cat:
            nl = [r for r in loci_rows if r["genome"] == g]
            o.write(f"{s}\t{g}\t{og}\t{tax_class(og)}\t{int(g in baited)}\t{sum(1 for v in lsr.values() if v[0] == g)}\t"
                    f"{len(nl)}\t{sum(r['open_frame'] for r in nl)}\n")
    print("loci", len(loci_rows), "controls", len(ctrl_rows), "locus genomes", len(locus_genomes))


if __name__ == "__main__":
    main()
