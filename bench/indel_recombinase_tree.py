"""Recombinase / integrase trees of every complete InDel >= 5 kb of the batch run (CPR, DPANN, human gut), any
annotation class (shuai 2026-11-09: "对我们目前在 cpr dpann human gut 找到的所有 >5kb 的 indel，建立一个 tree"; tree type
chosen: the recombinase / integrase gene tree, not a whole-proteome tree).

Element universe = the phage-satellite screen's collection (satellites/2026-11-09/elements/elements.tsv, sets CPR /
DPANN / human: complete INS / DEL / REP >= 5 kb, not LOWER_BOUND, DEL < 100 kb, the >= 10 kb annotated records plus
the 5-10 kb records cut fresh from the VCF), so this tree and the screen talk about the same elements.

Gene rule = the edge-gene rule v2 of batch/runs/2026-11-05_a2a5675/IE_recombinase_tree/ie_tree.py, with one change
(2026-11-09): for a serine / tyrosine recombinase the domain that must lie inside the element is the CATALYTIC one
(Resolvase; Phage_integrase / Phage_integr_3), not any family domain. Under v2 a C-terminal LSR fragment carrying only
Zn_ribbon_recom (infant_3_12_C DEL_2, 194 aa) became a tip; it shares almost no alignment column with a
Resolvase-only fragment (asthma_5_3_C DEL_43, 168 aa), FastTree joined the two as a pair of ~3.6 subst./site branches and
the midpoint root fell between them. An ORF with only accessory domains (Recombinase / Zn_ribbon_recom, Arm-DNA-bind,
Phage_int_SAM) inside the element is listed in orfs_without_catalytic_domain and is never the element's gene.
The rest of v2:
context = 5 kb host flank + element + 5 kb host flank (ref[:pos] + element + ref[end:], the element-carrying
haplotype; for a deletion that is the reference itself, checked base for base); ORFs by pyrodigal (meta) on the
context, so a gene crossing the element boundary is whole; domains by hmmsearch --cut_ga against the recombinase /
integrase / transposase families of full Pfam 36 (recomb.hmm of that folder). A gene belongs to the element when the
ORF overlaps it AND a family-defining domain envelope lies inside it. The element's gene = the serine or tyrosine
recombinase nearest to either boundary; a DDE transposase only when the element carries no recombinase. Records of one
genome whose gene is the same gene (same contig edge, same protein) are one tip (note same_gene_as).

HUH (2026-11-09, read with proMGE): Y1_Tnp (IS200/IS605 TnpA) and Y2_Tnp (IS91 / ISCR) are HUH transposases, not DDE;
v2's DDE pattern filed Y1_Tnp under DDE. They are their own family now (fallback like DDE). OrfB_IS605 / OrfB_Zn_ribbon
(TnpB, the IS605 RNA-guided nuclease) catalyse no transposition and are no element gene.

proMGE subfamilies (Khedkar et al. 2022): every chosen gene is searched (--cut_ga) against the six proMGE HMMs (ser_tn,
ser_ce, ser_lsr, huh_y1, huh_y2, cas1) and the 20 tyrosine-recombinase subgroups of Smyshlyaev et al. 2021 (TRdb.hmm),
db/promge/hmm/; the best-scoring one is promge_subfamily. --refs DIR adds the proMGE reference recombinases of
bench/promge_refs.py (refs_proteins.faa, refs_genes.tsv) to the tree of their family, tip names REF|R<nnn>;
tree_tips.tsv = one row per tip of every tree (ours and references: source, name, element type, details).

Trees: serine and tyrosine recombinases one tree each (each is one homologous superfamily). DDE transposases are many
non-homologous families (rve, DDE_Tnp_1, IS110 DEDD, Y1 ...), so they are split by the family of their best-scoring
catalytic DDE-type domain (HTH_Tnp_* helper domains are skipped when a catalytic one is present) and a tree is built per family with >= 4 tips; one alignment across those families would be meaningless.
Alignment: serine and tyrosine trees on the catalytic domain only (hmmalign --trim to Pfam Resolvase / Phage_integrase,
match columns; domain_alignment below says why), the DDE / HUH family trees mafft --auto + trimAl -automated1;
FastTree -lg -gamma; mmseqs easy-cluster at 50 / 90 % identity (80 % cov).

--extra-elements TSV (2026-11-10): more elements of another collection, same columns as the screen's elements.tsv plus
genome_fa (the genome FASTA) and habitat, sequences in the .fna beside it; set `jack_rice` = the curated
Saccharibacteria InDels of the RES rice-rhizosphere metagenomes (bench/cpr_serine_tree_rice_elements.py), source CPR.
Every tip carries `habitat` (CPR: mine = the CoronaMine sample susan / susan2, soil = soil_*, jack_rice).
An extra row may carry its own `category` (2026-11-10, bench/batch_env_recomb_elements.py: the run2-environment / rice
batch run, category = CPR / DPANN by host phylum, else the habitat); without one the category comes from SETS[set].
--only-trees a,b builds the alignment and tree of those trees only (the tables cover every element all the same).

usage: python bench/indel_recombinase_tree.py [--out DIR] [--refs DIR] [--extra-elements TSV] [--only-trees a,b]   (env finddel: pysam, pyrodigal; hmmsearch / mafft / trimal /
FastTree / mmseqs on PATH)
"""
import argparse, collections, csv, os, re, subprocess
import pysam, pyrodigal
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import strip_id_prefix

S = "/groups/banfield/projects/multienv/findel/satellites/2026-11-09/elements"
B = "/groups/banfield/projects/multienv/findel/batch"
HMM = f"{B}/runs/2026-11-05_a2a5675/IE_recombinase_tree/recomb.hmm"
FASTTREE = os.environ.get("FASTTREE", "FastTree")   # FastTreeMP (OMP_NUM_THREADS) for the trees with every cluster
PROMGE = "/groups/banfield/projects/multienv/findel/db/promge/hmm"
# the 26 subfamily HMMs in one file, all converted by hmmconvert (TRdb.hmm is HMMER3/b; mixed with the 3/f proMGE files
# in one file hmmsearch refuses it): for f in ser_tn ser_ce ser_lsr huh_y1 huh_y2 cas1 tyr_TRdb; do hmmconvert $f.hmm; done
SUBFAMILY_HMM = f"{PROMGE}/subfamilies_all.hmm"
SUB_NAME = {"c1_n1ser": "ser_tn", "c2_n1ser": "ser_ce", "c3_n1ser": "ser_lsr", "Casposons": "cas1"}
W = f"{B}/runs/2026-11-05_a2a5675/indel5k_recombinase_tree"
FL, CPU, MINLEN = 5000, int(os.environ.get("SLURM_CPUS_ON_NODE", 8)), 5000
SETS = {"CPR": "CPR", "DPANN": "DPANN", "human": "human gut", "jack_rice": "CPR"}
SER = re.compile(r"^(Resolvase|Recombinase|Zn_ribbon_recom)$")
TYR = re.compile(r"^(Phage_integrase|Phage_integr_3|Phage_int_SAM_\d|Arm-DNA-bind_\d)$")
HUH = re.compile(r"^(Y1_Tnp|Y2_Tnp)$")
NOT_RECOMBINASE = re.compile(r"^(OrfB_IS605|OrfB_Zn_ribbon|HTH_OrfB_IS605)$")   # TnpB
DDE = re.compile(r"^rve|DDE_Tnp|^Transposase|HTH_Tnp|^DDE_|Tnp|Mu-transpos")
FAMS = ("serine_recombinase", "tyrosine_recombinase", "DDE_transposase", "HUH_transposase")
PREFIX = {"DDE_transposase": "DDE", "HUH_transposase": "HUH"}
DOMAIN_HMM = {"serine_recombinase": f"{PROMGE}/Resolvase.hmm", "tyrosine_recombinase": f"{PROMGE}/Phage_integrase.hmm"}
REF_TREE = {"serine_recombinase": "serine_recombinase", "tyrosine_recombinase": "tyrosine_recombinase"}
REF_HUH = {"huh_y1": "HUH_Y1_Tnp", "huh_y2": "HUH_Y2_Tnp"}
# the catalytic domain that must lie inside the element for a recombinase to be the element's gene (see docstring)
CATALYTIC = {"serine_recombinase": re.compile(r"^Resolvase$"),
             "tyrosine_recombinase": re.compile(r"^(Phage_integrase|Phage_integr_3)$")}


def habitat_of(r):
    """habitat of an element: its own column (extra elements), else from the batch sample name (CPR only)"""
    if r.get("habitat"):
        return r["habitat"]
    if r["set"] != "CPR":
        return ""
    return "mine" if r["sample"].startswith("susan") else "soil" if r["sample"].startswith("soil") else r["sample"]


def famof(d):
    if NOT_RECOMBINASE.search(d):
        return ""
    return "serine_recombinase" if SER.search(d) else "tyrosine_recombinase" if TYR.search(d) else \
        "HUH_transposase" if HUH.search(d) else "DDE_transposase" if DDE.search(d) else ""


def read_fasta(fn):
    d, n = {}, None
    for l in open(fn):
        if l.startswith(">"):
            n = l[1:].split()[0]; d[n] = []
        elif n:
            d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def dom_nt(b, e, s, a1, a2):
    """aa interval of a domain -> 1-based closed nt interval in the context"""
    return (b + 3 * (a1 - 1), b + 3 * a2 - 1) if s == 1 else (e - 3 * a2 + 1, e - 3 * (a1 - 1))


def run(cmd):
    subprocess.run(cmd, shell=True, check=True)


def domain_alignment(faa, hmm, prefix, min_fill=0.5):
    """Align the catalytic domain only: hmmalign --trim against the Pfam profile, keep the match columns (upper case /
    '-'), drop a sequence that fills < min_fill of them (listed in <prefix>.dropped.txt).

    Why (2026-11-09): with ~1,400 references of thousands of families, mafft on the full-length proteins gave 6,723 -
    10,124 columns, almost all gaps, and trimAl -automated1 left 36 (serine) and 5 (tyrosine) columns; 19 tyrosine
    tips were all-gap and vanished. Outside the catalytic domain these proteins are not alignable across the
    superfamily; the domain's match states are the homologous columns."""
    run(f"hmmalign --trim --amino --outformat afa -o {prefix}.aln {hmm} {faa}")
    seqs = read_fasta(f"{prefix}.aln"); kept, dropped = {}, []
    for n, s_ in seqs.items():
        m = "".join(c for c in s_ if c == "-" or c.isupper())
        if sum(c != "-" for c in m) >= min_fill * len(m):
            kept[n] = m
        else:
            dropped.append(n)
    with open(f"{prefix}.trim.aln", "w") as out:
        for n, m in kept.items():
            out.write(f">{n}\n{m}\n")
    open(f"{prefix}.dropped.txt", "w").write("\n".join(dropped) + ("\n" if dropped else ""))
    return len(seqs), len(kept), len(next(iter(kept.values())))


def subfamily_hits(tbl):
    """ORF -> (subfamily, score) of its best-scoring proMGE / TRdb HMM (hmmsearch --tblout)."""
    best = {}
    for l in open(tbl):
        if l.startswith("#"):
            continue
        f = l.split(); n, q, sc = f[0], SUB_NAME.get(f[2], f[2]), float(f[5])
        if n not in best or sc > best[n][1]:
            best[n] = (q, sc)
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=W); ap.add_argument("--refs", default="")
    ap.add_argument("--extra-elements", default=""); ap.add_argument("--only-trees", default="")
    a = ap.parse_args()
    run_trees(a.out, a.refs, a.extra_elements, set(filter(None, a.only_trees.split(","))))


def run_trees(W, refs, extra="", only=()):
    os.makedirs(W, exist_ok=True)
    els = [r for r in csv.DictReader(open(f"{S}/elements.tsv"), delimiter="\t")
           if r["set"] in SETS and int(r["size"]) >= MINLEN]
    seqs = read_fasta(f"{S}/elements.fna")
    # elements.tsv was written before the phage_satellite class (R1b) was merged (fd3ba7c); the class finddel annotate
    # gives today = the old class + the 22 moves of the re-annotation of every folder (reannot/changes_batch.tsv, all
    # into phage_satellite, nothing else moved: BENCH "The phage_satellite class")
    moved = {(r["label"].split("/", 1)[1], r["sv_id"]): r["new_class"]
             for r in csv.DictReader(open(f"{S}/../reannot/changes_batch.tsv"), delimiter="\t")}
    if extra:
        xs = [r for r in csv.DictReader(open(extra), delimiter="\t") if int(r["size"]) >= MINLEN]
        seqs.update(read_fasta(os.path.splitext(extra)[0] + ".fna")); els += xs
        print(len(xs), "extra elements from", extra, flush=True)
    for r in els:
        r["sv_class"] = moved.get((r["genome_id"], r["sv_id"]), r["sv_class"])
    print(sum(1 for r in els if (r["genome_id"], r["sv_id"]) in moved), "elements re-classed by reannot", flush=True)
    finder = pyrodigal.GeneFinder(meta=True)
    info, cands, fas = {}, [], {}
    for r in els:
        g = r["genome_id"]
        if g not in fas:
            fas[g] = pysam.FastaFile(r.get("genome_fa") or f"{B}/{r['set']}/genomes/{g}/{g}.fa")
        fa = fas[g]; ctg = fa.references[0]; L = fa.get_reference_length(ctg)
        pos, end, el = int(r["pos"]), int(r["end"]), seqs[r["element"]]
        ref_seg = fa.fetch(ctg, pos, end)
        if r["svtype"] == "DEL":
            assert ref_seg.upper() == el.upper(), (r["element"], "DEL segment != genome[pos:end]")
        left, right = fa.fetch(ctg, max(0, pos - FL), pos), fa.fetch(ctg, end, min(L, end + FL))
        ctx = left + el + right
        s0, s1 = len(left) + 1, len(left) + len(el)
        key = f"{r['element']}|{g}|{r['sv_id']}"
        info[key] = dict(tag=key, element=r["element"], category=r.get("category") or SETS[r["set"]], genome=g, sample=r["sample"],
                         lineage=r["lineage"], habitat=habitat_of(r), record=r["sv_id"], type=r["svtype"], size_bp=r["size"], af=r["af"],
                         support=r["support"], filter=r["filter"], sv_class=r["sv_class"] or "unannotated_5_10kb",
                         element_cluster=r["cluster"], cluster_size=r["cluster_size"], el_start=s0, el_end=s1, pos=pos,
                         end=end, deleted=ref_seg.upper() == el.upper())
        for i, gn in enumerate(finder.find_genes(ctx.encode())):
            if gn.begin <= s1 and gn.end >= s0:
                cands.append((f"{key}#orf{i}", gn.begin, gn.end, gn.strand, gn.translate().rstrip("*")))
    print(len(info), "elements,", len(cands), "ORFs overlapping them", flush=True)
    with open(f"{W}/element_orfs.faa", "w") as out:
        for n, b, e, s, aa in cands:
            out.write(f">{n}\n{aa}\n")
    if not os.path.exists(f"{W}/element_orfs.domtbl"):
        run(f"hmmsearch --cpu {CPU} --cut_ga --noali --domtblout {W}/element_orfs.domtbl.tmp -o /dev/null {HMM} "
            f"{W}/element_orfs.faa && mv {W}/element_orfs.domtbl.tmp {W}/element_orfs.domtbl")
    dh = collections.defaultdict(list)   # ORF -> [(domain, env_from, env_to, score)]
    for l in open(f"{W}/element_orfs.domtbl"):
        if l.startswith("#"):
            continue
        f = l.split()   # hmmsearch: target (ORF) first, query (Pfam) fourth
        dh[f[0]].append((f[3], int(f[19]), int(f[20]), float(f[13])))
    byel = collections.defaultdict(list)
    for c in cands:
        byel[c[0].split("#")[0]].append(c)
    rows, prot = [], {}
    for key, inf in info.items():
        best, no_cat = {}, []
        for n, b, e, s, aa in byel[key]:
            for fam in FAMS:
                doms = [(x, a1, a2, sc) for x, a1, a2, sc in dh.get(n, []) if famof(x) == fam]
                inside = [x for x in doms if inf["el_start"] <= dom_nt(b, e, s, x[1], x[2])[0]
                          and dom_nt(b, e, s, x[1], x[2])[1] <= inf["el_end"]]
                if not inside:
                    continue
                if fam in CATALYTIC and not any(CATALYTIC[fam].search(x[0]) for x in inside):
                    no_cat.append(f"{fam}:{'+'.join(sorted(set(x[0] for x in inside)))}:{len(aa)}aa")
                    continue
                ds = 0 if b <= inf["el_start"] <= e else min(abs(b - inf["el_start"]), abs(e - inf["el_start"]))
                de = 0 if b <= inf["el_end"] <= e else min(abs(b - inf["el_end"]), abs(e - inf["el_end"]))
                d, side = (ds, "start") if ds <= de else (de, "end")
                # the family of a DDE gene = its catalytic domain; an IS3 carries HTH_Tnp_1 + rve and is an rve
                cat_doms = [x for x in doms if not x[0].startswith("HTH_")] or doms
                top = max(cat_doms, key=lambda x: x[3])[0]
                c = dict(d=d, side=side, b=b, e=e, s=s, aa=aa, top=top, orf=n,
                         domains=";".join(sorted(set(x for x, *_ in dh[n]))))
                if fam not in best or d < best[fam]["d"]:
                    best[fam] = c
        n_rec = {f: sum(1 for n, *_ in byel[key] if any(famof(x) == f for x, *_ in dh.get(n, []))) for f in FAMS}
        pick = min((f for f in FAMS[:2] if f in best), key=lambda f: best[f]["d"], default=None) \
            or min((f for f in FAMS[2:] if f in best), key=lambda f: best[f]["d"], default=None)
        base = dict(inf, n_serine_orfs=n_rec["serine_recombinase"], n_tyrosine_orfs=n_rec["tyrosine_recombinase"],
                    n_dde_orfs=n_rec["DDE_transposase"], n_huh_orfs=n_rec["HUH_transposase"],
                    orfs_without_catalytic_domain=";".join(no_cat))
        if pick is None:
            rows.append(dict(base, family="", note="no element-borne recombinase / transposase ORF"))
            continue
        c = best[pick]
        cross = c["b"] < inf["el_start"] <= c["e"] or c["b"] <= inf["el_end"] < c["e"]
        contig_edge = (inf["pos"] + 1 if c["side"] == "start" else inf["end"]) if inf["deleted"] else inf["pos"]
        tree = f"{PREFIX[pick]}_{c['top']}" if pick in PREFIX else pick
        rows.append(dict(base, family=pick, tree=tree, side=c["side"], dist_to_edge=c["d"],
                         position="crosses_boundary" if cross else "inside", domains=c["domains"], top_domain=c["top"],
                         orf_begin=c["b"], orf_end=c["e"], orf_strand="+" if c["s"] == 1 else "-", aa_full=len(c["aa"]),
                         contig_edge=contig_edge, orf=c["orf"], note=""))
        prot[key] = (tree, c["aa"])
    grp = collections.defaultdict(list)
    for r in rows:
        if r["tag"] in prot:
            grp[(r["genome"], r["contig_edge"], prot[r["tag"]][1])].append(r)
    for g in grp.values():
        g.sort(key=lambda r: -float(r["af"] or 0))
        for r in g[1:]:
            r["note"] = f"same_gene_as {g[0]['tag']}"; del prot[r["tag"]]
    # proMGE / TRdb subfamily of every chosen gene
    sub_hmm = SUBFAMILY_HMM
    chosen = {r["orf"]: r for r in rows if r.get("orf")}
    with open(f"{W}/chosen_genes.faa", "w") as out:
        for r in rows:
            if r.get("orf"):
                out.write(f">{r['orf']}\n{dict((n, aa) for n, *_, aa in byel[r['tag']])[r['orf']]}\n")
    run(f"hmmsearch --cpu {CPU} --cut_ga --noali --tblout {W}/chosen_genes.subfamily.tbl -o /dev/null {sub_hmm} "
        f"{W}/chosen_genes.faa")
    for n, (q, sc) in subfamily_hits(f"{W}/chosen_genes.subfamily.tbl").items():
        chosen[n]["promge_subfamily"], chosen[n]["promge_score"] = q, sc
    # proMGE references (bench/promge_refs.py): R<nnn> tips appended to the tree of their family
    ref_rows, ref_prot = [], collections.defaultdict(dict)
    if refs:
        rp = read_fasta(f"{refs}/refs_proteins.faa"); i = 0
        for r in csv.DictReader(open(f"{refs}/refs_genes.tsv"), delimiter="\t"):
            if r["ref_id"] not in rp:
                continue
            tree = REF_TREE.get(r["family"]) or REF_HUH.get(r["subfamily"])
            if not tree:
                continue
            i += 1; tag = f"REF|R{i:03d}"
            ref_rows.append(dict(r, tag=tag, tree=tree)); ref_prot[tree][tag] = rp[r["ref_id"]]
    # one row per tip of every tree, written BEFORE the trees are built (a tree with every proMGE cluster takes hours;
    # the first trees can be drawn while the last one runs): what the figure draws (source, name, element type) + the details
    tips = []
    for r in rows:
        if r["tag"] in prot:
            tips.append(dict(tag=r["tag"], tree=prot[r["tag"]][0], is_reference=0, source=r["category"],
                             name=f"{r['genome']} {strip_id_prefix(r['record'])}",
                             element_type="" if r["sv_class"] == "unannotated_5_10kb" else r["sv_class"],
                             promge_subfamily=r.get("promge_subfamily", ""), host_lineage=r["lineage"],
                             habitat=r["habitat"], sample=r["sample"],
                             element_bp=r["size_bp"], record_type=r["type"], af=r["af"], gene_aa=r["aa_full"],
                             gene_domains=r["domains"], element_cluster95=r["element_cluster"]))
    for r in ref_rows:
        tips.append(dict(tag=r["tag"], tree=r["tree"], is_reference=1, source="proMGE reference",
                         name=f"{r['species']} {r['tag'].split('|')[1]}", element_type=r["mge_category"],
                         promge_subfamily=r["subfamily"], host_lineage=f"p__{r['phylum']};c__{r['klass']}",
                         element_bp=r["mge_length"], gene_aa=r["aa"], promge_id=r["ref_id"],
                         promge_cluster=r["cluster_id"], promge_cell_size=r["cell_size"]))
    with open(f"{W}/tree_tips.tsv", "w") as out:
        cols = list(dict.fromkeys(k for t in tips for k in t))
        w = csv.DictWriter(out, cols, delimiter="\t", restval=""); w.writeheader(); w.writerows(tips)
    for tree in sorted(set(v[0] for v in prot.values())):
        ks = [k for k, v in prot.items() if v[0] == tree]
        fn = f"{W}/{tree}.faa"
        with open(fn, "w") as out:
            for k in ks:
                out.write(f">{k}\n{prot[k][1]}\n")
        for lvl, idn in (("clu50", 0.5), ("clu90", 0.9)):
            run(f"mmseqs easy-cluster {fn} {W}/{tree}.{lvl} {W}/tmp_mmseqs --min-seq-id {idn} -c 0.8 "
                f"--threads {CPU} > /dev/null 2>&1")
            cl = dict(l.rstrip("\n").split("\t")[::-1] for l in open(f"{W}/{tree}.{lvl}_cluster.tsv"))
            for r in rows:
                if r["tag"] in cl:
                    r[lvl] = cl[r["tag"]]
        n50 = len({r["clu50"] for r in rows if r["tag"] in ks})
        print(f"{tree}: {len(ks)} tips, {n50} clusters at 50 %", flush=True)
        if ref_prot[tree]:   # the alignment / tree input = our genes + the references of this family
            fn = f"{W}/{tree}.tree.faa"
            with open(fn, "w") as out:
                for k in ks:
                    out.write(f">{k}\n{prot[k][1]}\n")
                for k, aa in ref_prot[tree].items():
                    out.write(f">{k}\n{aa}\n")
            print(f"{tree}: + {len(ref_prot[tree])} proMGE references", flush=True)
        if only and tree not in only:
            continue
        if len(ks) >= 4 and tree in DOMAIN_HMM:
            n_in, n_out, cols = domain_alignment(fn, DOMAIN_HMM[tree], f"{W}/{tree}")
            print(f"{tree}: catalytic-domain alignment, {cols} columns, {n_out} of {n_in} sequences kept", flush=True)
        elif len(ks) >= 4:
            run(f"mafft --auto --thread {CPU} {fn} > {W}/{tree}.aln 2> {W}/{tree}.mafft.log")
            run(f"trimal -in {W}/{tree}.aln -out {W}/{tree}.trim.aln -automated1")
        if len(ks) >= 4:
            run(f"{FASTTREE} -lg -gamma {W}/{tree}.trim.aln > {W}/{tree}.nwk 2> {W}/{tree}.fasttree.log")
    cols = list(dict.fromkeys(k for r in rows for k in r if k != "deleted"))
    with open(f"{W}/element_recombinases.tsv", "w") as out:
        w = csv.DictWriter(out, cols, delimiter="\t", restval="", extrasaction="ignore"); w.writeheader(); w.writerows(rows)
    tab = collections.Counter((r["category"], r.get("family") or "none") for r in rows)
    for cat in dict.fromkeys([*SETS.values(), *(r["category"] for r in rows)]):
        print(cat, {f: tab[(cat, f)] for f in FAMS + ("none",)}, flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
