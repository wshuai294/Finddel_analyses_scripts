#!/usr/bin/env python
"""GenBank files of the non-redundant CPR LSR elements that carry a T4SS gene (shuai 2026-11-17: "prepare a folder with
these elements and flanking 1kb, each a gbk file").

Elements = the rows of <t4ss dir>/elements_t4ss.tsv (bench/cpr_t4ss_lsr.py) with class_in_element LSR and a T4SS
content (conjugative_like / MPF / T4CP / relaxase). Sequence = the allele that carries the element, from the context
of bench/release_ie_context.py (<sides dir>/context.fna = left flank + element + right flank): FLANK bp + element +
FLANK bp. Genes = the pyrodigal genes of the same folder (context_genes.tsv, proteins context_proteins.faa), clipped at
the window ends. Annotation here: Pfam 36 hmmsearch --cut_ga on those proteins, tRNAscan-SE -B on the windows.
Product of a CDS: its T4SS role (cpr_t4ss_lsr.py), else LSR (Resolvase + Recombinase domains, or a Resolvase protein\n>= 350 aa), else its Pfam families.
Coordinates in the files are 1-based on the window; the element is the mobile_element feature.
Writes <out dir>/<content>_<rec>_<genome>_<element bp>bp.gbk and index.txt (tab-separated; .txt for Geneious).
usage (env sv_bench): python bench/lsr_t4ss_gbk.py <t4ss dir> <sides dir> <out dir> [threads=8] [flank=1000]
"""
import collections
import csv
import datetime
import os
import re
import subprocess
import sys

from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, BeforePosition, ExactPosition, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

TD, SD, OUT = sys.argv[1:4]
T = sys.argv[4] if len(sys.argv) > 4 else "8"
FLANK = int(sys.argv[5]) if len(sys.argv) > 5 else 1000
BAK = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
PFAM = "/shared/db/pfam/36/Pfam-A.hmm"
ROLE = {"virb4": "VirB4 (T4SS ATPase)", "t4cp": "T4CP (coupling protein, VirD4-like)", "relaxase": "relaxase",
        "relaxase_like": "relaxase-like (Replic_Relax)", "mpf": "T4SS mating-pair formation", "pilin_like": "T4SS pilin-like"}
csv.field_size_limit(10 ** 9)
WORK = OUT.rstrip("/") + "_work"            # beside the folder: the folder itself holds only .gbk and .txt (Geneious import)
os.makedirs(OUT, exist_ok=True)
os.makedirs(WORK, exist_ok=True)


def tsv(p):
    return list(csv.DictReader(open(p), delimiter="\t"))


def fasta(fn, keep=None):
    out, name = {}, None
    for l in open(fn):
        if l[0] == ">":
            name = l[1:].split()[0]
            name = name if keep is None or keep(name) else None
            if name:
                out[name] = []
        elif name:
            out[name].append(l.strip())
    return {k: "".join(v) for k, v in out.items()}


def t4ss_role(hits):
    """the role cpr_t4ss_lsr.py gave a protein, read back from its hit string (CONJScan:virb4(324);Pfam:...)"""
    h = hits.lower()
    if "conjscan:virb4" in h:
        return "virb4"
    if "conjscan:t4cp" in h or "t4ss-dna_transf" in h or "trwb_aad_bind" in h:
        return "t4cp"
    if "conjscan:mob" in h or re.search(r"pfam:(relaxase|moba_mobl|mob_pre|trwc|trai_2|mobl)\(", h):
        return "relaxase"
    if "replic_relax" in h:
        return "relaxase_like"
    if re.fullmatch(r"pfam:t4ss_pilin\(\d+\)", h):
        return "pilin_like"
    return "mpf"


els = [r for r in tsv(f"{TD}/elements_t4ss.tsv") if r["class_in_element"] == "LSR" and r["t4ss_content"] != "none"]
recs = {r["rec"] for r in els}
meta = {r["rec"]: r for r in tsv(f"{SD}/context_meta.tsv") if r["rec"] in recs}
genes = collections.defaultdict(list)
for r in tsv(f"{SD}/context_genes.tsv"):
    if r["rec"] in recs:
        genes[r["rec"]].append(r)
ctx = fasta(f"{SD}/context.fna", lambda n: n in recs)
prot = fasta(f"{SD}/context_proteins.faa", lambda n: n.rsplit("_", 1)[0] in recs)
assert recs == set(meta) == set(ctx), "an element without a context"

# windows, Pfam, tRNA
win = {}
with open(f"{WORK}/windows.fna", "w") as f:
    for rec in sorted(recs):
        L, n = int(meta[rec]["left_flank"]), int(meta[rec]["element_len"])
        fl, fr = min(FLANK, L), min(FLANK, int(meta[rec]["right_flank"]))
        win[rec] = (ctx[rec][L - fl:L + n + fr], fl, fr, n)          # element = window positions fl+1 .. fl+n
        f.write(f">{rec}\n{win[rec][0]}\n")
with open(f"{WORK}/proteins.faa", "w") as f:
    for k, s in prot.items():
        f.write(f">{k}\n{s}\n")
if not os.path.exists(f"{WORK}/pfam.domtbl.done"):
    subprocess.run(f"{BAK}/hmmsearch --cut_ga --cpu {T} -o /dev/null --domtblout {WORK}/pfam.domtbl {PFAM} {WORK}/proteins.faa",
                   shell=True, check=True)
    open(f"{WORK}/pfam.domtbl.done", "w").close()
pf = collections.defaultdict(dict)                                     # protein -> family -> best domain score
for l in open(f"{WORK}/pfam.domtbl"):
    if l[0] != "#":
        f = l.split()
        pf[f[0]][f[3]] = max(pf[f[0]].get(f[3], 0.0), float(f[13]))
for e in ("out", "log"):
    if os.path.exists(f"{WORK}/trna.{e}"):
        os.remove(f"{WORK}/trna.{e}")                             # tRNAscan-SE refuses to overwrite
subprocess.run(f"PATH={BAK}:$PATH tRNAscan-SE -B -q --thread {T} -o {WORK}/trna.out {WORK}/windows.fna > {WORK}/trna.log 2>&1",
               shell=True, check=True)
trna = collections.defaultdict(list)
for l in open(f"{WORK}/trna.out"):
    f = l.split("\t")
    if len(f) > 8 and f[1].strip().isdigit():
        trna[f[0].strip()].append((int(f[2]), int(f[3]), f[4].strip(), f[5].strip(), float(f[8])))

index = []
for r in sorted(els, key=lambda r: (["conjugative_like", "MPF", "T4CP", "relaxase"].index(r["t4ss_content"]), r["rec"])):
    rec = r["rec"]
    seq, fl, fr, n = win[rec]
    L = int(meta[rec]["left_flank"])
    roles = {m.group(1): t4ss_role(m.group(2)) for m in re.finditer(r"(\w+)\[([^\]]*)\]", r["t4ss_genes"])}
    name = f"{r['t4ss_content']}_{rec}_{r['genome_id']}_{n}bp"
    sr = SeqRecord(Seq(seq), id=rec, name=rec, description=f"CPR LSR element {rec} of {r['genome_id']} ({r['record_uid']}, {r['type']}), "
                   f"{n} bp + {fl} / {fr} bp flanks; T4SS content {r['t4ss_content']}; {r['tax_class']}; {r['habitat']}")
    sr.annotations.update(molecule_type="DNA", topology="linear", date=datetime.date.today().strftime("%d-%b-%Y").upper(),
                          organism=f"{r['tax_class']} bacterium {r['genome_id']}", source=r["genome_id"])
    ft = [SeqFeature(FeatureLocation(0, len(seq), 1), type="source", qualifiers=dict(organism=sr.annotations["organism"], mol_type="genomic DNA",
                                                                                         note=f"record {r['record_uid']}; habitat {r['habitat']}")),
          SeqFeature(FeatureLocation(fl, fl + n, 1), type="mobile_element",
                     qualifiers=dict(mobile_element_type=f"integrative element:{rec}",
                                     note=f"LSR element, {n} bp, T4SS content {r['t4ss_content']}; site {r['tRNA'] or 'no tRNA'} "
                                          f"({r['tRNA_junction_class']}); {r['cluster_records']} records in the sequence cluster"))]
    if fl:
        ft.append(SeqFeature(FeatureLocation(0, fl, 1), type="misc_feature", qualifiers=dict(note="left flank (genome)")))
    if fr:
        ft.append(SeqFeature(FeatureLocation(fl + n, len(seq), 1), type="misc_feature", qualifiers=dict(note="right flank (genome)")))
    n_cds = n_lsr = 0
    for g in genes[rec]:
        s, e = int(g["start"]) + fl, int(g["end"]) + fl               # element coordinate x -> window position x + fl
        if e < 1 or s > len(seq):
            continue
        cs, ce = max(s, 1), min(e, len(seq))
        fam = sorted(pf.get(g["protein"], {}), key=lambda k: -pf[g["protein"]][k])
        aa = int(g["aa_len"])
        if g["protein"] in roles:
            product = ROLE[roles[g["protein"]]]
        elif "Resolvase" in fam and ("Recombinase" in fam or aa >= 350):      # the rule of bench/fig3_lsr_tree.py
            product, n_lsr = "large serine recombinase (LSR)", n_lsr + 1
        elif "Recombinase" in fam and "Resolvase" not in fam:                  # an LSR split into two ORFs (R00614, R00931)
            product, n_lsr = "LSR, C-terminal part (Recombinase domain; the Resolvase domain is a separate ORF)", n_lsr + 1
        elif "Resolvase" in fam:
            product = "serine recombinase catalytic domain (Resolvase), short ORF"
        elif fam:
            product = " / ".join(fam[:3])
        else:
            product = "hypothetical protein"
        loc = FeatureLocation(BeforePosition(cs - 1) if cs > s or (g["partial"] == "1" and cs == 1) else ExactPosition(cs - 1),
                              AfterPosition(ce) if ce < e or (g["partial"] == "1" and ce == len(seq)) else ExactPosition(ce),
                              1 if g["strand"] == "+" else -1)
        q = dict(locus_tag=g["protein"], product=product, note=f"{aa} aa; {g['class']}" + (f"; Pfam {', '.join(fam)}" if fam else ""))
        if cs == s and ce == e and g["protein"] in prot:
            q["translation"] = prot[g["protein"]].rstrip("*")
        ft.append(SeqFeature(loc, type="CDS", qualifiers=q))
        n_cds += 1
    for s, e, iso, anti, score in trna[rec]:
        ft.append(SeqFeature(FeatureLocation(min(s, e) - 1, max(s, e), 1 if s < e else -1), type="tRNA",
                             qualifiers=dict(product=f"tRNA-{iso}({anti})", note=f"tRNAscan-SE -B, score {score}")))
    sr.features = sorted(ft, key=lambda f: (int(f.location.start), f.type != "source"))
    with open(f"{OUT}/{name}.gbk", "w") as f:
        from Bio import SeqIO
        SeqIO.write(sr, f, "genbank")
    index.append(dict(file=name + ".gbk", element=rec, t4ss_content=r["t4ss_content"], genome=r["genome_id"], record=r["record_uid"], type=r["type"],
                      habitat=r["habitat"], tax_class=r["tax_class"], element_bp=n, element_start_in_file=fl + 1, element_end_in_file=fl + n,
                      left_flank_bp=fl, right_flank_bp=fr, site_tRNA=r["tRNA"], site_class=r["tRNA_junction_class"], cds=n_cds, lsr_genes=n_lsr,
                      n_virb4=r["n_virb4"], n_t4cp=r["n_t4cp"], n_relaxase=r["n_relaxase"], n_relaxase_like=r["n_relaxase_like"], n_mpf=r["n_mpf"],
                      tRNA_in_file="; ".join(f"{i}({a}) {s}-{e}" for s, e, i, a, _ in trna[rec]), records_in_cluster=r["cluster_records"]))
with open(f"{OUT}/index.txt", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(index[0]), delimiter="\t")
    w.writeheader()
    w.writerows(index)
print(len(index), "files;", collections.Counter(i["t4ss_content"] for i in index), "; files without an LSR CDS:",
      [i["element"] for i in index if i["lsr_genes"] == 0])
