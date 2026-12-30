#!/usr/bin/env python
"""AlphaFold3 co-folding of two curated Saccharibacteria LSRs with their att DNA and with the LOOT RNA.

Question: does a structure predictor place each LSR on its own tRNA-gene attB / attP better than on a non-cognate
site or on shuffled DNA, and does the LOOT RNA (Rfam RF03000) fold alone / dock on the LSR or on the ORF it heads?
A prediction is a hypothesis, not a proof: every cognate complex has its controls in the same run.

Two LSRs of one lineage (L2) with different targets:
  E011  Sacchari_1 INS_3   tRNA-Gly(GCC), carries a LOOT (heads a 250-aa ORF)
  E009  Sacchari_B INS_16  tRNA-Asn(GTT), no LOOT

att sites come from the VCF record and the reference, not from a model:
  attB = the reference around the insertion (the empty site), attP = the junction of the circularised inserted
  sequence; both as HALF-bp-per-side windows centred on the crossover core (the bases the insertion shares with its
  flanks: common suffix with the left flank + common prefix with the right flank).

stages
  data   write one single-chain JSON per unique polymer (inputs_data/); AlphaFold3 --norun_inference adds the MSAs
  fold   read the *_data.json of each polymer and write the complexes (inputs_fold/), MSAs embedded
  score  collect ranking scores, ipTM, chain-pair ipTM / PAE and protein-nucleic-acid contacts (scores.tsv)

usage: python bench/cpr_lsr_cofold.py data|fold|score <work dir>
"""
import csv
import glob
import json
import os
import random
import sys
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

ROOT = "/groups/banfield/projects/multienv/findel/curated_cpr"
SM = f"{ROOT}/summary/2026-11-06_50c1fe7/shared_module"
RUN = f"{ROOT}/runs/2026-11-06_50c1fe7_xs"
ELEMENTS = {
    "E011": dict(genome="Sacchari_1", sample="RES_RHZ_22_07_14_D2_R1", rec="findel_INS_3", lsr=6, site="tRNA-Gly(GCC)",
                 fasta="Complete_PB_Saccharibacteria-1-RHA_A19__s599.ctg000609c.fasta"),
    "E009": dict(genome="Sacchari_B", sample="RES_RHZ_22_07_14_D2_R1", rec="findel_INS_16", lsr=9,
                 site="tRNA-Asn(GTT)", fasta="Complete_B-type_Saccharibacteria-B-RHA_A167__s3961.ctg003980c.fasta"),
}
LOOT = dict(element="E011", start=3155, end=3276, strand="+", orf=11)     # element coordinates, shared_module/loot_rna.tsv
HALF, SEEDS, SHUFFLE_SEED = 30, [1, 2, 3], 7
csv.field_size_limit(10 ** 9)


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def shuffled(s, seed):
    b = list(s); random.Random(seed).shuffle(b)
    return "".join(b)


def read_fasta(path):
    name, seq = None, {}
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]; seq[name] = []
        else:
            seq[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seq.items()}


def site(el):
    """attB, attP (2 * HALF bp, centred on the core), the core, and the inserted sequence of one element"""
    e = ELEMENTS[el]
    vcf = find_vcf(f"{RUN}/{e['genome']}/{e['sample']}_MG_PACBIO/{e['sample']}_MG_PACBIO")
    row = next(f for f in csv.reader(open(vcf), delimiter="\t") if len(f) > 4 and f[2] == e["rec"])
    contig, pos, ref_base, alt = row[0], int(row[1]), row[3], row[4].upper()
    genome = read_fasta(f"{ROOT}/genomes/{e['fasta']}")[contig]
    assert genome[pos - 1] == ref_base.upper() == alt[0], "the VCF anchor base is not the reference base"
    ins = alt[1:]
    left, right = genome[:pos], genome[pos:]                 # 1-based POS = last base before the insertion
    k_end = next(k for k in range(200) if ins[-1 - k] != left[-1 - k])
    k_start = next(k for k in range(200) if ins[k] != right[k])
    core = left[len(left) - k_end:] + right[:k_start]
    mid = pos - k_end + len(core) // 2                       # 0-based index of the core centre in the genome
    attb = genome[mid - HALF:mid + HALF]
    circle = ins + ins                                       # the circularised element: its junction holds one core
    j = len(ins) - k_end + len(core) // 2
    attp = circle[j - HALF:j + HALF]
    assert core in attb and core in attp
    return dict(attB=attb, attP=attp, core=core, ins=ins, contig=contig, pos=pos, k_end=k_end, k_start=k_start)


def proteins():
    want = {f"{el}|{e['genome']}_{e['sample']}_{e['rec']}|{e['lsr']}": f"lsr_{el}" for el, e in ELEMENTS.items()}
    e = ELEMENTS[LOOT["element"]]
    want[f"{LOOT['element']}|{e['genome']}_{e['sample']}_{e['rec']}|{LOOT['orf']}"] = "orf250_E011"
    out = {}
    for r in csv.DictReader(open(f"{SM}/orfs.tsv"), delimiter="\t"):
        if r["orf"] in want:
            out[want[r["orf"]]] = r["aa"].rstrip("*")
    assert len(out) == len(want), f"missing ORFs: {set(want.values()) - set(out)}"
    return out


def materials(W):
    sites = {el: site(el) for el in ELEMENTS}
    ins = sites[LOOT["element"]]["ins"]
    loot = ins[LOOT["start"] - 1:LOOT["end"]]
    loot = (loot if LOOT["strand"] == "+" else rc(loot)).replace("T", "U")
    prot = proteins()
    with open(f"{W}/materials.tsv", "w") as f:
        f.write("name\tkind\tlength\tsequence\tnote\n")
        for el, s in sites.items():
            f.write(f"attB_{el}\tDNA\t{len(s['attB'])}\t{s['attB']}\t{ELEMENTS[el]['site']}, {s['contig']}:{s['pos']}, "
                    f"core {s['core']} ({s['k_end']} + {s['k_start']} nt)\n")
            f.write(f"attP_{el}\tDNA\t{len(s['attP'])}\t{s['attP']}\tjunction of the circularised {len(s['ins'])} bp "
                    f"insertion\n")
        f.write(f"loot_E011\tRNA\t{len(loot)}\t{loot}\telement {LOOT['start']}-{LOOT['end']} {LOOT['strand']}\n")
        for k, v in prot.items():
            f.write(f"{k}\tprotein\t{len(v)}\t{v}\t\n")
    return sites, loot, prot


def job(name, seqs):
    return dict(name=name, modelSeeds=SEEDS, sequences=seqs, dialect="alphafold3", version=1)


def stage_data(W):
    sites, loot, prot = materials(W)
    os.makedirs(f"{W}/inputs_data", exist_ok=True)
    for k, v in prot.items():
        json.dump(job(k, [{"protein": {"id": "A", "sequence": v}}]), open(f"{W}/inputs_data/{k}.json", "w"), indent=1)
    json.dump(job("loot_E011", [{"rna": {"id": "A", "sequence": loot}}]),
              open(f"{W}/inputs_data/loot_E011.json", "w"), indent=1)
    print(open(f"{W}/materials.tsv").read())


def stage_fold(W):
    sites, loot, prot = materials(W)

    def chain(name, ids):
        d = json.load(open(glob.glob(f"{W}/data/{name}/*_data.json")[0]))["sequences"][0]
        kind = next(iter(d)); c = dict(d[kind]); c["id"] = ids
        return {kind: c}

    def dna(seq, a, b):
        return [{"dna": {"id": a, "sequence": seq}}, {"dna": {"id": b, "sequence": rc(seq)}}]

    def rna_no_msa(seq, i):
        return {"rna": {"id": i, "sequence": seq, "unpairedMsa": ""}}

    jobs = {}
    els = list(ELEMENTS)
    for el in els:
        other = next(x for x in els if x != el)
        for tag, seq in [(f"attB_{el}", sites[el]["attB"]), (f"attP_{el}", sites[el]["attP"]),
                         (f"attB_{other}", sites[other]["attB"]), (f"attP_{other}", sites[other]["attP"]),
                         (f"attBshuf_{el}", shuffled(sites[el]["attB"], SHUFFLE_SEED)),
                         (f"attPshuf_{el}", shuffled(sites[el]["attP"], SHUFFLE_SEED))]:
            jobs[f"lsr_{el}_x2__{tag}"] = [chain(f"lsr_{el}", ["A", "B"])] + dna(seq, "C", "D")
    jobs["loot_E011__alone"] = [chain("loot_E011", "R")]
    jobs["loot_E011__alone_nomsa"] = [rna_no_msa(loot, "R")]
    jobs["lootshuf__alone_nomsa"] = [rna_no_msa(shuffled(loot, SHUFFLE_SEED), "R")]
    for el in els:
        jobs[f"lsr_{el}__loot_E011"] = [chain(f"lsr_{el}", "A"), chain("loot_E011", "R")]
        jobs[f"lsr_{el}__loot_E011_nomsa"] = [chain(f"lsr_{el}", "A"), rna_no_msa(loot, "R")]
        jobs[f"lsr_{el}__lootshuf_nomsa"] = [chain(f"lsr_{el}", "A"), rna_no_msa(shuffled(loot, SHUFFLE_SEED), "R")]
    jobs["orf250_E011__loot_E011"] = [chain("orf250_E011", "A"), chain("loot_E011", "R")]
    jobs["orf250_E011__loot_E011_nomsa"] = [chain("orf250_E011", "A"), rna_no_msa(loot, "R")]
    jobs["orf250_E011__lootshuf_nomsa"] = [chain("orf250_E011", "A"), rna_no_msa(shuffled(loot, SHUFFLE_SEED), "R")]
    os.makedirs(f"{W}/inputs_fold", exist_ok=True)
    for name, seqs in jobs.items():
        json.dump(job(name, seqs), open(f"{W}/inputs_fold/{name}.json", "w"))
    print(len(jobs), "complexes:", *jobs, sep="\n  ")


def stage_score(W):
    import numpy as np
    rows = []
    for d in sorted(glob.glob(f"{W}/fold/*/")):
        name = os.path.basename(d.rstrip("/"))
        for sj in sorted(glob.glob(f"{d}/seed-*_sample-*/*summary_confidences.json")):
            s = json.load(open(sj)); tag = os.path.basename(os.path.dirname(sj))
            conf = json.load(open(sj.replace("summary_confidences", "confidences")))
            chains = sorted(set(conf["token_chain_ids"]), key=conf["token_chain_ids"].index)
            tc = np.array(conf["token_chain_ids"]); pae = np.array(conf["pae"])
            cp = np.array(conf["contact_probs"])
            prot = np.isin(tc, ["A", "B"]); na = np.isin(tc, ["C", "D", "R"])
            row = dict(job=name, sample=tag, ranking_score=s["ranking_score"], iptm=s.get("iptm"), ptm=s["ptm"],
                       fraction_disordered=s["fraction_disordered"], has_clash=s["has_clash"], chains="".join(chains))
            if prot.any() and na.any():
                m = np.array(s["chain_pair_iptm"], dtype=float)
                pi = [i for i, c in enumerate(chains) if c in "AB"]; ni = [i for i, c in enumerate(chains) if c in "CDR"]
                row["iptm_protein_na"] = float(np.nanmean(m[np.ix_(pi, ni)]))
                row["pae_protein_na"] = float((pae[np.ix_(prot, na)].mean() + pae[np.ix_(na, prot)].mean()) / 2)
                row["contacts_protein_na"] = int((cp[np.ix_(prot, na)] >= 0.5).sum())
                row["na_tokens_in_contact"] = int((cp[np.ix_(prot, na)] >= 0.5).any(0).sum())
            if na.any():
                pl = np.array(conf["atom_plddts"]); ac = np.array(conf["atom_chain_ids"])
                row["plddt_na"] = float(pl[np.isin(ac, ["C", "D", "R"])].mean())
            rows.append(row)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("job", "sample"), k))
    with open(f"{W}/scores.tsv", "w") as f:
        w = csv.DictWriter(f, keys, delimiter="\t"); w.writeheader(); w.writerows(rows)
    print(len(rows), "samples of", len({r['job'] for r in rows}), "jobs ->", f"{W}/scores.tsv")


if __name__ == "__main__":
    {"data": stage_data, "fold": stage_fold, "score": stage_score}[sys.argv[1]](sys.argv[2])
