#!/usr/bin/env python
"""Round 2 of the AlphaFold3 co-folding of the LOOT RNA (Rfam RF03000) with the CPR large serine recombinases.

Round 1 (bench/cpr_lsr_cofold.py, 2026-11-12) could not test "the LOOT acts on the LSR": the LOOT docked no better
than a shuffled RNA, but the control of the same run failed too (the LSR dimer was not placed on its own att DNA,
and the 60-bp duplex itself came out at pLDDT ~30). Round 2 therefore runs in two steps.

  ctrl  known serine recombinase - DNA complexes of the PDB, on this AlphaFold3 install:
          4KIS  LI (Listeria phage A118) integrase C-terminal domain on its attP half site
          1GDT  gamma-delta resolvase dimer on the 34-bp site I
        each with a shuffled duplex, plus two duplexes alone.
        Pass rule, fixed before the run: the cognate complex of BOTH entries reaches a protein - DNA ipTM >= 0.6 with
        a DNA pLDDT >= 60 in its top-ranked model. If the rule fails, the install / setup cannot place a recombinase
        on DNA and the LOOT folds are not run.
  loot  only after ctrl passes:
          E011 (LOOT 1.7 kb from the LSR) and E021 (0.3 kb, the closest curated pair);
          LSR monomer and dimer; the E011 dimer also on its attP with the LOOT (three partners);
          the LOOT with its own alignment (the 39 CPR hits + the 368 Rfam seed sequences + the AlphaFold3 hits,
          aligned to the RF03000 model) instead of the 12-sequence automatic one;
          controls: the shuffled LOOT, the LOOT without alignment, the LSR of an element without LOOT (E009).

stages
  prep   sequences, the LOOT alignments (A3M), single-chain JSONs of the new proteins (inputs_data/)
  ctrl   write the control complexes (inputs_ctrl/); needs the data stage of the new proteins
  loot   write the LOOT complexes (inputs_loot/)
  score  <set>: fold_<set>/ -> scores_<set>.tsv, protein - DNA and protein - RNA separately

usage: python bench/cpr_lsr_cofold_r2.py prep|ctrl|loot|score <work dir> [set]
"""
import csv
import glob
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpr_lsr_cofold as r1                                                     # noqa: E402
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))  # repo root: finddel.naming (stdlib only)
from finddel.naming import find_vcf

W1 = "/groups/banfield/projects/multienv/findel/cpr_elements/2026-11-09/lsr_cofold"          # round 1 (MSAs, RF03000.cm)
LOOT_HITS = f"{r1.ROOT}/summary/2026-11-06_50c1fe7/loot/loot_hits.fna"
MMCIF = "/groups/shared/db/alphafold3/mmcif_files"
CMBIN = "/home/shuaiw/miniconda3/envs/bakta_env/bin"
SEEDS, SHUFFLE_SEED = [1, 2, 3], 7

# the closest curated LOOT - LSR pair; the 492-aa LSR version (Resolvase + Recombinase domains, 24 of 30 records)
E021 = dict(genome="Sacchari_1", sample="RES_RHZ_22_07_14_D2_R1", rec="findel_REP_11", lsr=8, loot=(1727, 1839, "+"))
E011_LOOT = (r1.LOOT["start"], r1.LOOT["end"], r1.LOOT["strand"])

# PDB controls; every sequence is checked against the local mmCIF in prep
CTRL = {
    "li_ctd": dict(pdb="4kis", protein=(
        "RDRMVMGKIKRIEAGLPLTTAKGRTFGYDVIDTKLYINEEEAKQLRLIYDIFEEEQSITFLQKRLKKLGFKVRTYNRYNNWLTNDLYCGYVSYKDKVHVKGIHEPIIS"
        "EEQFYRVQEIFSRMGKNPNMNKESASLLNNLVVCSKCGLGFVHRRKDTVSRGKKYHYRYYSCKTYKHTHELEKCGNKIWRADKLEELIIDRVNNYSFASRNIDKEDEL"
        "DSLNEKLKIEHAKKKRLFDLYINGSYEVSELDSMMNDIDAQINYYEAQIEANEELKKNKKIQENLADLATVDFNSLEFREKQLYLKSLINKIYIDGEQVTIEWLLEHH"
        "HHHH"), copies=1, dna="attP_half",
        strands=(["GTTTAGTTCCTCGTTTTCTCTCGTTG"], ["CCAACGAGAGAAAACGAGGAACTAAA"])),
    "gd_res": dict(pdb="1gdt", protein=(
        "MRLFGYARVSTSQQSLDIQVRALKDAGVKANRIFTDKASGSSSDRKGLDLLRMKVEEGDVILVKKLDRLGRDTADMIQLIKEFDAQGVSIRFIDDGISTDGEMGKMVV"
        "TILSAVAQAERQRILERTNEGRQEAMAKGVVFGRKRKIDRDAVLNMWQQGLGASHISKTMNIARSTVYKVINESN"), copies=2, dna="siteI",
        # the crystal DNA is nicked at the crossover: chains C + D make the top strand, E + F the bottom strand
        strands=(["GCAGTGTCCGATAATTTATAAA", "TTATCGGACACTG"], ["CAGTGTCCGATAATTTATAAA", "TTATCGGACACTG"])),
}
csv.field_size_limit(10 ** 9)


def element_seq(e):
    vcf = find_vcf(f"{r1.RUN}/{e['genome']}/{e['sample']}_MG_PACBIO/{e['sample']}_MG_PACBIO")
    row = next(f for f in csv.reader(open(vcf), delimiter="\t") if len(f) > 4 and f[2] == e["rec"])
    return row[4].upper()[1:]                                    # ALT without the anchor base = the element


def loot_of(element, coords):
    start, end, strand = coords
    s = element[start - 1:end]
    return (s if strand == "+" else r1.rc(s)).replace("T", "U")


def orf_aa(el, e):
    key = f"{el}|{e['genome']}_{e['sample']}_{e['rec']}|{e['lsr']}"
    for r in csv.DictReader(open(f"{r1.SM}/orfs.tsv"), delimiter="\t"):
        if r["orf"] == key:
            return r["aa"].rstrip("*")
    raise SystemExit(f"ORF {key} not in orfs.tsv")


def read_stockholm(path):
    seq = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("//") or not line.strip():
            continue
        name, s = line.split()
        seq[name] = seq.get(name, "") + s
    return seq


def ungap(s):
    return re.sub(r"[^ACGU]", "", s.upper().replace("T", "U"))


def pool_sequences(W):
    """every LOOT sequence at hand: the CPR hits of the 2026-11-07 scan, the Rfam seed, the AlphaFold3 search hits"""
    pool = {}
    for n, s in r1.read_fasta(LOOT_HITS).items():
        pool.setdefault(ungap(s), f"cpr|{n}")
    for n, s in read_stockholm(f"{W}/rfam/RF03000.seed.sto").items():
        pool.setdefault(ungap(s), f"rfam_seed|{n}")
    d = json.load(open(glob.glob(f"{W1}/data/loot_E011/*_data.json")[0]))["sequences"][0]["rna"]
    for i, rec in enumerate((d.get("unpairedMsa") or "").split(">")[2:]):          # [1] is the query
        pool.setdefault(ungap("".join(rec.split("\n")[1:])), f"af3|{i}")
    return {s: n for s, n in pool.items() if len(s) >= 60}


def a3m(W, name, query, pool):
    """align query + pool to RF03000 and write the alignment in the query's coordinates (A3M)"""
    d = f"{W}/loot_msa"
    os.makedirs(d, exist_ok=True)
    seqs = [("query", query)] + [(f"s{i:04d}", s) for i, s in enumerate(sorted(pool)) if s != query]
    with open(f"{d}/{name}.fa", "w") as f:
        f.write("".join(f">{n}\n{s}\n" for n, s in seqs))
    subprocess.run([f"{CMBIN}/cmalign", "--outformat", "Pfam", "-o", f"{d}/{name}.sto", f"{W1}/RF03000.cm",
                    f"{d}/{name}.fa"], check=True, stdout=subprocess.DEVNULL)
    ali = read_stockholm(f"{d}/{name}.sto")
    q = ali["query"]
    out = [f">query\n{query}\n"]
    for n, s in seqs[1:]:
        row = "".join((c.upper().replace("T", "U") if c.isalpha() else "-") if qc.isalpha()
                      else (c.lower().replace("t", "u") if c.isalpha() else "")
                      for qc, c in zip(q, ali[n]))
        assert ungap(row) == s and sum(c.isupper() or c == "-" for c in row) == len(query), n
        out.append(f">{n}\n{row}\n")
    assert ungap(q) == query
    open(f"{d}/{name}.a3m", "w").write("".join(out))
    return "".join(out), len(seqs) - 1


def cm_check(W, name, seq):
    d = f"{W}/loot_msa"
    open(f"{d}/{name}.query.fa", "w").write(f">{name}\n{seq}\n")
    subprocess.run([f"{CMBIN}/cmsearch", "--tblout", f"{d}/{name}.tbl", f"{W1}/RF03000.cm", f"{d}/{name}.query.fa"],
                   check=True, stdout=subprocess.DEVNULL)
    hit = [l.split() for l in open(f"{d}/{name}.tbl") if not l.startswith("#")]
    assert hit and hit[0][9] == "+", f"{name}: no RF03000 hit on the + strand"
    return f"RF03000 {hit[0][14]} bits, model {hit[0][5]}-{hit[0][6]}, strand {hit[0][9]}"


def duplex(strands):
    return "".join(strands[0]), "".join(strands[1])


def materials(W, build=False):
    seqs = {}                                                    # name -> (kind, sequence, note)
    for name, c in CTRL.items():
        cif = re.sub(r"\s", "", open(f"{MMCIF}/{c['pdb']}.cif").read())
        assert c["protein"] in cif, f"{name}: protein differs from {c['pdb']}"
        for s in c["strands"][0] + c["strands"][1]:
            assert s in cif, f"{name}: DNA strand {s} not in {c['pdb']}"
        top, bottom = duplex(c["strands"])
        seqs[name] = ("protein", c["protein"], f"PDB {c['pdb'].upper()}, as deposited")
        seqs[f"{c['dna']}_top"] = ("DNA", top, f"PDB {c['pdb'].upper()}")
        seqs[f"{c['dna']}_bottom"] = ("DNA", bottom, f"PDB {c['pdb'].upper()}")
    seqs["lsr_E021"] = ("protein", orf_aa("E021", E021), f"{E021['genome']} {E021['sample']} {E021['rec']} ORF {E021['lsr']}")
    e11 = r1.ELEMENTS["E011"]
    loots = {"loot_E011": loot_of(element_seq(e11), E011_LOOT), "loot_E021": loot_of(element_seq(E021), E021["loot"])}
    msa = {}
    if build:
        os.makedirs(f"{W}/loot_msa", exist_ok=True)
        pool = pool_sequences(W)
    for name, s in loots.items():
        note = f"element {name[-4:]}"
        if build:
            msa[name], n = a3m(W, name, s, pool)
            note += f"; {cm_check(W, name, s)}; own alignment {n} sequences"
        else:
            msa[name] = open(f"{W}/loot_msa/{name}.a3m").read()
        seqs[name] = ("RNA", s, note)
        seqs[name.replace("loot", "lootshuf")] = ("RNA", r1.shuffled(s, SHUFFLE_SEED), "shuffled, no alignment")
    if build:
        with open(f"{W}/materials.tsv", "w") as f:
            f.write("name\tkind\tlength\tsequence\tnote\n")
            for k, (kind, s, note) in seqs.items():
                f.write(f"{k}\t{kind}\t{len(s)}\t{s}\t{note}\n")
    return seqs, msa


def job(name, seqs):
    return dict(name=name, modelSeeds=SEEDS, sequences=seqs, dialect="alphafold3", version=1)


def stage_prep(W):
    seqs, msa = materials(W, build=True)
    os.makedirs(f"{W}/inputs_data", exist_ok=True)
    for k in ["li_ctd", "gd_res", "lsr_E021"]:
        json.dump(job(k, [{"protein": {"id": "A", "sequence": seqs[k][1]}}]), open(f"{W}/inputs_data/{k}.json", "w"),
                  indent=1)
    print(open(f"{W}/materials.tsv").read())


def chain(W, name, ids):
    f = glob.glob(f"{W}/data/{name}/*_data.json") or glob.glob(f"{W1}/data/{name}/*_data.json")
    d = json.load(open(f[0]))["sequences"][0]
    kind = next(iter(d)); c = dict(d[kind]); c["id"] = ids
    return {kind: c}


def dna(top, bottom=None, ids=("C", "D")):
    return [{"dna": {"id": ids[0], "sequence": top}}, {"dna": {"id": ids[1], "sequence": bottom or r1.rc(top)}}]


def rna(seq, msa=""):
    return {"rna": {"id": "R", "sequence": seq, "unpairedMsa": msa}}


def write_jobs(W, tag, jobs):
    os.makedirs(f"{W}/inputs_{tag}", exist_ok=True)
    for name, seqs in jobs.items():
        json.dump(job(name, seqs), open(f"{W}/inputs_{tag}/{name}.json", "w"))
    print(len(jobs), "complexes:", *jobs, sep="\n  ")


def stage_ctrl(W):
    seqs, _ = materials(W)
    jobs = {}
    for name, c in CTRL.items():
        ids = ["A", "B"][:c["copies"]]
        top, bottom = seqs[f"{c['dna']}_top"][1], seqs[f"{c['dna']}_bottom"][1]
        tag = f"{name}_x2" if c["copies"] == 2 else name
        jobs[f"{tag}__{c['dna']}"] = [chain(W, name, ids)] + dna(top, bottom)
        jobs[f"{tag}__{c['dna']}shuf"] = [chain(W, name, ids)] + dna(r1.shuffled(top, SHUFFLE_SEED))
        jobs[f"{c['dna']}__duplex_alone"] = dna(top, bottom)
    jobs["attB_E011__duplex_alone"] = dna(r1.site("E011")["attB"])
    write_jobs(W, "ctrl", jobs)


def stage_loot(W):
    seqs, msa = materials(W)
    attp = r1.site("E011")["attP"]
    jobs = {}
    for el in ["E011", "E021"]:
        loot, shuf = seqs[f"loot_{el}"][1], seqs[f"lootshuf_{el}"][1]
        jobs[f"loot_{el}__alone_own"] = [rna(loot, msa[f"loot_{el}"])]
        jobs[f"lootshuf_{el}__alone"] = [rna(shuf)]
        for n, ids in [("", "A"), ("_x2", ["A", "B"])]:
            jobs[f"lsr_{el}{n}__loot_{el}_own"] = [chain(W, f"lsr_{el}", ids), rna(loot, msa[f"loot_{el}"])]
            jobs[f"lsr_{el}{n}__lootshuf_{el}"] = [chain(W, f"lsr_{el}", ids), rna(shuf)]
        jobs[f"lsr_{el}_x2__loot_{el}_nomsa"] = [chain(W, f"lsr_{el}", ["A", "B"]), rna(loot)]
    loot, shuf = seqs["loot_E011"][1], seqs["lootshuf_E011"][1]
    jobs["lsr_E011_x2__attP_E011__loot_E011_own"] = [chain(W, "lsr_E011", ["A", "B"])] + dna(attp) + \
        [rna(loot, msa["loot_E011"])]
    jobs["lsr_E011_x2__attP_E011__lootshuf_E011"] = [chain(W, "lsr_E011", ["A", "B"])] + dna(attp) + [rna(shuf)]
    jobs["lsr_E009_x2__loot_E011_own"] = [chain(W, "lsr_E009", ["A", "B"]), rna(loot, msa["loot_E011"])]
    write_jobs(W, "loot", jobs)


def stage_score(W, tag):
    import numpy as np
    kinds = {"protein": ["A", "B"], "dna": ["C", "D"], "rna": ["R"]}
    rows = []
    for d in sorted(glob.glob(f"{W}/fold_{tag}/*/")):
        name = os.path.basename(d.rstrip("/"))
        for sj in sorted(glob.glob(f"{d}/seed-*_sample-*/*summary_confidences.json")):
            s = json.load(open(sj))
            conf = json.load(open(sj.replace("summary_confidences", "confidences")))
            tc = np.array(conf["token_chain_ids"]); ac = np.array(conf["atom_chain_ids"])
            chains = sorted(set(tc), key=list(tc).index)
            pae = np.array(conf["pae"]); cp = np.array(conf["contact_probs"]); pl = np.array(conf["atom_plddts"])
            m = np.array(s["chain_pair_iptm"], dtype=float)
            row = dict(job=name, sample=os.path.basename(os.path.dirname(sj)), chains="".join(chains),
                       ranking_score=s["ranking_score"], iptm=s.get("iptm"), ptm=s["ptm"], has_clash=s["has_clash"])
            for k, ids in kinds.items():
                if np.isin(ac, ids).any():
                    row[f"plddt_{k}"] = float(pl[np.isin(ac, ids)].mean())
            if "A" in chains and "B" in chains:
                row["iptm_protein_protein"] = float(m[chains.index("A"), chains.index("B")])
            p = np.isin(tc, kinds["protein"])
            for k in ("dna", "rna"):
                n = np.isin(tc, kinds[k])
                if not (p.any() and n.any()):
                    continue
                pi = [i for i, c in enumerate(chains) if c in kinds["protein"]]
                ni = [i for i, c in enumerate(chains) if c in kinds[k]]
                row[f"iptm_protein_{k}"] = float(np.nanmax(m[np.ix_(pi, ni)]))
                row[f"pae_protein_{k}"] = float((pae[np.ix_(p, n)].mean() + pae[np.ix_(n, p)].mean()) / 2)
                row[f"contacts_protein_{k}"] = int((cp[np.ix_(p, n)] >= 0.5).sum())
                row[f"{k}_tokens_in_contact"] = int((cp[np.ix_(p, n)] >= 0.5).any(0).sum())
            rows.append(row)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("job", "sample", "chains"), k))
    with open(f"{W}/scores_{tag}.tsv", "w") as f:
        w = csv.DictWriter(f, keys, delimiter="\t"); w.writeheader(); w.writerows(rows)
    print(len(rows), "samples of", len({r['job'] for r in rows}), "jobs ->", f"{W}/scores_{tag}.tsv")
    if tag == "ctrl":
        ok = True
        for name, c in CTRL.items():
            j = (f"{name}_x2" if c["copies"] == 2 else name) + f"__{c['dna']}"
            top = max((r for r in rows if r["job"] == j), key=lambda r: r["ranking_score"])
            good = top["iptm_protein_dna"] >= 0.6 and top["plddt_dna"] >= 60
            ok &= good
            print(f"control {j}: top model protein-DNA ipTM {top['iptm_protein_dna']:.2f}, DNA pLDDT "
                  f"{top['plddt_dna']:.0f} -> {'pass' if good else 'FAIL'}")
        print("CONTROL", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    stage, W = sys.argv[1], sys.argv[2]
    if stage == "score":
        stage_score(W, sys.argv[3])
    else:
        {"prep": stage_prep, "ctrl": stage_ctrl, "loot": stage_loot}[stage](W)
