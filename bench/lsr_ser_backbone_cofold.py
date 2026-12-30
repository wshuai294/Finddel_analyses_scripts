#!/usr/bin/env python
"""AlphaFold3 co-folding of the conserved backbone proteins of tRNA-Ser integrative elements.

Question: do the small ORF (123-190 aa, no Pfam hit, directly upstream of the LSR on its strand) and the 71-aa HTH
regulator (opposite strand) co-fold with the large serine recombinase (LSR)? Hypothesis: the small ORF is a partner of
the LSR (e.g. a recombination directionality factor). A prediction is a hypothesis: every cognate pair has controls in
the same run (non-cognate A / B swaps, shuffled small ORF, monomers).

Families: A = CPR.a2o_oxi_1722.INS_10, B = DES.wwtp_slu1_427.REP_6.rem, C = CPR.bnr_1_277.INS_10 (family B member).
Proteins come from pyrodigal -p meta on occupied.fa (element + 400 bp host flank, so the LSR is full length);
copied to <work dir>/occ.faa / occ.gff; ORF ids below are the pyrodigal ids of that run.

stages
  data   one single-chain JSON per unique polymer (inputs_data/); AlphaFold3 --norun_inference adds the MSAs
  fold   build complexes (inputs_fold/), MSAs embedded from data/; shuffled chains carry empty MSAs
  score  scores_by_sample.tsv (one row per seed x sample) and scores.tsv (one row per complex: top-ranked model +
         spread over the 15 models and over the 3 seed-best models); chains.tsv lists chain id -> component

usage: python bench/lsr_ser_backbone_cofold.py data|fold|score <work dir>
"""
import csv
import glob
import json
import os
import random
import sys

SEEDS, SHUFFLE_SEED, CONTACT_A = [1, 2, 3], 7, 4.0
ORFS = {  # component -> (element, pyrodigal ORF number in occ.gff)
    "lsr_A": ("CPR.a2o_oxi_1722.INS_10", 6), "sm_A": ("CPR.a2o_oxi_1722.INS_10", 5), "hth_A": ("CPR.a2o_oxi_1722.INS_10", 4),
    "lsr_B": ("DES.wwtp_slu1_427.REP_6.rem", 7), "sm_B": ("DES.wwtp_slu1_427.REP_6.rem", 6),
    "hth_B": ("DES.wwtp_slu1_427.REP_6.rem", 5),
    "lsr_C": ("CPR.bnr_1_277.INS_10", 1), "sm_C": ("CPR.bnr_1_277.INS_10", 2),
}


def shuffled(s, seed):
    b = list(s); random.Random(seed).shuffle(b)
    return "".join(b)


def proteins(W):
    seq, name = {}, None
    for line in open(f"{W}/occ.faa"):
        if line.startswith(">"):
            name = line[1:].split()[0]; seq[name] = []
        else:
            seq[name].append(line.strip())
    seq = {k: "".join(v).rstrip("*") for k, v in seq.items()}
    return {c: seq[f"{el}_{n}"] for c, (el, n) in ORFS.items()}


def job(name, seqs):
    return dict(name=name, modelSeeds=SEEDS, sequences=seqs, dialect="alphafold3", version=1)


def stage_data(W):
    prot = proteins(W)
    os.makedirs(f"{W}/inputs_data", exist_ok=True)
    with open(f"{W}/materials.tsv", "w") as f:
        f.write("name\tlength\tsequence\n")
        for k, v in prot.items():
            f.write(f"{k}\t{len(v)}\t{v}\n")
            json.dump(job(k.lower(), [{"protein": {"id": "A", "sequence": v}}]),
                      open(f"{W}/inputs_data/{k.lower()}.json", "w"), indent=1)
    print(open(f"{W}/materials.tsv").read())


def complexes():
    """name -> list of (component, copies); a component 'X_shuf' is the shuffled sequence of X"""
    c = {}
    for F in "AB":
        c[f"{F}_lsr_sm"] = [(f"lsr_{F}", 1), (f"sm_{F}", 1)]
        c[f"{F}_lsr_hth"] = [(f"lsr_{F}", 1), (f"hth_{F}", 1)]
        c[f"{F}_sm_hth"] = [(f"sm_{F}", 1), (f"hth_{F}", 1)]
        c[f"{F}_lsr_sm_hth"] = [(f"lsr_{F}", 1), (f"sm_{F}", 1), (f"hth_{F}", 1)]
        c[f"{F}_sm_x2"] = [(f"sm_{F}", 2)]
        c[f"{F}_hth_x2"] = [(f"hth_{F}", 2)]
        c[f"{F}_lsr_smshuf"] = [(f"lsr_{F}", 1), (f"sm_{F}_shuf", 1)]
        for k in ("lsr", "sm", "hth"):
            c[f"{F}_{k}_mono"] = [(f"{k}_{F}", 1)]
    c["swap_lsrA_smB"] = [("lsr_A", 1), ("sm_B", 1)]
    c["swap_lsrB_smA"] = [("lsr_B", 1), ("sm_A", 1)]
    c["swap_lsrA_hthB"] = [("lsr_A", 1), ("hth_B", 1)]
    c["swap_lsrB_hthA"] = [("lsr_B", 1), ("hth_A", 1)]
    c["C_lsr_sm"] = [("lsr_C", 1), ("sm_C", 1)]
    c["A_lsr_x2_sm_x2"] = [("lsr_A", 2), ("sm_A", 2)]
    return c


def stage_fold(W):
    prot = proteins(W)
    ids = iter("ABCDEFGH")

    def chain(comp, n):
        shuf = comp.endswith("_shuf")
        base = comp[:-5] if shuf else comp
        cid = [next(ids) for _ in range(n)]
        cid = cid[0] if n == 1 else cid
        if shuf:
            return {"protein": {"id": cid, "sequence": shuffled(prot[base], SHUFFLE_SEED), "unpairedMsa": "",
                                "pairedMsa": "", "templates": []}}
        d = json.load(open(glob.glob(f"{W}/data/{base.lower()}/*_data.json")[0]))["sequences"][0]
        c = dict(d["protein"]); c["id"] = cid
        return {"protein": c}

    os.makedirs(f"{W}/inputs_fold", exist_ok=True)
    rows = []
    for name, comps in complexes().items():
        ids = iter("ABCDEFGH")
        seqs = [chain(c, n) for c, n in comps]
        json.dump(job(name.lower(), seqs), open(f"{W}/inputs_fold/{name.lower()}.json", "w"))
        for (c, n), s in zip(comps, seqs):
            i = s["protein"]["id"]
            for x in ([i] if isinstance(i, str) else i):
                rows.append((name.lower(), x, c, len(s["protein"]["sequence"])))
    with open(f"{W}/chains.tsv", "w") as f:
        f.write("job\tchain\tcomponent\tlength\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    print(len(complexes()), "complexes:", *complexes(), sep="\n  ")


def read_cif(path):
    """heavy-atom coordinates per chain and residue from an AF3 model.cif"""
    import numpy as np
    cols, rows, inloop = [], [], False
    for line in open(path):
        if line.startswith("_atom_site."):
            cols.append(line.strip()); inloop = True
        elif inloop and line.startswith(("ATOM", "HETATM")):
            rows.append(line.split())
        elif inloop and rows and not line.startswith(("ATOM", "HETATM")):
            break
    ix = {c: i for i, c in enumerate(cols)}
    ch = np.array([r[ix["_atom_site.label_asym_id"]] for r in rows])
    res = np.array([int(r[ix["_atom_site.label_seq_id"]]) for r in rows])
    xyz = np.array([[float(r[ix[f"_atom_site.Cartn_{a}"]]) for a in "xyz"] for r in rows])
    el = np.array([r[ix["_atom_site.type_symbol"]] for r in rows])
    keep = el != "H"
    return ch[keep], res[keep], xyz[keep]


def stage_score(W):
    import numpy as np
    comp = {}
    for r in csv.DictReader(open(f"{W}/chains.tsv"), delimiter="\t"):
        comp[(r["job"], r["chain"])] = r["component"]
    rows = []
    for d in sorted(glob.glob(f"{W}/fold/*/")):
        name = os.path.basename(d.rstrip("/"))
        for sj in sorted(glob.glob(f"{d}/seed-*_sample-*/*summary_confidences.json")):
            s = json.load(open(sj)); sd = os.path.dirname(sj); tag = os.path.basename(sd)
            conf = json.load(open(sj.replace("summary_confidences", "confidences")))
            tc = np.array(conf["token_chain_ids"]); pae = np.array(conf["pae"])
            chains = sorted(set(tc), key=list(tc).index)
            row = dict(job=name, sample=tag, seed=tag.split("_")[0].replace("seed-", ""),
                       ranking_score=s["ranking_score"], iptm=s.get("iptm"), ptm=s["ptm"],
                       fraction_disordered=s["fraction_disordered"], has_clash=s["has_clash"],
                       chains="|".join(f"{c}={comp.get((name, c), '?')}" for c in chains))
            pl = np.array(conf["atom_plddts"]); ac = np.array(conf["atom_chain_ids"])
            for c in chains:
                row[f"plddt_{c}"] = round(float(pl[ac == c].mean()), 2)
            if len(chains) > 1:
                cm = np.array(s["chain_pair_iptm"], dtype=float)
                pm = np.array(s["chain_pair_pae_min"], dtype=float)
                row["chain_pair_iptm"] = ";".join(f"{chains[i]}{chains[j]}={cm[i, j]:.2f}"
                                                  for i in range(len(chains)) for j in range(i + 1, len(chains)))
                row["chain_pair_pae_min"] = ";".join(f"{chains[i]}{chains[j]}={min(pm[i, j], pm[j, i]):.2f}"
                                                     for i in range(len(chains)) for j in range(i + 1, len(chains)))
                off = [min(pm[i, j], pm[j, i]) for i in range(len(chains)) for j in range(i + 1, len(chains))]
                row["min_interchain_pae"] = min(off)
                # mean PAE per chain pair over all tokens
                row["mean_interchain_pae"] = ";".join(
                    f"{chains[i]}{chains[j]}={(pae[np.ix_(tc == chains[i], tc == chains[j])].mean() + pae[np.ix_(tc == chains[j], tc == chains[i])].mean()) / 2:.2f}"
                    for i in range(len(chains)) for j in range(i + 1, len(chains)))
                cif = glob.glob(f"{sd}/*_model.cif")[0]
                ch, res, xyz = read_cif(cif)
                cont, total = [], 0
                for i in range(len(chains)):
                    for j in range(i + 1, len(chains)):
                        a, b = ch == chains[i], ch == chains[j]
                        D = np.linalg.norm(xyz[a][:, None, :] - xyz[b][None, :, :], axis=2)
                        hit = D <= CONTACT_A
                        ra, rb = res[a], res[b]
                        n = len({(int(x), int(y)) for x, y in zip(ra[np.nonzero(hit)[0]], rb[np.nonzero(hit)[1]])})
                        cont.append(f"{chains[i]}{chains[j]}={n}"); total += n
                row["contacts_residue_pairs_4A"] = ";".join(cont)
                row["contacts_total"] = total
            rows.append(row)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("job", "sample", "seed", "chains"), k))
    with open(f"{W}/scores_by_sample.tsv", "w") as f:
        w = csv.DictWriter(f, keys, delimiter="\t"); w.writeheader(); w.writerows(rows)
    out = []
    for name in sorted({r["job"] for r in rows}):
        rs = [r for r in rows if r["job"] == name]
        top = dict(max(rs, key=lambda r: r["ranking_score"]))
        rk = np.array([r["ranking_score"] for r in rs])
        top["n_models"] = len(rs)
        top["ranking_mean"], top["ranking_sd"] = round(float(rk.mean()), 3), round(float(rk.std()), 3)
        top["ranking_min"], top["ranking_max"] = round(float(rk.min()), 3), round(float(rk.max()), 3)
        ip = [r["iptm"] for r in rs if r.get("iptm") is not None]
        if ip:
            top["iptm_mean"], top["iptm_sd"] = round(float(np.mean(ip)), 3), round(float(np.std(ip)), 3)
            top["iptm_min"], top["iptm_max"] = round(float(np.min(ip)), 3), round(float(np.max(ip)), 3)
        best = {}
        for r in rs:
            if r["seed"] not in best or r["ranking_score"] > best[r["seed"]]["ranking_score"]:
                best[r["seed"]] = r
        sb = [best[k]["ranking_score"] for k in sorted(best)]
        top["seed_best_ranking"] = ";".join(f"{x:.3f}" for x in sb)
        sbi = [best[k]["iptm"] for k in sorted(best) if best[k].get("iptm") is not None]
        if sbi:
            top["seed_best_iptm"] = ";".join(f"{x:.2f}" for x in sbi)
        out.append(top)
    keys = sorted({k for r in out for k in r}, key=lambda k: (k not in ("job", "sample", "seed", "chains"), k))
    with open(f"{W}/scores.tsv", "w") as f:
        w = csv.DictWriter(f, keys, delimiter="\t"); w.writeheader(); w.writerows(out)
    print(len(rows), "samples of", len(out), "complexes ->", f"{W}/scores.tsv", f"{W}/scores_by_sample.tsv")


if __name__ == "__main__":
    {"data": stage_data, "fold": stage_fold, "score": stage_score}[sys.argv[1]](sys.argv[2])
