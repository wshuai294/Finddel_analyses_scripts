#!/usr/bin/env python
"""AlphaFold3 monomer folds of the giant protein g00802 (15,478 aa) as consecutive segments (<= 1,500 aa) plus one
alt-only segment (DEL_64 C-terminus).  Cuts sit in linkers (never inside a domain box, TM cluster or repeat module).

  inputs <work> [set]  write segments.tsv and one AF3 JSON per segment (inputs_data/); set = segments (default,
                 the 14 segment models) or alt_full (the whole DEL_64 protein, 4,151 aa, as ONE chain: below the
                 5,120 token limit of AlphaFold3, needs a large-memory GPU)
                 or bridges (7 windows across the segment cuts that truncate a fold unit)
  fold   <work>  copy each data-stage *_data.json (MSA + templates) to inputs_fold/
  score  <work>  ranking score, pTM, mean pLDDT per segment (scores.tsv), per-residue pLDDT (plddt_per_residue.csv),
                 top model CIF copied to models/<seg>.cif
"""
import csv, glob, json, os, shutil, sys

SRC = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_del64_protein/source_data"
ALPHA = set("ACDEFGHIKLMNPQRSTVWY")
# id, allele, start, end, contents, retained_in_alt
SEGS = [
    ("S01", "ref", 1, 1250, "TM1-2 (202-250), SpoT-like HD (273-933), TM3 (1028-1050)", "yes"),
    ("S02", "ref", 1251, 2250, "LspA-like Peptidase_A8 (1282-1429), TM4-14 (1340-2188)", "yes"),
    ("S03", "ref", 2251, 3500, "linker, no annotated domain", "yes"),
    ("S04", "ref", 3501, 4500, "TPR (3542-4032); alt retains 3501-4140", "partial"),
    ("S05", "ref", 4501, 5600, "HD-GYP 1 (4858-5010)", "no"),
    ("S06", "ref", 5601, 6700, "repeat modules (5656-6680)", "no"),
    ("S07", "ref", 6701, 7650, "repeat modules (7005-7590)", "no"),
    ("S08", "ref", 7651, 9150, "linker, no annotated domain", "no"),
    ("S09", "ref", 9151, 10650, "sigma70-like weak (9305-9574), PHP (9721-9825)", "no"),
    ("S10", "ref", 10651, 12150, "TM hairpin (10884-10935), HD-GYP 2 (11068-11324), 11706-11988 repeat", "no"),
    ("S11", "ref", 12151, 13450, "TM hairpin (13069-13120), 12885-13000 repeat copy", "no"),
    ("S12", "ref", 13451, 14950, "TrmB-like MTase (13555-13745), Radical SAM (14364-14524)", "no"),
    ("S13", "ref", 14951, 15478, "TM5-6 cluster, 6 TM helices (15159-15473)", "no"),
    ("A01", "alt", 3400, 4151, "alt-only: TPR (3542-4032) + ref 4033-4140 + 11 aa frameshift tail (4141-4151)", "yes"),
]
# the protein after DEL_64 as one chain (ref aa 1-4,140 + 11 out-of-frame residues)
SEGS_ALT_FULL = [
    ("F01", "alt", 1, 4151, "the whole DEL_64 protein as one chain", "yes"),
]
# windows across the segment cuts where a fold unit of the segment models touches the cut (bench/g00802_units_data.py,
# near_cut): the unit may be a fold truncated by the segmentation. Window edges sit in linkers or at unit boundaries.
SEGS_BRIDGES = [
    ("B01", "ref", 1010, 1757, "across cut 1250 (LspA-like unit U002)", "yes"),
    ("B02", "ref", 3050, 4250, "across cut 3500 (first TPR unit)", "partial"),
    ("B03", "ref", 6147, 7404, "across cut 6700 (repeat units on both sides)", "no"),
    ("B04", "ref", 7029, 7890, "across cut 7650 (beta unit at 7651)", "no"),
    ("B05", "ref", 8372, 9637, "across cut 9150 (the long helical unit ending at 9150)", "no"),
    ("B06", "ref", 10265, 11075, "across cut 10650 (unit at 10651, TM hairpin)", "no"),
    ("B07", "ref", 12928, 14146, "across cut 13450 (unit ending at 13450)", "no"),
]
SETS = {"segments": (SEGS, 1500), "alt_full": (SEGS_ALT_FULL, 5120), "bridges": (SEGS_BRIDGES, 1500)}       # set -> (segments, longest chain allowed)


def read_segments(W):
    """the segments of a work dir, from the segments.tsv that `inputs` wrote (so `score` follows the set)."""
    out = []
    for r in csv.DictReader(open(f"{W}/segments.tsv"), delimiter="\t"):
        a, b = map(int, r["aa_range"].split("-"))
        out.append((r["seg"], r["allele"], a, b, r["contents"], r["retained_in_alt"]))
    return out


def fasta(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">"))


def seqs():
    return {"ref": fasta(f"{SRC}/g00802_ref_protein.faa"), "alt": fasta(f"{SRC}/g00802_DEL_64_protein.faa")}


def segment_seq(S, allele, a, b):
    return S[allele][a - 1:b]


def inputs(W, which="segments"):
    segs, longest = SETS[which]
    S = seqs()
    assert len(S["ref"]) == 15478 and len(S["alt"]) == 4151, (len(S["ref"]), len(S["alt"]))
    os.makedirs(f"{W}/inputs_data", exist_ok=True)
    rows = []
    for sid, al, a, b, cont, ret in segs:
        s = segment_seq(S, al, a, b)
        assert len(s) == b - a + 1 <= longest and set(s) <= ALPHA, sid
        json.dump({"name": f"{sid}_{al}_{a}_{b}", "modelSeeds": [1], "dialect": "alphafold3", "version": 1,
                   "sequences": [{"protein": {"id": "A", "sequence": s}}]},
                  open(f"{W}/inputs_data/{sid}_{al}_{a}_{b}.json", "w"), indent=1)
        rows.append([sid, al, f"{a}-{b}", len(s), cont, ret])
    with open(f"{W}/segments.tsv", "w") as f:
        f.write("seg\tallele\taa_range\tlength\tcontents\tretained_in_alt\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    print(len(rows), "segments", [r[3] for r in rows])


def fold(W):
    os.makedirs(f"{W}/inputs_fold", exist_ok=True)
    for j in sorted(glob.glob(f"{W}/inputs_data/*.json")):
        n = os.path.basename(j)[:-5]
        d = glob.glob(f"{W}/data/{n.lower()}/{n.lower()}_data.json") or glob.glob(f"{W}/data/{n}/{n}_data.json")
        if not d:
            print("MISSING data stage output", n); continue
        shutil.copy(d[0], f"{W}/inputs_fold/{n}.json")
    print(len(glob.glob(f"{W}/inputs_fold/*.json")), "fold inputs")


def score(W):
    os.makedirs(f"{W}/models", exist_ok=True)
    out, res = [], []
    for sid, al, a, b, cont, ret in read_segments(W):
        n = f"{sid}_{al}_{a}_{b}"
        d = glob.glob(f"{W}/fold/{n.lower()}") or glob.glob(f"{W}/fold/{n}")
        if not d:
            print("no fold output", n); continue
        d = d[0]; base = os.path.basename(d)
        sc = json.load(open(f"{d}/{base}_summary_confidences.json"))
        cf = json.load(open(f"{d}/{base}_confidences.json"))
        rank = None
        rf = f"{d}/{base}_ranking_scores.csv"
        if os.path.exists(rf):
            rows = list(csv.DictReader(open(rf)))
            rank = max(float(r["ranking_score"]) for r in rows)
        # per-residue pLDDT = mean over atoms of each residue (atom_chain_ids / token map is absent: use atom order via CIF)
        pl = cf["atom_plddts"]
        res_pl = residue_plddt(f"{d}/{base}_model.cif", pl)
        shutil.copy(f"{d}/{base}_model.cif", f"{W}/models/{sid}.cif")
        out.append([sid, al, f"{a}-{b}", b - a + 1, rank, sc["ptm"], sum(pl) / len(pl), sc.get("fraction_disordered"), sc.get("has_clash")])
        for i, v in enumerate(res_pl):
            res.append([sid, a + i, v])
    with open(f"{W}/scores.tsv", "w") as f:
        f.write("seg\tallele\taa_range\tlength\tranking_score\tptm\tmean_plddt\tfraction_disordered\thas_clash\n")
        for r in out:
            f.write("\t".join(map(str, r)) + "\n")
    with open(f"{W}/plddt_per_residue.csv", "w") as f:
        f.write("seg,aa,plddt\n")
        for r in res:
            f.write(f"{r[0]},{r[1]},{r[2]:.2f}\n")
    print(len(out), "segments scored")


def residue_plddt(cif, atom_pl):
    """mean pLDDT per residue, atoms grouped by label_seq_id in the model CIF atom_site loop."""
    cols, rows, inloop = [], [], False
    for l in open(cif):
        if l.startswith("_atom_site."):
            cols.append(l.strip()); inloop = True
        elif inloop and (l.startswith("ATOM") or l.startswith("HETATM")):
            rows.append(l.split())
        elif inloop and rows and not (l.startswith("ATOM") or l.startswith("HETATM")):
            break
    k = cols.index("_atom_site.label_seq_id")
    assert len(rows) == len(atom_pl)
    by = {}
    for r, p in zip(rows, atom_pl):
        by.setdefault(int(r[k]), []).append(p)
    return [sum(by[i]) / len(by[i]) for i in sorted(by)]


if __name__ == "__main__":
    {"inputs": inputs, "fold": fold, "score": score}[sys.argv[1]](sys.argv[2].rstrip("/"), *sys.argv[3:4])
