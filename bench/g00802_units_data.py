#!/usr/bin/env python
"""Data step for the g00802 complete-protein figure: fold units from AF3 PAE, annotation, per-unit renders.

Usage (sv_bench python):  g00802_units_data.py {units|annotate|render|all}
Each step caches its result in SCR and can be re-run; positions are 1-based closed.
"""
import csv, glob, json, os, re, subprocess, sys, shutil, pickle
import numpy as np
import networkx as nx
from networkx.algorithms.community import greedy_modularity_communities

# ---- parameters -----------------------------------------------------------------------------
PAE_CUTOFF = 8.0        # A: residues i, j are linked when symmetrised PAE is below this (pae_to_domains default 5, raised: see report)
PAE_POWER = 1.0         # edge weight = 1 / pae ** PAE_POWER
GRAPH_RESOLUTION = 0.3  # resolution of greedy modularity clustering (default 1, lowered: 1 splits one annotated domain in 3)
MIN_UNIT_RES = 40       # minimum residues of a cluster to be a unit
MIN_UNIT_PLDDT = 50.0   # minimum mean pLDDT of a cluster to be a unit
NEAR_CUT = 15           # a unit residue within this many residues of a segment cut = near_cut
DOMAIN_FRAC = 0.8       # fraction of an annotated domain that must lie in one unit
REPEAT_FRAC = 0.5       # fraction of a unit inside the repeat modules for class repeat
REPEAT_SPAN = (5656, 7590)  # aa range of the repeat modules U1-U3 (+ copy region)
MEMBRANE_FRAC = 0.5     # fraction of unit residues in TM helices for membrane_unit
FS_START, FS_END = 4141, 4151  # alt frameshift residues
BREAKPOINT = 4140       # last reference residue kept in alt
DRAW_MIN_PLDDT = 50.0   # residues of a unit with pLDDT below this are not drawn
DRAW_GAP = 6            # gaps of fewer residues between drawn stretches are drawn too
PX_PER_A = 8.0          # pixels per Angstrom, common to all renders
MARGIN_A = 2.0          # margin around the drawn atoms, Angstrom
VIEW_ORTHO = 1          # last element of cmd.set_view (orthoscopic flag)
FOV = 20.0              # perspective-off field of view used to derive the camera height
FS_PROB, FS_QTM = 0.9, 0.5  # foldseek name thresholds
DESIGNED_RE = r"design|de novo|synthetic|consensus"  # a hit whose description matches is a designed / synthetic entry, skipped for naming
# Explicit exclusions for hits that the regex cannot see: PDB / AFDB entries that are designed proteins or have no natural-protein description.
# Reviewed by eye against the hit descriptions of the novel units (target -> description as given by foldseek).
EXCLUDED_DESIGNED = {   # keyed by PDB entry id (all assemblies / chains of the entry)
    "6xns": "C3_crown-05 (designed crown-shaped protein, no natural-protein description)",
    "8ump": "T33-ml35 - Designed Tetrahedral Protein",
    "5cwj": "Crystal structure of de novo designed helical repeat protein DHR49",
    "5cwh": "Crystal structure of de novo designed helical repeat protein DHR14",
    "5cwf": "Crystal structure of de novo designed helical repeat protein DHR8",
}
SHORT_MAX = 28           # max characters of short_name
THREADS = 8
COLORS = {"regulatory": "#009E73", "membrane": "#0072B2", "enzyme": "#E69F00", "tpr": "#CC79A7",
          "repeat": "#F0E442", "novel": "#56B4E9", "tm": "#111111", "frameshift": "#D55E00"}
CUTS = [1250, 2250, 3500, 4500, 5600, 6700, 7650, 9150, 10650, 12150, 13450, 14950]

# ---- paths ----------------------------------------------------------------------------------
W = "/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-11-24_g00802_af3"
W2 = "/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-12-07_g00802_af3_bridges"  # bridge windows B01-B07 across the segment cuts
D = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_del64_protein/source_data"
SCR = "/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-12-07_g00802_units"
O = "/groups/banfield/projects/multienv/findel/bench/figures/g00802_complete_protein/source_data"
PYMOL = "/home/shuaiw/miniconda3/envs/pymol/bin/pymol"
MKDSSP = "/shared/software/bin/mkdssp"
FOLDSEEK = "/shared/software/bin/foldseek"
USALIGN = "/shared/software/bin/USalign"
FS_DBS = {"pdb": "/shared/db/foldseek/latest/db/pdb", "alphafold_swissprot": "/shared/db/foldseek/latest/db/alphafold_swissprot"}
for d in (SCR, O, O + "/renders", SCR + "/unit_pdb"):
    os.makedirs(d, exist_ok=True)

def readcsv(p):
    with open(p) as f: return list(csv.DictReader(f))
def writecsv(p, rows, cols=None):
    cols = cols or list(rows[0].keys())
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for r in rows: w.writerow({c: r.get(c, "") for c in cols})
def ranges(aas):
    aas = sorted(aas); out = []
    for a in aas:
        if out and out[-1][1] == a - 1: out[-1][1] = a
        else: out.append([a, a])
    return out
def rstr(rs): return ";".join(f"{a}-{b}" for a, b in rs)

TRUE_C = 15478          # last aa of the reference protein (a true terminus, not a window edge)
SEGS = []
for _w in (W, W2):
    for s in csv.DictReader(open(_w + "/segments.tsv"), delimiter="\t"):
        a, b = s["aa_range"].split("-"); s["start"], s["end"] = int(a), int(b); s["length"] = int(s["length"]); s["w"] = _w
        SEGS.append(s)
SEGD = {s["seg"]: s for s in SEGS}
def model_path(seg): return f"{SEGD[seg]['w']}/models/{seg}.cif"
def is_bridge(seg): return seg.startswith("B")
def edge_dist(seg, a):
    """Distance (residues) from aa a to the nearest edge of the model window of seg; true termini (aa 1, aa 15478 of ref) are no edges."""
    s = SEGD[seg]; d = []
    if not (s["allele"] == "ref" and s["start"] == 1): d.append(a - s["start"])
    if not (s["allele"] == "ref" and s["end"] == TRUE_C) and not (s["allele"] == "alt"): d.append(s["end"] - a)
    return min(d) if d else 10 ** 6

def tm_set():
    ref, alt = set(), set()
    for r in readcsv(D + "/tm_helices.csv"):
        (ref if r["protein"] == "ref" else alt).update(range(int(r["start_aa"]), int(r["end_aa"]) + 1))
    return ref, alt

def load_plddt():
    p = {}
    for w in (W, W2):
        for r in readcsv(w + "/plddt_per_residue.csv"): p[(r["seg"], int(r["aa"]))] = float(r["plddt"])
    return p

# ---- step units -----------------------------------------------------------------------------
def parse_seg(seg):
    """PAE graph clustering of one model; returns candidate units (>= MIN_UNIT_RES residues, mean pLDDT >= MIN_UNIT_PLDDT)."""
    plddt = load_plddt(); s = SEGD[seg]
    js = json.load(open(glob.glob(f"{s['w']}/fold/{seg}_*/{seg}_*_confidences.json")[0]))
    pae = np.array(js["pae"], float); n = s["length"]
    assert pae.shape == (n, n), (seg, pae.shape)
    assert len(js["token_res_ids"]) == n
    sym = (pae + pae.T) / 2
    ii, jj = np.where(np.triu(sym < PAE_CUTOFF, 1))
    G = nx.Graph(); G.add_nodes_from(range(n))
    G.add_weighted_edges_from(zip(ii.tolist(), jj.tolist(), (1.0 / np.maximum(sym[ii, jj], 0.1) ** PAE_POWER).tolist()))
    comms = greedy_modularity_communities(G, weight="weight", resolution=GRAPH_RESOLUTION)
    pl = np.array([plddt[(seg, s["start"] + i)] for i in range(n)])
    out = []
    for c in comms:
        c = sorted(c)
        if len(c) >= MIN_UNIT_RES and pl[c].mean() >= MIN_UNIT_PLDDT:
            aa = [s["start"] + i for i in c]
            out.append(dict(seg=seg, allele=s["allele"], aa=aa, mean_plddt=float(pl[c].mean()),
                            margin=min(edge_dist(seg, a_) for a_ in aa) if s["allele"] == "ref" else None))
    print(f"{seg}: {len(ii)} edges, {len(comms)} clusters, {len(out)} candidate units", flush=True)
    return out

def step_units():
    from multiprocessing import Pool
    with Pool(THREADS) as pool: parts = pool.map(parse_seg, [s["seg"] for s in SEGS], chunksize=1)
    units = [u for part in parts for u in part]
    pickle.dump(units, open(SCR + "/units_raw.pkl", "wb"))
    return units

def get_units():
    p = SCR + "/units_raw.pkl"
    return pickle.load(open(p, "rb")) if os.path.exists(p) else step_units()

SELROWS = []
def select_units(cands):
    """Greedy selection of reference candidates by descending edge margin (ties: mean pLDDT, then start); see report."""
    plddt = load_plddt(); order = sorted(range(len(cands)), key=lambda i: (-cands[i]["margin"], -cands[i]["mean_plddt"], min(cands[i]["aa"])))
    owner = {}; sel = []; rows = {}
    for i in order:
        c = cands[i]; aa = c["aa"]; shared = [a for a in aa if a in owner]
        dec, cov, keep = "accepted", "", aa
        if shared:
            cnt = {}
            for a in shared: cnt[owner[a]] = cnt.get(owner[a], 0) + 1
            cov = max(cnt, key=cnt.get)
            keep = [a for a in aa if a not in owner]
            dec = "trimmed" if (len(shared) / len(aa) < 0.2 and len(keep) >= MIN_UNIT_RES) else "rejected"
        if dec != "rejected":
            u = dict(seg=c["seg"], allele="ref", aa=keep, mean_plddt=float(np.mean([plddt[(c["seg"], a)] for a in keep])), cand=i)
            sel.append(u)
            for a in keep: owner[a] = i
        rows[i] = (dec, cov)
    return sel, rows

def build_tables():
    """Assign ids, residue classes. Returns (unit rows, residue rows)."""
    plddt = load_plddt(); tmref, tmalt = tm_set()
    raw = get_units()
    cands = [u for u in raw if u["allele"] == "ref"]
    cands = [dict(u, cand=i) for i, u in enumerate(cands)]
    refsel, decisions = select_units(cands)
    ref = sorted(refsel, key=lambda u: min(u["aa"]))
    alt = sorted([u for u in raw if u["allele"] == "alt"], key=lambda u: min(u["aa"]))
    for i, u in enumerate(ref, 1): u["unit_id"] = f"U{i:03d}"
    for i, u in enumerate(alt, 1): u["unit_id"] = f"A{i:03d}"
    allu = ref + alt
    idof = {u["cand"]: u["unit_id"] for u in ref}
    SELROWS.clear()
    for i, c in enumerate(cands):
        dec, cov = decisions[i]
        SELROWS.append(dict(model=c["seg"], ranges=rstr(ranges(c["aa"])), n_res=len(c["aa"]), mean_plddt=round(c["mean_plddt"], 2),
                            margin=c["margin"], decision=dec, covered_by=(idof.get(cov, "") if dec == "rejected" else ""),
                            unit_id=idof.get(i, ""), n_res_kept=next((len(u["aa"]) for u in ref if u["cand"] == i), 0)))
    SELROWS.sort(key=lambda r: (int(r["ranges"].split("-")[0]), r["model"]))
    res = []
    unit_of = {}
    for u in allu:
        for a in u["aa"]: unit_of[(u["allele"], a)] = u["unit_id"]
    segof = {}
    for s in SEGS:
        if is_bridge(s["seg"]): continue
        for a in range(s["start"], s["end"] + 1): segof[(s["allele"], a)] = s["seg"]
    unit_seg = {}
    for u in allu:
        for a in u["aa"]: unit_seg[(u["allele"], a)] = u["seg"]
    def best_model(a):   # the model in which residue a is farthest from the window edges
        cs = [s["seg"] for s in SEGS if s["allele"] == "ref" and s["start"] <= a <= s["end"]]
        return max(cs, key=lambda m: (edge_dist(m, a), m))
    doms = readcsv(D + "/domains.csv")
    def dom_label(a):
        for d in doms:
            if int(d["start_aa"]) <= a <= int(d["end_aa"]): return d["label"]
        return ""
    for allele, lo, hi, tm in (("ref", 1, 15478, tmref), ("alt", 3400, 4151, tmalt)):
        for a in range(lo, hi + 1):
            seg = segof[(allele, a)]
            uid = unit_of.get((allele, a), "")
            mdl = unit_seg.get((allele, a)) or (best_model(a) if allele == "ref" else seg)
            cls = "tm" if a in tm else ("unit" if uid else "linker")
            res.append(dict(allele=allele, aa=a, segment=seg, model=mdl, plddt=plddt[(mdl, a)], **{"class": cls}, unit_id=uid,
                            drawn=0, domain_label=dom_label(a) if allele == "ref" else (dom_label(a) if a <= 4140 else ""),
                            tm_helix=int(a in tm)))
    # exactly one class per residue
    for allele, lo, hi in (("ref", 1, 15478), ("alt", 3400, 4151)):
        rows = [r for r in res if r["allele"] == allele]
        assert [r["aa"] for r in rows] == list(range(lo, hi + 1)), allele
        assert all(r["class"] in ("tm", "unit", "linker") for r in rows)
    return allu, res

def near_cut_of(u):
    """Edges of the unit's OWN model window within NEAR_CUT residues of a unit residue (true termini excluded); strings like B03:6147."""
    sg = SEGD[u["seg"]]; hit = []
    for e in (sg["start"], sg["end"]):
        if sg["allele"] == "ref" and e in (1, TRUE_C): continue
        if sg["allele"] == "alt" and e == sg["end"]: continue
        if any(abs(a - e) <= NEAR_CUT for a in u["aa"]): hit.append(f"{u['seg']}:{e}")
    return hit

def step_units_report():
    from collections import Counter
    allu, res = build_tables()
    L = []
    def P(*a):
        t = " ".join(str(x) for x in a); print(t); L.append(t)
    P(f"{len(allu)} units ({sum(u['allele']=='ref' for u in allu)} ref, {sum(u['allele']=='alt' for u in allu)} alt-only)")
    for allele in ("ref", "alt"):
        rows = [r for r in res if r["allele"] == allele]
        c = Counter(r["class"] for r in rows); n = len(rows)
        P(allele, {k: f"{v} ({100*v/n:.1f}%)" for k, v in c.items()}, "n =", n)
    for u in allu:
        P(u["unit_id"], u["seg"], rstr(ranges(u["aa"])), len(u["aa"]), round(u["mean_plddt"], 1), "near_cut", near_cut_of(u))
    P("-- annotated domains: share of the domain in each unit")
    for d in readcsv(D + "/domains.csv"):
        a0, a1 = int(d["start_aa"]), int(d["end_aa"]); n = a1 - a0 + 1
        c = Counter(r["unit_id"] for r in res if r["allele"] == "ref" and a0 <= r["aa"] <= a1)
        best = c.most_common(1)[0]
        ok = best[0] != "" and best[1] / n >= DOMAIN_FRAC
        P(d["label"], a0, a1, {k or "none": f"{v/n:.2f}" for k, v in c.most_common(4)}, "PASS" if ok else "FAIL")
    P("-- breakpoint", BREAKPOINT)
    for r in res:
        if r["aa"] in range(BREAKPOINT - 3, BREAKPOINT + 5):
            P(r["allele"], r["aa"], r["segment"], r["plddt"], r["class"], r["unit_id"])
    writecsv(O + "/unit_selection.csv", SELROWS, ["model", "ranges", "n_res", "mean_plddt", "margin", "decision", "unit_id", "n_res_kept", "covered_by"])
    open(SCR + "/units_summary.txt", "w").write("\n".join(L) + "\n")

PARAMS = ["PAE_CUTOFF", "PAE_POWER", "GRAPH_RESOLUTION", "MIN_UNIT_RES", "MIN_UNIT_PLDDT", "NEAR_CUT", "DOMAIN_FRAC", "REPEAT_FRAC",
          "REPEAT_SPAN", "MEMBRANE_FRAC", "DRAW_MIN_PLDDT", "DRAW_GAP", "PX_PER_A", "MARGIN_A", "VIEW_ORTHO", "FOV", "FS_PROB", "FS_QTM", "THREADS"]
def write_params():
    writecsv(O + "/params.csv", [dict(parameter=k, value=globals()[k]) for k in PARAMS])

# ---- structure access -----------------------------------------------------------------------
_CIF = {}
def seg_coords(seg):
    """{local resi: {atom name: xyz}} of the top model of a segment (chain A)."""
    if seg not in _CIF:
        from Bio.PDB import MMCIFParser
        st = MMCIFParser(QUIET=True).get_structure(seg, model_path(seg))
        d = {}
        for r in st[0]["A"]:
            d[r.id[1]] = {a.get_name(): a.coord.astype(float) for a in r}
        _CIF[seg] = d
    return _CIF[seg]

def local(allele_seg, aa): return aa - SEGD[allele_seg]["start"] + 1

# ---- step annotate --------------------------------------------------------------------------
def write_unit_pdbs(allu):
    """One PDB per unit (all unit residues, chain A). Residue numbers = global aa when all <= 9999, else 1..n in sorted aa order."""
    from Bio.PDB import MMCIFParser, PDBIO, Select
    for u in allu:
        seg = u["seg"]; st = MMCIFParser(QUIET=True).get_structure(seg, model_path(seg))
        aas = sorted(u["aa"]); glob_ok = max(aas) <= 9999
        new = {local(seg, a): (a if glob_ok else i + 1) for i, a in enumerate(aas)}
        keep = []
        for r in list(st[0]["A"]):
            if r.id[1] in new: keep.append((r, new[r.id[1]]))
            else: st[0]["A"].detach_child(r.id)
        for r, _ in keep: r.id = (" ", 200000 + r.id[1], " ")
        for r, n in keep: r.id = (" ", n, " ")
        io = PDBIO(); io.set_structure(st)
        io.save(f"{SCR}/unit_pdb/{u['unit_id']}.pdb")
        assert len(list(st[0]["A"])) == len(aas)
        u["pdb_numbering"] = "global" if glob_ok else "sequential_in_unit"

def run_dssp(allu):
    """mkdssp per segment (full context); returns {seg: {local resi: ss char}}."""
    out = {}
    for s in SEGS:
        seg = s["seg"]; f = f"{SCR}/dssp/{seg}.dssp"
        os.makedirs(SCR + "/dssp", exist_ok=True)
        if not os.path.exists(f):
            subprocess.run([MKDSSP, "--output-format", "dssp", model_path(seg), f], check=True, capture_output=True,
                           env=dict(os.environ, LIBCIFPP_DATA_DIR=SCR + "/cifpp"))  # mmcif_pdbx.dic + 20 amino-acid components (public RCSB files)
        d = {}; on = False
        for line in open(f):
            if line.startswith("  #  RESIDUE"): on = True; continue
            if on and len(line) > 16 and line[13] != "!":
                d[int(line[5:10])] = line[16] if line[16] != " " else "-"
        out[seg] = d
    return out

def fold_class(h, e):
    if h + e < 0.25: return "little secondary structure"
    if e < 0.10: return "all-alpha"
    if h < 0.10: return "all-beta"
    return "alpha/beta"

def run_foldseek():
    hits = []
    for name, db in FS_DBS.items():
        out = f"{SCR}/foldseek_{name}.m8"
        if not os.path.exists(out):
            tmp = f"{SCR}/fs_tmp_{name}"; shutil.rmtree(tmp, ignore_errors=True)
            subprocess.run([FOLDSEEK, "easy-search", SCR + "/unit_pdb/", db, out, tmp, "--threads", str(THREADS), "--format-output",
                            "query,target,evalue,bits,prob,alntmscore,qtmscore,ttmscore,qstart,qend,tstart,tend,qcov,tcov,theader"],
                           check=True)
            shutil.rmtree(tmp, ignore_errors=True)
        for line in open(out):
            f = line.rstrip("\n").split("\t")
            hits.append(dict(unit_id=re.sub(r"\.pdb.*$", "", f[0]), database=name, target=f[1], evalue=float(f[2]), bits=float(f[3]),
                             prob=float(f[4]), alntmscore=float(f[5]), qtmscore=float(f[6]), ttmscore=float(f[7]), qstart=f[8], qend=f[9],
                             tstart=f[10], tend=f[11], qcov=f[12], tcov=f[13], theader=f[14]))
    return hits

def is_designed(x):
    return x["target"].split("-")[0] in EXCLUDED_DESIGNED or re.search(DESIGNED_RE, x["theader"], re.I) is not None

def short_name(name, src):
    if src != "foldseek": return name
    t = name.split(" ", 1)[1] if " " in name else name       # drop the accession
    t = re.sub(r"^(Crystal structure|Cryo-EM structure|Structure|Solution structure|Crystal Structure)s? (of|from)( the)? ", "", t, flags=re.I)
    t = t[:1].upper() + t[1:]
    return t[:SHORT_MAX].rstrip(" ,;-(")

def step_annotate():
    allu, res = build_tables()
    doms = readcsv(D + "/domains.csv")
    byu = {}
    for r in res:
        if r["unit_id"]: byu.setdefault(r["unit_id"], []).append(r)
    ss = run_dssp(allu)
    write_unit_pdbs(allu)
    hits = run_foldseek()
    # top 5 per unit and database
    tops = []
    for u in allu:
        for db in FS_DBS:
            h = sorted([x for x in hits if x["unit_id"] == u["unit_id"] and x["database"] == db], key=lambda x: (-x["bits"]))[:5]
            for rank, x in enumerate(h, 1): tops.append(dict(x, rank=rank))
    writecsv(O + "/foldseek_hits.csv", tops, ["unit_id", "database", "rank", "target", "evalue", "bits", "prob", "alntmscore", "qtmscore",
             "ttmscore", "qstart", "qend", "tstart", "tend", "qcov", "tcov", "theader"])
    rows = []; excluded = []
    for u in allu:
        seg = u["seg"]; aas = u["aa"]; n = len(aas); a0 = SEGD[seg]["start"]
        ntm = sum(r["tm_helix"] for r in byu[u["unit_id"]])
        # class / name
        best = None
        for d in doms:
            if u["allele"] == "alt" and int(d["end_aa"]) > BREAKPOINT: continue
            ov = sum(int(d["start_aa"]) <= a <= int(d["end_aa"]) for a in aas)
            dlen = int(d["end_aa"]) - int(d["start_aa"]) + 1
            # a domain is taken when it covers >= 50 % of the unit OR >= DOMAIN_FRAC of the domain lies in the unit
            if (ov / n >= 0.5 or ov / dlen >= DOMAIN_FRAC) and (best is None or ov > best[0]): best = (ov, d)
        rep = sum(REPEAT_SPAN[0] <= a <= REPEAT_SPAN[1] for a in aas) / n
        top_fs = None
        cand = [x for x in hits if x["unit_id"] == u["unit_id"]]
        cand.sort(key=lambda x: -x["bits"])   # top hit = highest foldseek bit score over both databases
        if best: cls, name, src = best[1]["class"], best[1]["label"], "pfam_cdd"
        elif rep >= REPEAT_FRAC and u["allele"] == "ref": cls, name, src = "repeat", "", "none"
        else: cls, name, src = "novel", "", "none"
        natural = [x for x in cand if not is_designed(x)]
        if cls == "novel":
            for x in cand:
                if is_designed(x): excluded.append(dict(unit_id=u["unit_id"], target=x["target"], database=x["database"], bits=x["bits"],
                                                         prob=x["prob"], qtmscore=x["qtmscore"], theader=x["theader"]))
                else: break          # only designed hits ranked above the first natural hit are 'skipped'
        if cls == "novel" and natural and natural[0]["prob"] >= FS_PROB and natural[0]["qtmscore"] >= FS_QTM:
            name, src = natural[0]["theader"], "foldseek"
        fs_top = ""
        if cand: x = cand[0]; fs_top = f"{x['target']} | {x['prob']} | {x['qtmscore']} | {x['theader']}"
        sst = [ss[seg].get(local(seg, a), "-") for a in aas]
        h = sum(c in "HGI" for c in sst) / n; e = sum(c in "EB" for c in sst) / n
        near = near_cut_of(u)
        fs_in = any(FS_START <= a <= FS_END for a in aas) if u["allele"] == "alt" else False
        n_ret = sum(a <= BREAKPOINT for a in aas)
        pl = [r["plddt"] for r in byu[u["unit_id"]]]
        rows.append(dict(unit_id=u["unit_id"], allele=u["allele"], segment=seg, ranges=rstr(ranges(aas)), start_aa=min(aas), end_aa=max(aas),
                         n_res=n, mean_plddt=round(float(np.mean(pl)), 2), frac_plddt_ge70=round(float(np.mean(np.array(pl) >= 70)), 3),
                         n_tm_res=ntm, membrane_unit=int(ntm / n > MEMBRANE_FRAC), **{"class": cls}, name=name, name_source=src,
                         foldseek_top=fs_top, short_name=short_name(name, src), dssp_helix_frac=round(h, 3), dssp_strand_frac=round(e, 3), fold_class=fold_class(h, e),
                         near_cut=";".join(map(str, near)),
                         retained_in_alt=("yes" if n_ret == n else "no" if n_ret == 0 else "partial") if u["allele"] == "ref" else ("partial" if fs_in else "yes"),
                         pdb=f"unit_pdb/{u['unit_id']}.pdb", pdb_numbering=u["pdb_numbering"], repeat_frac=round(rep, 3)))
    writecsv(O + "/foldseek_excluded_designed.csv", excluded or [dict(unit_id="", target="", database="", bits="", prob="", qtmscore="", theader="")],
             ["unit_id", "target", "database", "bits", "prob", "qtmscore", "theader"])
    pickle.dump(rows, open(SCR + "/units_annot.pkl", "wb"))
    repeat_superposition(allu, rows)
    # ss per residue for report
    print(f"annotated {len(rows)} units; named by pfam_cdd {sum(r['name_source']=='pfam_cdd' for r in rows)}, foldseek {sum(r['name_source']=='foldseek' for r in rows)}")

def repeat_superposition(allu, rows):
    cl = {r["unit_id"]: r["class"] for r in rows}
    aa_of = {u["unit_id"]: set(u["aa"]) for u in allu}
    pairs = {}
    ids = [r["unit_id"] for r in rows if r["class"] == "repeat"]
    for i, a in enumerate(ids):
        for b in ids[i + 1:]: pairs[(a, b)] = "repeat_span"
    for r in readcsv(D + "/internal_repeats.csv"):
        sa, ea, sb, eb = (int(r[k]) for k in ("start_a", "end_a", "start_b", "end_b"))
        ua = [u for u, s in aa_of.items() if u.startswith("U") and len([x for x in s if sa <= x <= ea]) >= 60]
        ub = [u for u, s in aa_of.items() if u.startswith("U") and len([x for x in s if sb <= x <= eb]) >= 60]
        for a in ua:
            for b in ub:
                if a != b: pairs.setdefault(tuple(sorted((a, b))), "blastp_pair")
    out = []
    for (a, b), basis in sorted(pairs.items()):
        r = subprocess.run([USALIGN, f"{SCR}/unit_pdb/{a}.pdb", f"{SCR}/unit_pdb/{b}.pdb", "-outfmt", "2"], capture_output=True, text=True)
        f = [l for l in r.stdout.splitlines() if l and not l.startswith("#")][0].split("\t")
        out.append(dict(unit_a=a, unit_b=b, aligned_length=int(f[10]), rmsd=float(f[4]), tm_score_a=float(f[2]), tm_score_b=float(f[3]),
                        seq_identity_aligned=float(f[7]), basis=basis))
    writecsv(O + "/repeat_superposition.csv", out, ["unit_a", "unit_b", "aligned_length", "rmsd", "tm_score_a", "tm_score_b", "seq_identity_aligned", "basis"])
    print(len(out), "usalign pairs")

# ---- step render ----------------------------------------------------------------------------
def hexrgb(h): return [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]

def drawn_set(u, plddt):
    """Unit residues with pLDDT >= DRAW_MIN_PLDDT, plus gaps (< DRAW_GAP) of the unit's own residues between drawn stretches."""
    aas = sorted(u["aa"]); own = set(aas)
    d = sorted(a for a in aas if plddt[(u["seg"], a)] >= DRAW_MIN_PLDDT)
    out = set(d)
    for a, b in zip(d, d[1:]):
        if 1 < b - a <= DRAW_GAP and all(x in own for x in range(a + 1, b)):
            out.update(range(a + 1, b))
    return sorted(out)

def view_frame(ca, tm=None, runs=None):
    """Rotation rows (x right, y up, z to viewer): longest axis vertical, shortest along the view, N end (first 10 %) above C end."""
    c = ca.mean(0)
    if tm is not None and tm.any() and runs:
        # membrane orientation: mean helix axis vertical, widest spread of the non-TM residues in the image plane
        dirs = []
        for i0, i1 in runs:
            d = ca[i1] - ca[i0]; d /= np.linalg.norm(d)
            dirs.append(d if not dirs or d @ dirs[0] >= 0 else -d)
        ry = np.mean(dirs, 0); ry /= np.linalg.norm(ry)
        pts = ca[~tm] if (~tm).sum() >= 3 else ca
        q = pts - pts.mean(0); q = q - np.outer(q @ ry, ry)
        w, v = np.linalg.eigh(np.cov(q.T)); rx = v[:, -1] - (v[:, -1] @ ry) * ry; rx /= np.linalg.norm(rx)
        R = np.vstack([rx, ry, np.cross(rx, ry)])
        y = (ca - c) @ R[1]
        if (~tm).any():
            if y[~tm].mean() > y[tm].mean(): R[0] *= -1; R[1] *= -1     # non-TM part must lie BELOW the TM helices
        else:
            k = max(1, int(round(0.1 * len(ca))))
            if y[:k].mean() < y[-k:].mean(): R[0] *= -1; R[1] *= -1
        return R, c
    if len(ca) < 4: ev = np.eye(3)
    else:
        w, v = np.linalg.eigh(np.cov((ca - c).T)); ev = v[:, ::-1]   # columns: longest, middle, shortest
    ry, rx = ev[:, 0], ev[:, 1]
    rz = np.cross(rx, ry)
    R = np.vstack([rx, ry, rz])
    k = max(1, int(round(0.1 * len(ca))))
    y = (ca - c) @ R[1]
    if y[:k].mean() < y[-k:].mean():            # N end below C end: rotate 180 degrees about z
        R[0] *= -1; R[1] *= -1
    return R, c

def pymol_header():
    L = ["from pymol import cmd", "cmd.reinitialize()", "cmd.bg_color('white')"]
    for k, v in (("ray_shadow", 0), ("antialias", 2), ("cartoon_fancy_helices", 1), ("ray_opaque_background", 0), ("depth_cue", 0),
                 ("ray_trace_mode", 1), ("specular", 0), ("ambient", 0.45), ("direct", 0.4), ("reflect", 0.3), ("orthoscopic", 1),
                 ("field_of_view", FOV), ("cartoon_loop_radius", 0.18), ("cartoon_oval_length", 1.0), ("cartoon_loop_quality", 6),
                 ("ray_trace_gain", 0.0)):
        L.append(f"cmd.set('{k}', {v})")
    for k, v in COLORS.items(): L.append(f"cmd.set_color('c_{k}', {hexrgb(v)!r})")
    return L

def view_lines(S):
    Hh = S / PX_PER_A; D = float(Hh / (2 * np.tan(np.radians(FOV) / 2)))
    return [f"cmd.set_view((1,0,0, 0,1,0, 0,0,1, 0,0,{-D!r}, 0,0,0, {D - 150!r}, {D + 150!r}, {VIEW_ORTHO}))"]

def resi_sel(locs):
    return "+".join(f"{a}-{b}" if a != b else f"{a}" for a, b in ranges(locs))

def scale_proof(logf):
    """Two pseudoatom spheres 50 A apart in the view plane (different depths); measure their pixel distance."""
    S = int(round(100 * PX_PER_A))
    L = pymol_header() + [
        "cmd.pseudoatom('p1', pos=(-25.0, 4.0, 15.0))", "cmd.pseudoatom('p2', pos=(25.0, 4.0, -15.0))",
        "cmd.show('spheres'); cmd.set('sphere_scale', 1.0); cmd.color('red', 'all')"] + view_lines(S) + [
        f"cmd.png({SCR + '/scale_test.png'!r}, {S}, {S}, ray=1)"]
    open(SCR + "/scale_test.py", "w").write("\n".join(L))
    subprocess.run([PYMOL, "-cq", SCR + "/scale_test.py"], check=True, capture_output=True)
    import matplotlib.image as mpimg
    im = mpimg.imread(SCR + "/scale_test.png"); a = im[..., 3] > 0.5
    xs = np.where(a)[1]; ys = np.where(a)[0]
    left = xs < S / 2
    c1 = np.array([xs[left].mean() + .5, ys[left].mean() + .5]); c2 = np.array([xs[~left].mean() + .5, ys[~left].mean() + .5])
    dist = float(np.linalg.norm(c2 - c1)); exp = 50 * PX_PER_A
    msg = (f"scale proof: image {S}x{S} px, view height {S / PX_PER_A:.1f} A, spheres 50 A apart in plane (depths +15 / -15 A): measured "
           f"{dist:.2f} px, expected {exp:.1f} px, error {100 * (dist - exp) / exp:+.2f} %; vertical offset {c2[1] - c1[1]:.2f} px (expected 0)")
    print(msg); open(logf, "w").write(msg + "\n")
    assert abs(dist - exp) / exp < 0.01, msg
    return msg

def step_render():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.image as mpimg
    allu, res = build_tables()
    rows = pickle.load(open(SCR + "/units_annot.pkl", "rb"))
    plddt = load_plddt()
    ubyid = {u["unit_id"]: u for u in allu}
    scale_proof(O + "/scale_proof.txt")
    rmap = {(r["allele"], r["aa"]): r for r in res}
    os.makedirs(SCR + "/raw", exist_ok=True)
    L = pymol_header(); meta = {}
    for row in rows:
        u = ubyid[row["unit_id"]]; seg = u["seg"]; uid = u["unit_id"]
        dr = drawn_set(u, plddt)
        assert dr, uid
        for a in dr: rmap[(u["allele"], a)]["drawn"] = 1
        coords = seg_coords(seg)
        ca = np.array([coords[local(seg, a)]["CA"] for a in dr])
        tmm = np.array([bool(rmap[(u["allele"], a)]["tm_helix"]) for a in dr])
        runs = []                                  # index runs (first, last) of contiguous drawn TM residues, >= 5 long
        i = 0
        while i < len(dr):
            if tmm[i]:
                j = i
                while j + 1 < len(dr) and tmm[j + 1] and dr[j + 1] == dr[j] + 1: j += 1
                if j - i + 1 >= 5: runs.append((i, j))
                i = j + 1
            else: i += 1
        R, c = view_frame(ca, tmm, runs)
        orient = "membrane" if (tmm.any() and runs) else "pca"
        bb = np.array([coords[local(seg, a)][n] for a in dr for n in ("N", "CA", "C", "O") if n in coords[local(seg, a)]])
        cam_bb = (bb - c) @ R.T
        lo, hi = cam_bb.min(0), cam_bb.max(0); mid = (lo + hi) / 2
        ex, ey = float(hi[0] - lo[0]), float(hi[1] - lo[1])
        w = int(np.ceil((ex + 2 * MARGIN_A) * PX_PER_A)); h = int(np.ceil((ey + 2 * MARGIN_A) * PX_PER_A))
        S = max(w, h) + (max(w, h) % 2)
        t = -(R @ c) - np.array([mid[0], mid[1], 0.0])     # x' = R x + t; bbox centre of x,y at the view axis
        cam_ca = ca @ R.T + t
        px = lambda p: (S / 2 + p[0] * PX_PER_A - (S - w) // 2, S / 2 - p[1] * PX_PER_A - (S - h) // 2)
        tmxy = [px(p) for p in cam_ca[tmm]] if tmm.any() else []
        meta[uid] = dict(orient=orient, tm=tmxy, w=w, h=h, S=S, ex=ex, ey=ey, n=px(cam_ca[0]), c=px(cam_ca[-1]))
        loc = [local(seg, a) for a in dr]
        tm = [local(seg, a) for a in dr if rmap[(u["allele"], a)]["tm_helix"]]
        fs = [local(seg, a) for a in dr if u["allele"] == "alt" and FS_START <= a <= FS_END]
        L += ["cmd.delete('all')", f"cmd.load({model_path(seg)!r}, 'm')", "cmd.dss('m')", "cmd.hide('everything')",
              f"cmd.select('keep', 'm and chain A and resi {resi_sel(loc)}')", "cmd.show('cartoon', 'keep')",
              f"cmd.color('c_{row['class']}', 'keep')"]
        if tm: L.append(f"cmd.color('c_tm', 'm and resi {resi_sel(tm)}')")
        if fs: L.append(f"cmd.color('c_frameshift', 'm and resi {resi_sel(fs)}')")
        L.append(f"cmd.alter_state(1, 'm', 'x,y,z = R[0][0]*x+R[0][1]*y+R[0][2]*z+t[0], R[1][0]*x+R[1][1]*y+R[1][2]*z+t[1], "
                 f"R[2][0]*x+R[2][1]*y+R[2][2]*z+t[2]', space={{'R': {R.tolist()!r}, 't': {t.tolist()!r}}})")
        L += view_lines(S) + [f"cmd.png({SCR + '/raw/' + uid + '.png'!r}, {S}, {S}, ray=1)"]
    script = "\n".join(L) + "\n"
    open(O + "/render_pymol_script.py", "w").write(script)
    subprocess.run([PYMOL, "-cq", O + "/render_pymol_script.py"], check=True, capture_output=True)
    # crop to the exact (extent + margins) window, keeping the scale and the atom pixel coordinates
    shutil.rmtree(SCR + "/renders_new", ignore_errors=True); os.makedirs(SCR + "/renders_new")
    for row in rows:
        m = meta[row["unit_id"]]; im = mpimg.imread(f"{SCR}/raw/{row['unit_id']}.png")
        assert im.shape[0] == m["S"] and im.shape[1] == m["S"], (im.shape, m)
        x0, y0 = (m["S"] - m["w"]) // 2, (m["S"] - m["h"]) // 2
        crop = im[y0:y0 + m["h"], x0:x0 + m["w"]]
        assert (crop[..., 3] > 0).sum() > 100, row["unit_id"]
        mpimg.imsave(f"{SCR}/renders_new/{row['unit_id']}.png", crop)
        row.update(extent_x_A=round(m["ex"], 2), extent_y_A=round(m["ey"], 2), image=f"renders/{row['unit_id']}.png", width_px=m["w"],
                   height_px=m["h"], px_per_A=PX_PER_A, n_x_px=round(m["n"][0], 1), n_y_px=round(m["n"][1], 1),
                   c_x_px=round(m["c"][0], 1), c_y_px=round(m["c"][1], 1), orientation=m["orient"],
                   tm_x_px=round(float(np.mean([q[0] for q in m["tm"]])), 1) if m["tm"] else "",
                   tm_y_px=round(float(np.mean([q[1] for q in m["tm"]])), 1) if m["tm"] else "",
                   tm_top_y_px=round(float(min(q[1] for q in m["tm"])), 1) if m["tm"] else "",
                   tm_bottom_y_px=round(float(max(q[1] for q in m["tm"])), 1) if m["tm"] else "",
                   n_drawn=sum(1 for r in res if r["unit_id"] == row["unit_id"] and rmap[(r["allele"], r["aa"])]["drawn"]))
    ucols = ["unit_id", "allele", "segment", "ranges", "start_aa", "end_aa", "n_res", "n_drawn", "mean_plddt", "frac_plddt_ge70", "n_tm_res",
             "membrane_unit", "class", "name", "name_source", "foldseek_top", "dssp_helix_frac", "dssp_strand_frac", "fold_class", "near_cut",
             "retained_in_alt", "extent_x_A", "extent_y_A", "image", "width_px", "height_px", "px_per_A", "n_x_px", "n_y_px", "c_x_px", "c_y_px",
             "orientation", "tm_x_px", "tm_y_px", "tm_top_y_px", "tm_bottom_y_px", "short_name", "pdb", "pdb_numbering", "repeat_frac"]
    for row in rows: shutil.copy(f"{SCR}/renders_new/{row['unit_id']}.png", f"{O}/renders/{row['unit_id']}.png")
    writecsv(O + "/units.csv", rows, ucols)
    for r in res: r["drawn"] = int(rmap[(r["allele"], r["aa"])]["drawn"])
    writecsv(O + "/residues.csv", res, ["allele", "aa", "segment", "model", "plddt", "class", "unit_id", "drawn", "domain_label", "tm_helix"])
    pickle.dump((rows, meta), open(SCR + "/render_rows.pkl", "wb"))
    for uid in ("U002", "U043", "U049", rows[5]["unit_id"]):
        r = next(x for x in rows if x["unit_id"] == uid)
        im = mpimg.imread(f"{O}/{r['image']}")
        fig = matplotlib.figure.Figure(figsize=(im.shape[1] / 100, im.shape[0] / 100), dpi=100)
        ax = fig.add_axes([0, 0, 1, 1]); ax.set_facecolor("white"); ax.imshow(im, extent=(0, im.shape[1], im.shape[0], 0))
        ax.plot([r["n_x_px"]], [r["n_y_px"]], "o", c="red", ms=7); ax.plot([r["c_x_px"]], [r["c_y_px"]], "o", c="blue", ms=7)
        if r["tm_x_px"] != "":
            ax.plot([r["tm_x_px"]], [r["tm_y_px"]], "x", c="red", ms=12, mew=3)
            ax.axhline(r["tm_top_y_px"], c="grey", lw=.5); ax.axhline(r["tm_bottom_y_px"], c="grey", lw=.5)
        ax.set_xlim(0, im.shape[1]); ax.set_ylim(im.shape[0], 0); ax.axis("off")
        fig.savefig(f"{SCR}/check_{uid}.png")
    contact_sheet(rows)
    print("rendered", len(rows))

def contact_sheet(rows):
    import matplotlib.image as mpimg
    ims = [mpimg.imread(f"{O}/{r['image']}") for r in rows]
    pad, width = 16, 3600; x = y = pad; rowh = 0; place = []
    for im in ims:
        if x + im.shape[1] + pad > width: x = pad; y += rowh + pad; rowh = 0
        place.append((x, y)); x += im.shape[1] + pad; rowh = max(rowh, im.shape[0])
    H = y + rowh + pad
    canvas = np.ones((H, width, 3))
    for im, (x, y) in zip(ims, place):
        a = im[..., 3:4]; canvas[y:y + im.shape[0], x:x + im.shape[1]] = im[..., :3] * a + (1 - a)
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(width / 100, H / 100), dpi=100); ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(canvas); ax.axis("off")
    for r, (x, y) in zip(rows, place): ax.text(x, y + 2, r["unit_id"], fontsize=9, va="top")
    fig.savefig(SCR + "/contact_sheet.png"); plt.close(fig)

# ---- step single_chain ----------------------------------------------------------------------
W3 = "/groups/banfield/projects/multienv/findel/omnitrophota_giant/2026-12-07_g00802_af3_full"  # the 4,151 aa alt protein folded as one chain
CONTACT_P = 0.5          # contact_probs above this count as a predicted contact between residues

def step_single_chain():
    allu, res = build_tables()
    units = [u for u in allu if u["allele"] == "ref" and max(u["aa"]) <= BREAKPOINT]
    js = json.load(open(glob.glob(W3 + "/fold/F01_*/F01_*_confidences.json")[0]))
    sm = json.load(open(glob.glob(W3 + "/fold/F01_*/F01_*_summary_confidences.json")[0]))
    pae = np.array(js["pae"], float); cp = np.array(js["contact_probs"], float); n = pae.shape[0]
    assert n == 4151 and cp.shape == (n, n) and len(js["token_res_ids"]) == n
    sym = (pae + pae.T) / 2
    pl1 = {int(r["aa"]): float(r["plddt"]) for r in readcsv(W3 + "/plddt_per_residue.csv")}
    segpl = {r["aa"]: r["plddt"] for r in res if r["allele"] == "ref"}
    idx = {u["unit_id"]: np.array(sorted(u["aa"])) - 1 for u in units}
    pairs = []; best = None; npc = 0
    for ua in units:
        for ub in units:
            a, b = idx[ua["unit_id"]], idx[ub["unit_id"]]
            blk = sym[np.ix_(a, b)]
            if ua is ub: blk = blk[~np.eye(len(a), dtype=bool)]
            c = cp[np.ix_(a, b)]
            if ua is ub: ncont = int((np.triu(c, 1) > CONTACT_P).sum())
            else: ncont = int((c > CONTACT_P).sum()) if ua["unit_id"] < ub["unit_id"] else int((c > CONTACT_P).sum())
            row = dict(unit_a=ua["unit_id"], unit_b=ub["unit_id"], mean_pae=round(float(blk.mean()), 2), p5_pae=round(float(np.percentile(blk, 5)), 2),
                       n_contacts_gt_0p5=ncont)
            pairs.append(row)
            if ua["unit_id"] < ub["unit_id"]:
                if best is None or row["mean_pae"] < best[0]: best = (row["mean_pae"], ua["unit_id"], ub["unit_id"])
                npc += ncont > 0
    writecsv(O + "/single_chain_unit_pae.csv", pairs, ["unit_a", "unit_b", "mean_pae", "p5_pae", "n_contacts_gt_0p5"])
    rows = []
    for u in units:
        a = idx[u["unit_id"]]; blk = sym[np.ix_(a, a)][~np.eye(len(a), dtype=bool)]
        rows.append(dict(unit_id=u["unit_id"], model=u["seg"], n_res=len(a), mean_plddt_single_chain=round(float(np.mean([pl1[x + 1] for x in a])), 2),
                         mean_plddt_own_model=round(float(np.mean([segpl[x + 1] for x in a])), 2), mean_intra_unit_pae_single_chain=round(float(blk.mean()), 2)))
    writecsv(O + "/single_chain_units.csv", rows, list(rows[0].keys()))
    aa = range(1, BREAKPOINT + 1)
    p1 = np.array([pl1[a] for a in aa]); p2 = np.array([segpl[a] for a in aa])
    inter = [r["mean_pae"] for r in pairs if r["unit_a"] < r["unit_b"]]
    summ = [("units_used", len(units)), ("unit_pairs", len(inter)), ("ptm", sm["ptm"]), ("ranking_score", sm["ranking_score"]),
            ("mean_plddt_all_4151_single_chain", round(float(np.mean(list(pl1.values()))), 2)),
            ("mean_plddt_aa1_4140_single_chain", round(float(p1.mean()), 2)), ("mean_plddt_aa1_4140_segment_models", round(float(p2.mean()), 2)),
            ("frac_plddt_ge70_aa1_4140_single_chain", round(float((p1 >= 70).mean()), 3)), ("frac_plddt_ge70_aa1_4140_segment_models", round(float((p2 >= 70).mean()), 3)),
            ("min_inter_unit_mean_pae", best[0]), ("min_inter_unit_pair", f"{best[1]}-{best[2]}"), ("median_inter_unit_mean_pae", round(float(np.median(inter)), 2)),
            ("max_inter_unit_mean_pae", max(inter)), ("unit_pairs_with_contact_gt_0p5", int(npc)),
            ("mean_intra_unit_pae", round(float(np.mean([r["mean_intra_unit_pae_single_chain"] for r in rows])), 2))]
    writecsv(O + "/single_chain_summary.csv", [dict(key=k, value=v) for k, v in summ], ["key", "value"])
    for k, v in summ: print(k, v)

if __name__ == "__main__":
    step = sys.argv[1] if len(sys.argv) > 1 else "all"
    write_params()
    if step in ("units", "all"): step_units_report()
    if step in ("annotate", "all"): step_annotate()
    if step == "proof": scale_proof(SCR + "/scale_proof_try.txt")
    if step in ("render", "all"): step_render()
    if step in ("single_chain", "all"): step_single_chain()
