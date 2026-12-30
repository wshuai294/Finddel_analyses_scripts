#!/usr/bin/env python
"""Figure: the complete giant protein g00802 (Omnitrophota susan2_1125_C, 15,478 aa) before and after DEL_64.

Panel a: linear map to scale (reference and the frameshifted protein), pLDDT strip, domain names, deletion brackets.
Panel b: the reference protein as ONE continuous chain; AlphaFold3 fold units (PyMOL renders at one common scale) hang
         on legs off a membrane band; the topology comes from the TM-helix parity (a schematic arrangement).
Panel c: the same layout for the protein after DEL_64; everything after the breakpoint is a grey ghost.

Everything is driven by tables in S (units.csv, residues.csv and the in_* copies of three older tables); no unit id,
coordinate or count is hard-coded. Coordinates are 1-based closed. Re-runnable:
  /home/shuaiw/miniconda3/envs/sv_bench/bin/python bench/plot_g00802_complete_protein.py [--mm-per-a X] [--leg-cap X] [--cfac X]
"""
import argparse, os, shutil, sys, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, PathPatch
from matplotlib.path import Path as MPath
from PIL import Image

OUT = "/groups/banfield/projects/multienv/findel/bench/figures/g00802_complete_protein"
S = OUT + "/source_data"
D = "/groups/banfield/projects/multienv/findel/bench/figures/omnitrophota_g00802_del64_protein/source_data"
NAME = "g00802_complete_protein"

# text facts of the task that are not in a table (shown in the figure; listed in the README)
TXT_READS, TXT_AF, TXT_DEL = 2, 0.15, "DEL_64"
GENUS = "UBA6249"

COL = {"regulatory": "#009E73", "membrane": "#0072B2", "enzyme": "#E69F00", "tpr": "#CC79A7", "repeat": "#F0E442",
       "novel": "#56B4E9"}
KEYNAME = {"regulatory": "regulatory", "membrane": "membrane enzyme", "enzyme": "enzyme", "tpr": "TPR",
           "repeat": "repeat", "novel": "fold, no annotated family"}
CORDER = ["regulatory", "membrane", "enzyme", "tpr", "repeat", "novel"]
TMC, LINKC, FSC, MEMC = "#111111", "#8A8A8A", "#D55E00", "#EFE7D6"
LINK_LIGHT = "#D9D9D9"
PLD = [(50, "#FF7D45"), (70, "#FFDB13"), (90, "#65CBF3"), (1e9, "#0053D6")]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5, "pdf.fonttype": 42, "ps.fonttype": 42})
FIGW = 183.0

ap = argparse.ArgumentParser()
ap.add_argument("--mm-per-a", type=float, default=None)
ap.add_argument("--leg-cap", type=float, default=None)
ap.add_argument("--cfac", type=float, default=None, help="scale factor of panel c relative to b (default: automatic)")
ap.add_argument("--max-h", type=float, default=245.0)
ap.add_argument("--diag-no-big", action="store_true", help="diagnostic only: shrink the largest unit to 2 mm and print the search")
ap.add_argument("--link-mm-per-aa", type=float, default=0.025)
args = ap.parse_args()

# ------------------------------------------------------------------ tables
os.makedirs(OUT, exist_ok=True)
for fn in ["tm_helices.csv", "domains.csv", "g00802_del64_summary.csv"]:
    if not os.path.exists(f"{S}/in_{fn}"):
        shutil.copy(f"{D}/{fn}", f"{S}/in_{fn}")
units_all = pd.read_csv(f"{S}/units.csv")
res_all = pd.read_csv(f"{S}/residues.csv")
tmh = pd.read_csv(f"{S}/in_tm_helices.csv")
summ = dict(pd.read_csv(f"{S}/in_g00802_del64_summary.csv").values)
summ = {k: (int(float(v)) if float(v).is_integer() else float(v)) for k, v in summ.items()}
N_REF, N_ALT = summ["ref_aa"], summ["alt_aa"]
RET_END, TAIL0, TAIL1 = summ["retained_aa_end"], summ["frameshift_tail_start"], summ["frameshift_tail_end"]
DEL0, DEL1, OOF0, OOF1 = summ["deleted_aa_start"], summ["deleted_aa_end"], summ["out_of_frame_after_aa_start"], summ["out_of_frame_after_aa_end"]
DEL_BP, FRAC_LOST = summ["deleted_bp"], summ["fraction_lost"]
TAIL_N = TAIL1 - TAIL0 + 1
LOST_N = N_REF - RET_END
LOST_PCT = int(LOST_N / N_REF * 1000 + 0.5) / 10.0     # round half up, one decimal

U = units_all[units_all.allele == "ref"].copy()
U["_first"] = U.unit_id.map(res_all[(res_all.allele == "ref") & res_all.unit_id.notna()].groupby("unit_id").aa.min())
U["_first"] = U["_first"].fillna(U.start_aa)
U["_last"] = U.unit_id.map(res_all[(res_all.allele == "ref") & res_all.unit_id.notna()].groupby("unit_id").aa.max()).fillna(U.end_aa)
U = U.sort_values(["_first", "unit_id"]).reset_index(drop=True)
SHORT = lambda s_: s_.replace("LspA-like signal peptidase II", "LspA-like SPase II") if isinstance(s_, str) else s_
for c_ in ("name", "short_name"):
    if c_ in U.columns: U[c_] = U[c_].map(SHORT)
HAS_MEM = all(c_ in U.columns for c_ in ["orientation", "tm_x_px", "tm_y_px"])
UA = units_all[units_all.allele == "alt"]
R = res_all[res_all.allele == "ref"].sort_values("aa").reset_index(drop=True)
RA = res_all[res_all.allele == "alt"].sort_values("aa").reset_index(drop=True)
assert len(R) == N_REF and (R.aa.values == np.arange(1, N_REF + 1)).all()
HEL = tmh[tmh.protein == "ref"].sort_values("start_aa").reset_index(drop=True)
UROW = {r.unit_id: r for r in U.itertuples()}
BIGUID = U.loc[U.n_res.idxmax(), "unit_id"]
LABEL = {}                      # unit id -> wrapped name, first unit of a run of equal pfam_cdd names
_prev = None
for _r in U.itertuples():
    if _r.name_source == "pfam_cdd":
        if _r.name != _prev: LABEL[_r.unit_id] = textwrap.fill(_r.name, 14)
        _prev = _r.name
    else: _prev = None


# ------------------------------------------------------------------ text measuring
_mfig = plt.figure(figsize=(4, 4), dpi=100)
_mr = _mfig.canvas.get_renderer()


import functools


@functools.lru_cache(maxsize=None)
def text_size(s, fs=6.0, weight="normal", style="normal"):
    """(w, h) in mm of a (multi-line) string at fs pt."""
    t = _mfig.text(0, 0, s, fontsize=fs, fontweight=weight, fontstyle=style)
    bb = t.get_window_extent(_mr)
    t.remove()
    return bb.width / 100 * 25.4, bb.height / 100 * 25.4


# ------------------------------------------------------------------ tokens along the chain
def build_tokens():
    """Chain order: units sorted by start; residues outside every unit go to the gap before the next unit and are
    split into link runs and bar (schematic TM helix) runs. Returns tokens and per-residue owner."""
    unit_of = R.unit_id.values
    starts = U._first.values
    # helix -> in a unit (>= 50 % of its residues carry a unit id) or a schematic bar
    hel_in_unit = {}
    for k, h in HEL.iterrows():
        ids = unit_of[h.start_aa - 1:h.end_aa]
        m = pd.notna(ids)
        if m.mean() >= 0.5:
            vals, cnt = np.unique(ids[m], return_counts=True)
            hel_in_unit[k] = vals[cnt.argmax()]
    helix_of = -np.ones(N_REF + 1, int)
    for k, h in HEL.iterrows():
        if k not in hel_in_unit:
            helix_of[h.start_aa:h.end_aa + 1] = k
    gaps = [[] for _ in range(len(U) + 1)]
    for aa in range(1, N_REF + 1):
        if pd.isna(unit_of[aa - 1]):
            gaps[int(np.searchsorted(starts, aa, side="right"))].append(aa)
    toks = []
    for g in range(len(U) + 1):
        cur = None
        for aa in gaps[g]:
            key = ("bar", helix_of[aa]) if helix_of[aa] >= 0 else ("link", -1)
            if cur is not None and cur["key"] == key and (key[0] == "link" or aa == cur["aa1"] + 1):
                cur["aa1"] = aa; cur["nres"] += 1
            else:
                if cur is not None: toks.append(cur)
                cur = dict(key=key, kind=key[0], helix=int(key[1]), aa0=aa, aa1=aa, nres=1)
        if cur is not None: toks.append(cur)
        if g < len(U):
            r = U.iloc[g]
            toks.append(dict(kind="unit", unit_id=r.unit_id, aa0=int(r._first), aa1=int(r._last), nres=int(r.n_res)))
    hel_ends = HEL.end_aa.values
    helix_any = -np.ones(N_REF + 1, int)
    for k, h in HEL.iterrows(): helix_any[h.start_aa:h.end_aa + 1] = k
    cb = lambda aa: int((hel_ends < aa).sum())          # helices completed before residue aa
    owner = {}
    for i, t in enumerate(toks):
        t["idx"] = i
        t["par_in"] = cb(t["aa0"]) % 2                  # 0 = side A (below), 1 = side B (above)
        if t["kind"] == "unit":
            hs = [k for k, v in hel_in_unit.items() if v == t["unit_id"]]
            t["helices"] = hs
            ids_ = np.where(unit_of == t["unit_id"])[0] + 1
            sol = [cb(a_) % 2 for a_ in ids_ if helix_any[a_] < 0]
            t["sol_par"] = int(round(np.mean(sol))) if sol else t["par_in"]
            t["mem"] = len(hs) > 0
            t["par_out"] = (t["par_in"] + len(hs)) % 2
        elif t["kind"] == "bar":
            assert t["par_in"] == t["helix"] % 2
            t["mem"] = True; t["par_out"] = 1 - t["par_in"]
        else:
            t["mem"] = False; t["par_out"] = t["par_in"]
        if t["kind"] == "unit":
            for aa in np.where(unit_of == t["unit_id"])[0] + 1: owner[aa] = i
        elif t["kind"] == "bar":
            for aa in range(t["aa0"], t["aa1"] + 1):
                if helix_of[aa] == t["helix"] and pd.isna(unit_of[aa - 1]): owner[aa] = i
        else:
            for aa in gaps_of_token(t, gaps, starts, unit_of, helix_of): owner[aa] = i
    return toks, owner, hel_in_unit


def gaps_of_token(t, gaps, starts, unit_of, helix_of):
    g = int(np.searchsorted(starts, t["aa0"], side="right"))
    # link residues of this gap that lie between aa0 and aa1 and are not bar residues
    return [aa for aa in gaps[g] if t["aa0"] <= aa <= t["aa1"] and helix_of[aa] < 0]


TOKS, OWNER, HEL_IN_UNIT = build_tokens()
# every residue belongs to exactly one token (assertion 1)
assert len(OWNER) == N_REF and set(OWNER) == set(range(1, N_REF + 1)), "residue ownership incomplete"
for t in TOKS:  # side consistency across stretches
    pass

# ------------------------------------------------------------------ images
IMG = {}


def load_img(uid):
    if uid not in IMG:
        IMG[uid] = np.asarray(Image.open(f"{S}/renders/{uid}.png").convert("RGBA"))
    return IMG[uid]


# ------------------------------------------------------------------ geometry helpers
def bez(p0, c0, c1, p1, n=60):
    t = np.linspace(0, 1, n)[:, None]
    return ((1 - t) ** 3) * p0 + 3 * ((1 - t) ** 2) * t * c0 + 3 * (1 - t) * t ** 2 * c1 + t ** 3 * p1


def curve_len(pts):
    return float(np.hypot(*np.diff(pts, axis=0).T).sum())


# ------------------------------------------------------------------ the layout

def leg_items(idx, unit_toks, pend_before, P, udims, s):
    """Place the units idx (indices into unit_toks) along one leg in the travel coordinate u (mm from the leg start)."""
    items = []; uC = uend = 0.0
    for j, i in enumerate(idx):
        tk = unit_toks[i]; w, h = udims(tk["unit_id"]); r = UROW[tk["unit_id"]]
        tN, tC = r.n_y_px * s, r.c_y_px * s
        if j == 0: u_s = 0.0
        else:
            pb = pend_before[i]
            g = max(P["MIN_GAP"], (pb["nres"] * P["LINK_MM_PER_AA"]) if pb is not None else 0.0)
            u_s = max(uC + g - tN, uend + P["BBOX_MARGIN"])
        items.append(dict(tok=tk, u_s=u_s, w=w, h=h)); uC = u_s + tC; uend = u_s + h
    return items, uend


def plan_legs(unit_toks, pend_before, P, udims, s, paired):
    """Split the units of one stretch (contiguous in sequence order) into legs. A stretch between two anchors (paired) gets an
    even number of legs (down, up, ...): the smallest even n for which a split exists with every leg <= LEG_CAP. Among the
    splits into n legs the dynamic programme minimises the summed leg widths (widest unit per leg) plus a small penalty on
    long legs, so wide units share a leg and the legs are about equal. A stretch with one unit keeps one leg."""
    k = len(unit_toks)
    if k == 0: return []
    cap = P["LEG_CAP"]
    INF = 1e18
    cost = {}
    for i in range(k):
        for j in range(i + 1, k + 1):
            items, uend = leg_items(list(range(i, j)), unit_toks, pend_before, P, udims, s)
            if uend > cap and j > i + 1: cost[(i, j)] = None; continue
            wmax = max(it["w"] for it in items)
            cost[(i, j)] = (wmax + 0.003 * uend * uend / cap, uend)

    def split(n):
        dp = [[INF] * (k + 1) for _ in range(n + 1)]; bk = [[-1] * (k + 1) for _ in range(n + 1)]
        dp[0][0] = 0.0
        for m in range(1, n + 1):
            for j in range(m, k + 1):
                for i in range(m - 1, j):
                    c = cost[(i, j)]
                    if c is None or dp[m - 1][i] >= INF: continue
                    v = dp[m - 1][i] + c[0]
                    if v < dp[m][j]: dp[m][j] = v; bk[m][j] = i
        if dp[n][k] >= INF: return None
        cuts = []; j = k
        for m in range(n, 0, -1):
            i = bk[m][j]; cuts.append((i, j)); j = i
        return cuts[::-1]

    ns = (list(range(2, k + 1, 2)) if k >= 2 else [1]) if paired else list(range(1, k + 1))
    chosen = None
    for n in ns:
        c = split(n)
        if c is not None: chosen = c; break
    if chosen is None:                      # a single unit longer than the cap: take the largest feasible n
        chosen = split(ns[-1]) or [(0, k)]
    legs = []
    for i, j in chosen:
        items, uend = leg_items(list(range(i, j)), unit_toks, pend_before, P, udims, s)
        legs.append(dict(items=items, uend=uend))
    return legs


def chain_layout_raw(P, reserve):
    """Returns dict(elems=[...], extents, checks). Each element: etype (unit / bar / link), unit_id, aa0, aa1, nres,
    x, y (centre of the image / bar / link midpoint), p0, p1 (start and end point of the chain, mm), t0, t1
    (unit tangents), rot, leg, side, plus bbox for units and bars."""
    mpa = P["MM_PER_A"]; s = mpa / 8.0
    MEM_T = P["MEM_A"] * mpa
    LMM = P["LINK_MM_PER_AA"]
    cap = P["LEG_CAP"]
    TAU0, TAU_CAP = P["TAU0"], P["TAU_CAP"]

    def udims(uid):
        r = UROW[uid]
        if args.diag_no_big and uid == BIGUID: return 2.0, 2.0
        return r.width_px * s, r.height_px * s

    # blocks
    blocks = []; cur = []
    for t in TOKS:
        if t["mem"]:
            if cur: blocks.append(("stretch", cur)); cur = []
            blocks.append(("mem", t))
        else:
            cur.append(t)
    if cur: blocks.append(("stretch", cur))

    E = {}                      # token idx -> placed element (unit / bar)
    cursor = 0.0
    legs_info = []
    blockw = []; prev_desc = None; c_prev = 0.0
    for bi, (bk, b) in enumerate(blocks):
        if prev_desc is not None: blockw.append((prev_desc, cursor - c_prev))
        c_prev = cursor
        prev_desc = ("%s %s" % (b["kind"], "%d-%d" % (b["aa0"], b["aa1"])) if bk == "mem" else "stretch %d-%d" % (b[0]["aa0"], b[-1]["aa1"]))
        if bk == "mem":
            t = b
            sgn_e = 1 if t["par_in"] == 1 else -1
            if t["kind"] == "bar":
                x = cursor + P["BAR_W"] / 2
                half = MEM_T / 2 + P["BAR_OVER"]
                E[t["idx"]] = dict(etype="bar", aa0=t["aa0"], aa1=t["aa1"], nres=t["nres"], x=x, y=0.0, side=sgn_e,
                                   p0=np.array([x, sgn_e * half]), p1=np.array([x, -sgn_e * half]),
                                   t0=np.array([0, -sgn_e]), t1=np.array([0, -sgn_e]), bbox=(x - P["BAR_W"] / 2, -half, x + P["BAR_W"] / 2, half),
                                   leg=-1, rot=False, helix=t["helix"], tok=t["idx"])
                cursor += P["BAR_PITCH"]
            else:
                uid = t["unit_id"]; r = UROW[uid]; w, h = udims(uid)
                sgn_x = 1 if t["par_out"] == 1 else -1
                oriented = HAS_MEM and r.orientation == "membrane" and pd.notna(r.tm_x_px) and pd.notna(r.tm_y_px)
                if oriented:
                    # image already has its TM helices vertical and the soluble part below; flip only when the soluble side is B
                    rot = (t["sol_par"] == 1); sg = -1 if rot else 1
                    yc = (h / 2 - r.tm_y_px * s) if rot else (r.tm_y_px * s - h / 2)
                    xl = (r.width_px - r.tm_x_px) * s if rot else r.tm_x_px * s
                    xc = cursor + w / 2; x = cursor + xl
                else:
                    best = None
                    for rot in (False, True):
                        sg = -1 if rot else 1
                        yN = sg * (h / 2 - r.n_y_px * s); yC = sg * (h / 2 - r.c_y_px * s)
                        sc = yN * sgn_e + yC * sgn_x
                        if best is None or sc > best[0]: best = (sc, rot)
                    rot = best[1]; sg = -1 if rot else 1
                    yc = 0.0; xc = cursor + w / 2; x = xc
                xN = xc + sg * (r.n_x_px - r.width_px / 2) * s; xC = xc + sg * (r.c_x_px - r.width_px / 2) * s
                yN = yc + sg * (h / 2 - r.n_y_px * s); yC = yc + sg * (h / 2 - r.c_y_px * s)
                E[t["idx"]] = dict(etype="unit", unit_id=uid, aa0=t["aa0"], aa1=t["aa1"], nres=t["nres"], x=x, y=yc, side=sgn_e,
                                   p0=np.array([xN, yN]), p1=np.array([xC, yC]), t0=np.array([0, -sgn_e]), t1=np.array([0, sgn_x]),
                                   bbox=(xc - w / 2, yc - h / 2, xc + w / 2, yc + h / 2), w=w, h=h, rot=rot, leg=-1, mem=True, tok=t["idx"],
                                   oriented=bool(oriented))
                cursor += w + P["MGAP"]
        else:
            toks = b
            side_par = toks[0]["par_in"]; sgn = 1 if side_par == 1 else -1
            has_prev = bi > 0; has_next = bi < len(blocks) - 1
            unit_toks = []; pend_before = []; pend = None
            for t in toks:
                if t["kind"] == "link": pend = t; continue
                unit_toks.append(t); pend_before.append(pend); pend = None
            legs = plan_legs(unit_toks, pend_before, P, udims, s, has_prev and has_next)
            nL = len(legs)
            if nL:
                tau_hi = TAU0 + max(l["uend"] for l in legs)
                for i, l in enumerate(legs):
                    if has_prev: away = (i % 2 == 0)
                    else: away = ((nL - 1 - i) % 2 == 1)
                    l["away"] = away
                    l["w"] = max(max(it["w"] for it in l["items"]), 3.0)
                    l["label_w"] = reserve.get((bi, i), 0.0)
                    l["x"] = cursor + l["w"] / 2
                    cursor += l["w"] + l["label_w"] + P["LEG_GAP"]
                    tv = np.array([0, sgn if away else -sgn])
                    for it in l["items"]:
                        t = it["tok"]; r = UROW[t["unit_id"]]
                        tau_c = (TAU0 + it["u_s"] + it["h"] / 2) if away else (tau_hi - it["u_s"] - it["h"] / 2)
                        yc = sgn * (MEM_T / 2 + tau_c)
                        rot = bool(tv[1] > 0); sg = -1 if rot else 1
                        tN, tC = r.n_y_px * s, r.c_y_px * s
                        if tv[1] < 0: yN = yc + it["h"] / 2 - tN; yC = yc + it["h"] / 2 - tC
                        else: yN = yc - it["h"] / 2 + tN; yC = yc - it["h"] / 2 + tC
                        xN = l["x"] + sg * (r.n_x_px - r.width_px / 2) * s; xC = l["x"] + sg * (r.c_x_px - r.width_px / 2) * s
                        far = (tau_c + it["h"] / 2) if True else 0
                        E[t["idx"]] = dict(etype="unit", unit_id=t["unit_id"], aa0=t["aa0"], aa1=t["aa1"], nres=t["nres"], x=l["x"], y=yc,
                                           side=sgn, p0=np.array([xN, yN]), p1=np.array([xC, yC]), t0=tv.astype(float), t1=tv.astype(float),
                                           bbox=(l["x"] - it["w"] / 2, yc - it["h"] / 2, l["x"] + it["w"] / 2, yc + it["h"] / 2),
                                           w=it["w"], h=it["h"], rot=rot, leg=i, mem=False, tok=t["idx"], far_tau=far, near_tau=tau_c - it["h"] / 2, leg_away=away,
                                           stretch=bi, slot_right=l["x"] + l["w"] / 2, slot_left=l["x"] - l["w"] / 2, leg_key=(bi, i))
                legs_info.append(dict(block=bi, side=sgn, n_legs=nL))
    # ---- chain: links between consecutive elements
    chain = []; pend = None
    nonlink = [t for t in TOKS if t["kind"] != "link"]
    for t in TOKS:
        if t["kind"] == "link":
            pend = t; continue
        e = E[t["idx"]]
        if chain:
            chain.append(make_link(P, chain[-1], e, pend, MEM_T))
        elif pend is not None:
            chain.append(make_stub(P, e, pend, MEM_T, lead=True))
        chain.append(e); pend = None
    if pend is not None:
        chain.append(make_stub(P, chain[-1], pend, MEM_T, lead=False))
    # ---- geometry of links (Bezier)
    for k, e in enumerate(chain):
        if e["etype"] == "link": link_geometry(P, e, chain, k, MEM_T)
    # ---- extents
    xs0, ys0, xs1, ys1 = [], [], [], []
    for e in chain:
        if e["etype"] == "link":
            xs0.append(e["curve"][:, 0].min()); xs1.append(e["curve"][:, 0].max()); ys0.append(e["curve"][:, 1].min()); ys1.append(e["curve"][:, 1].max())
        else:
            b = e["bbox"]; xs0.append(b[0]); xs1.append(b[2]); ys0.append(b[1]); ys1.append(b[3])
    ext = (min(xs0), min(ys0), max(xs1), max(ys1))
    blockw.append((prev_desc, cursor - c_prev))
    return dict(chain=chain, ext=ext, MEM_T=MEM_T, P=P, legs=legs_info, s=s, blockw=blockw)


def chain_layout(P):
    """Layout plus the labels of the leg units placed directly beside their unit. A label that does not fit beside the
    unit (it would touch another unit, bar or chain line) gets its leg widened by the text width (variable spacing)."""
    reserve = {}
    for it_ in range(12):
        L = chain_layout_raw(P, reserve)
        ch = L["chain"]; ext_x1 = L["ext"][2]
        cpts = np.vstack([np.vstack([e["curve"][:-1] + (e["curve"][1:] - e["curve"][:-1]) * k_ for k_ in (0, 0.5)]) for e in ch if e["etype"] == "link"])
        boxes = [(e["unit_id"] if e["etype"] == "unit" else "bar", e["bbox"]) for e in ch if e["etype"] in ("unit", "bar")]
        bad = False
        placed = []
        for e in ch:     # the N / C letters at the free ends
            if e["etype"] == "link" and e.get("free"):
                p_ = e["p0"] if e["free"] == "N" else e["p1"]; o_ = -e["t0"] if e["free"] == "N" else e["t1"]
                q_ = p_ + o_ * 1.6
                boxes.append(("free_" + e["free"], (q_[0] - 1.8, q_[1] - 1.6, q_[0] + 1.8, q_[1] + 1.6)))
        for e in ch:
            if e["etype"] != "unit" or e["unit_id"] not in LABEL or "slot_right" not in e: continue
            txt_h = LABEL[e["unit_id"]]; w, h = text_size(txt_h, 5.8)
            txt_v = txt_h.replace("\n", " "); wv, hv = text_size(txt_v, 5.5)      # vertical: length wv, thickness hv
            yc = (e["bbox"][1] + e["bbox"][3]) / 2
            ok = None
            cands = [(e["bbox"][2] + 0.3, yc - h / 2, w, h, False, txt_h), (e["bbox"][0] - 0.3 - w, yc - h / 2, w, h, False, txt_h),
                     (e["slot_right"] + 0.25, yc - wv / 2, hv, wv, True, txt_v)]
            for x0, y0, cw, ch_, vert, tx in cands:
                rect = (x0, y0, x0 + cw, y0 + ch_)
                if rect[0] < 0.3 or rect[2] > ext_x1 - 0.3: continue        # keep names inside the drawn width
                clash = any(uid != e["unit_id"] and rect[0] < b[2] and b[0] < rect[2] and rect[1] < b[3] and b[1] < rect[3] for uid, b in boxes)
                clash = clash or any(rect[0] < q[2] and q[0] < rect[2] and rect[1] < q[3] and q[1] < rect[3] for q in placed)
                hit = ((cpts[:, 0] > rect[0] - 0.15) & (cpts[:, 0] < rect[2] + 0.15) & (cpts[:, 1] > rect[1] - 0.15) & (cpts[:, 1] < rect[3] + 0.15)).any()
                if not clash and not hit:
                    ok = (rect, vert, tx); break
            if ok is None:
                reserve[e["leg_key"]] = max(reserve.get(e["leg_key"], 0.0), min(hv + 0.6, 3.0)); bad = True
            else:
                placed.append(ok[0]); e["label_pos"] = (ok[0][0], ok[0][1], ok[0][2] - ok[0][0], ok[0][3] - ok[0][1], ok[1], ok[2])
        if not bad: break
    L["reserve"] = reserve
    return L


def make_link(P, prev, nxt, tok, MEM_T):
    return dict(etype="link", aa0=(tok["aa0"] if tok else prev["aa1"] + 1), aa1=(tok["aa1"] if tok else prev["aa1"]),
                nres=(tok["nres"] if tok else 0), p0=prev["p1"].copy(), p1=nxt["p0"].copy(), t0=prev["t1"], t1=nxt["t0"],
                prev=prev, nxt=nxt, side=(1 if (tok["par_in"] if tok else None) == 1 else -1) if tok else None, leg=-1, rot=False, kind="link")


def make_stub(P, e, tok, MEM_T, lead):
    L = max(P["STUB_MIN"], tok["nres"] * P["LINK_MM_PER_AA"])
    if lead:
        out = -e["t0"]                              # outward from the first element
        p0 = e["p0"] + out * L
        d = dict(etype="link", aa0=tok["aa0"], aa1=tok["aa1"], nres=tok["nres"], p0=p0, p1=e["p0"].copy(), t0=-out, t1=e["t0"], prev=None, nxt=e,
                 side=1 if tok["par_in"] == 1 else -1, leg=-1, rot=False, kind="stub", free="N")
    else:
        out = e["t1"]
        p1 = e["p1"] + out * L
        d = dict(etype="link", aa0=tok["aa0"], aa1=tok["aa1"], nres=tok["nres"], p0=e["p1"].copy(), p1=p1, t0=e["t1"], t1=out, prev=e, nxt=None,
                 side=1 if tok["par_in"] == 1 else -1, leg=-1, rot=False, kind="stub", free="C")
    return d


def link_geometry(P, e, chain, k, MEM_T):
    p0, p1, t0, t1 = e["p0"], e["p1"], e["t0"], e["t1"]
    sgn = e["side"]
    if sgn is None:
        pv = e["prev"]
        if pv["etype"] == "unit" and not pv.get("mem"): sgn = pv["side"]
        else: sgn = 1 if pv["t1"][1] > 0 else -1
    e["side"] = sgn
    tau = lambda p: sgn * p[1] - MEM_T / 2
    out = np.array([0, sgn])
    chord = float(np.hypot(*(p1 - p0)))
    dot = float(t0 @ t1)
    R_TURN = P["TURN_R"]
    straight = None
    if dot < -0.5 and (t0 @ out) > 0:          # outward U-turn (far end of a leg, or a hairpin between two bars)
        fars = [tau(p0), tau(p1)]
        for nb in (e["prev"], e["nxt"]):
            if nb is not None and nb["etype"] == "unit" and "far_tau" in nb: fars.append(nb["far_tau"])
        tf = max(fars)
        if e["prev"] is not None and e["nxt"] is not None and e["prev"]["etype"] == "bar" and e["nxt"]["etype"] == "bar":
            h = max(P["HAIR_MIN"], (e["nres"] * P["LINK_MM_PER_AA"] - chord * 1.2) / 2)
            k0 = k1 = 1.33 * h
        else:
            level = tf + 0.6
            straight = (level, tau(p0), tau(p1))
        e["turn"] = "far"; e["turn_tau"] = tf + R_TURN
    elif dot < -0.5:                           # cap near the membrane (inward then outward)
        nears = [nb["near_tau"] for nb in (e["prev"], e["nxt"]) if nb is not None and nb["etype"] == "unit" and "near_tau" in nb]
        straight = (max(P["TAU_CAP"], (min(nears) - 0.8) if nears else P["TAU_CAP"]), tau(p0), tau(p1))
        e["turn"] = "cap"
    else:
        k0 = k1 = max(0.3, 0.4 * chord)
        e["turn"] = ""
    if straight is not None:
        level, tp0, tp1 = straight
        dx = abs(p1[0] - p0[0]); kk = max(0.9, 0.667 * dx); da = 0.75 * kk
        a = p0 + t0 * max(abs(level - tp0) - da, 0.0); b = p1 - t1 * max(abs(level - tp1) - da, 0.0)
        arc = bez(a, a + t0 * kk, b - t1 * kk, b, 50)
        l0 = np.linspace(p0, a, 12)[:-1]; l1 = np.linspace(b, p1, 12)[1:]
        e["curve"] = np.vstack([l0, arc, l1])
    else:
        c0 = p0 + t0 * k0; c1 = p1 - t1 * k1
        e["curve"] = bez(p0, c0, c1, p1, 80)
    e["clen"] = curve_len(e["curve"])
    m = e["curve"][len(e["curve"]) // 2]
    e["x"], e["y"] = float(m[0]), float(m[1])


# ------------------------------------------------------------------ checks
def run_checks(L, verbose=True):
    ch = L["chain"]; res = {}
    # continuity
    ok = True
    for a, b in zip(ch[:-1], ch[1:]):
        pa = a["curve"][-1] if a["etype"] == "link" else a["p1"]
        pb = b["curve"][0] if b["etype"] == "link" else b["p0"]
        if not np.allclose(pa, pb, atol=1e-6): ok = False
    res["continuity"] = ok
    # residue coverage
    cover = sum(e["nres"] for e in ch)
    res["residues_in_elements"] = cover
    res["coverage_ok"] = (cover == N_REF)
    # element order monotone in aa
    mono = all(a["aa0"] <= b["aa0"] + 1 for a, b in zip(ch[:-1], ch[1:]) if a["nres"] and b["nres"])
    res["order_monotone"] = mono
    # overlaps between unit images / bars
    boxes = [(e["bbox"], e.get("unit_id", f"bar{e.get('helix')}")) for e in ch if e["etype"] in ("unit", "bar")]
    ov = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][0], boxes[j][0]
            if a[0] < b[2] - 1e-6 and b[0] < a[2] - 1e-6 and a[1] < b[3] - 1e-6 and b[1] < a[3] - 1e-6:
                ov.append((boxes[i][1], boxes[j][1]))
    res["bbox_overlaps"] = ov
    return res


# ------------------------------------------------------------------ obstacles / text placement
class Obst:
    def __init__(self): self.r = []
    def add(self, x0, y0, x1, y1): self.r.append((min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)))
    def add_curve(self, pts, pad=0.25):
        # densify
        for a, b in zip(pts[:-1], pts[1:]):
            n = max(1, int(np.hypot(*(b - a)) / 0.4))
            for t in np.linspace(0, 1, n + 1):
                q = a + (b - a) * t; self.r.append((q[0] - pad, q[1] - pad, q[0] + pad, q[1] + pad))
    def arr(self): return np.array(self.r) if self.r else np.zeros((0, 4))
    pad = 0.2
    def free(self, x0, y0, x1, y1, pad=None, arr=None):
        pad = self.pad if pad is None else pad
        a = self.arr() if arr is None else arr
        if len(a) == 0: return True
        hit = (a[:, 0] < x1 + pad) & (a[:, 2] > x0 - pad) & (a[:, 1] < y1 + pad) & (a[:, 3] > y0 - pad)
        return not hit.any()


def place_text(ob, w, h, cands, bounds):
    """cands: list of (x0, y0, tag). First free rectangle inside bounds."""
    arr = ob.arr()
    for x0, y0, tag in cands:
        if x0 < bounds[0] or y0 < bounds[1] or x0 + w > bounds[2] or y0 + h > bounds[3]: continue
        if ob.free(x0, y0, x0 + w, y0 + h, arr=arr): return x0, y0, tag
    return None


# ------------------------------------------------------------------ parameter search
HA, GAP_P, TOPM, BOTM = 26.0, 3.0, 7.0, 9.0


def panel_c_factor(hlay):
    return min(1.0, (args.max_h - HA - 2 * GAP_P - 2.0 - (hlay + TOPM + BOTM) - TOPM - BOTM) / hlay)


def search_params():
    best = None; log = []
    mpas = [args.mm_per_a] if args.mm_per_a else [0.20, 0.195, 0.19, 0.185, 0.18, 0.175, 0.17, 0.165, 0.16, 0.15, 0.14]
    caps = [args.leg_cap] if args.leg_cap else [90, 100, 105, 110, 115, 120, 130]
    for mpa in mpas:
        for cap in caps:
            P = base_params(mpa, cap)
            L = chain_layout(P)
            x0, y0, x1, y1 = L["ext"]
            width = x1 - x0; hlay = y1 - y0
            fc = panel_c_factor(hlay)
            log.append((mpa, cap, round(width, 1), round(hlay, 1), round(fc, 3)))
            ok = width <= FIGW - 3.0 and (fc >= 0.3 or args.leg_cap or args.mm_per_a)
            if not ok: continue
            key = (mpa, fc, -cap)
            if best is None or key > best[0]: best = (key, P, L)
    for l in log: print("  search mm_per_a %.2f cap %3d: width %.1f layout height %.1f -> panel c factor %.3f" % l)
    if best is None:
        # report which widths sum to more than the page for the narrowest layout at the smallest wanted scale
        P = base_params(0.17, 110); L = chain_layout(P)
        print("NO LAYOUT FITS: width table at MM_PER_A 0.17, leg cap 110 (mm):")
        for d, w in L["blockw"]:
            if w > 0.05: print("   %-28s %.1f" % (d, w))
        print("   total %.1f (page limit %.1f)" % (sum(w for d, w in L["blockw"]), FIGW - 4.0))
        raise SystemExit("no layout fits the page")
    return best[1], best[2]


def base_params(mpa, cap):
    return dict(MM_PER_A=mpa, MEM_A=36.0, LINK_MM_PER_AA=args.link_mm_per_aa, LEG_CAP=cap, TAU0=3.0, TAU_CAP=1.4,
                BAR_W=1.1, BAR_OVER=0.9, BAR_PITCH=2.1, MGAP=0.5, LEG_GAP=1.0, MIN_GAP=0.5, BBOX_MARGIN=0.25, TURN_R=1.8,
                HAIR_MIN=1.0, STUB_MIN=3.0)


# ------------------------------------------------------------------ main
print("searching layout parameters ...")
P, L = search_params()
chk = run_checks(L)
print("layout checks:", chk)
assert chk["continuity"], "chain is not continuous"
assert chk["coverage_ok"], "residue coverage"
assert not chk["bbox_overlaps"], "unit images overlap: %s" % chk["bbox_overlaps"]
CH = L["chain"]; MEM_T = L["MEM_T"]; s_mm_px = L["s"]
X0L, Y0L, X1L, Y1L = L["ext"]

# scale proof (assertion 3)
u0 = [e for e in CH if e["etype"] == "unit"][0]
r0 = UROW[u0["unit_id"]]
drawn_h = u0["h"]; expect_h = r0.height_px / 8 * P["MM_PER_A"]
print("scale check: %s drawn height %.4f mm, expected height_px/8*MM_PER_A = %.4f mm" % (u0["unit_id"], drawn_h, expect_h))
assert abs(drawn_h - expect_h) < 1e-9

# ---------------- breakpoint on the chain
def breakpoint_point(L):
    ch = L["chain"]
    for k, e in enumerate(ch):
        if e["nres"] == 0: continue
        if e["aa0"] <= RET_END < e["aa1"] or (e["etype"] != "link" and e["aa0"] <= RET_END <= e["aa1"] and e["aa1"] == RET_END):
            if e["etype"] == "link" and e["nres"] > 0:
                fr = (RET_END - e["aa0"] + 1) / e["nres"]
                return k, fr
            if e["etype"] != "link":
                return k, 1.0
    # boundary exactly between elements
    for k, e in enumerate(ch):
        if e["nres"] and e["aa1"] == RET_END: return k, 1.0
    raise SystemExit("breakpoint not found")


BP_K, BP_FR = breakpoint_point(L)
print("breakpoint: element %d (%s %s-%s) fraction %.3f" % (BP_K, CH[BP_K]["etype"], CH[BP_K]["aa0"], CH[BP_K]["aa1"], BP_FR))


def curve_split(cv, fr):
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(cv, axis=0).T))]
    t = fr * d[-1]
    i = int(np.searchsorted(d, t)); i = min(max(i, 1), len(cv) - 1)
    q = cv[i - 1] + (cv[i] - cv[i - 1]) * ((t - d[i - 1]) / max(d[i] - d[i - 1], 1e-9))
    tang = cv[i] - cv[i - 1]; tang = tang / np.hypot(*tang)
    return i, q, tang, d


# ------------------------------------------------------------------ canvas layout
CFAC = None
HB = (Y1L - Y0L) + TOPM + BOTM          # panel b height incl. label margin (top and bottom)
HLAY = Y1L - Y0L
if args.cfac: CFAC = args.cfac
else:
    CFAC = min(1.0, (args.max_h - HA - 2 * GAP_P - HB - TOPM - BOTM - 2.0) / HLAY)
HC = HLAY * CFAC + TOPM + BOTM
H_FIG = HA + GAP_P + HB + GAP_P + HC + 2
print("heights: a %.1f, b %.1f, c %.1f (factor %.3f), figure %.1f mm" % (HA, HB, HC, CFAC, H_FIG))
assert H_FIG <= args.max_h + 0.5, "figure too tall"

fig = plt.figure(figsize=(FIGW / 25.4, H_FIG / 25.4), dpi=100)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, FIGW); ax.set_ylim(0, H_FIG); ax.axis("off")
layout_rows = []


def T(x, y, txt, fs=6.0, ha="left", va="center", color="k", weight="normal", style="normal", z=8, rot=0, **kw):
    return ax.text(x, y, txt, fontsize=fs, ha=ha, va=va, color=color, fontweight=weight, fontstyle=style, zorder=z, rotation=rot, **kw)


def pl_color(v):
    for th, c in PLD:
        if v < th: return c


# ================================================================== panel a
top_a = H_FIG
AX0, AX1 = 24.0, 179.0
mm_aa = (AX1 - AX0) / N_REF
xa = lambda aa: AX0 + (aa - 1) * mm_aa            # left edge of residue aa
UCLASS = {r.unit_id: r["class"] for _, r in U.iterrows()}
UCLASS.update({r["unit_id"]: r["class"] for _, r in UA.iterrows()})


def res_color(row):
    if row["class"] == "tm": return TMC
    if row["class"] == "unit": return COL[UCLASS[row["unit_id"]]]
    return LINK_LIGHT


def runs_of(colors, aa_start=1):
    out = []; a = 0
    for i in range(1, len(colors) + 1):
        if i == len(colors) or colors[i] != colors[a]:
            out.append((aa_start + a, aa_start + i - 1, colors[a])); a = i
    return out


y_ref = top_a - 8.6; BH = 2.8       # top of the reference bar
y_ref_b = y_ref - BH
ref_cols = [res_color(r) for _, r in R.iterrows()]
ax.add_patch(Rectangle((xa(1), y_ref_b), xa(N_REF + 1) - xa(1), BH, fc=LINK_LIGHT, ec="none", zorder=1))
for a, b, c in runs_of(ref_cols):
    if c == LINK_LIGHT: continue
    if c == TMC:
        ax.add_patch(Rectangle((xa(a), y_ref_b - 0.35), max(xa(b + 1) - xa(a), 0.22), BH + 0.7, fc=c, ec="none", zorder=3))
    else:
        ax.add_patch(Rectangle((xa(a), y_ref_b), xa(b + 1) - xa(a), BH, fc=c, ec="none", zorder=2))
# pLDDT strip
y_pl = y_ref_b - 0.35 - 1.3
pl_runs = runs_of([pl_color(v) for v in R.plddt.values])
for a, b, c in pl_runs:
    ax.add_patch(Rectangle((xa(a), y_pl), xa(b + 1) - xa(a), 1.3, fc=c, ec="none", zorder=2))
T(AX0 - 1.2, y_pl + 0.65, "pLDDT", 5.5, ha="right", color="#555555")
T(AX0 - 1.2, y_ref_b + BH / 2 + 1.0, "Reference", 6.5, ha="right", va="bottom", weight="bold")
T(AX0 - 1.2, y_ref_b + BH / 2 + 0.9, "%s aa" % format(N_REF, ","), 6.0, ha="right", va="top")
# alt bar
y_alt_t = y_pl - 5.4; y_alt_b = y_alt_t - BH
alt_cols = []
for aa in range(1, N_ALT + 1):
    if aa >= TAIL0: alt_cols.append(FSC)
    elif aa >= 3400 and len(RA):
        row = RA[RA.aa == aa]
        alt_cols.append(res_color(row.iloc[0]) if len(row) else ref_cols[aa - 1])
    else: alt_cols.append(ref_cols[aa - 1])
ax.add_patch(Rectangle((xa(1), y_alt_b), xa(N_ALT + 1) - xa(1), BH, fc=LINK_LIGHT, ec="none", zorder=1))
for a, b, c in runs_of(alt_cols):
    if c == LINK_LIGHT: continue
    if c == TMC:
        ax.add_patch(Rectangle((xa(a), y_alt_b - 0.35), max(xa(b + 1) - xa(a), 0.22), BH + 0.7, fc=c, ec="none", zorder=3))
    else:
        ax.add_patch(Rectangle((xa(a), y_alt_b), max(xa(b + 1) - xa(a), 0.5 if c == FSC else 0), BH, fc=c, ec="none", zorder=2))
xe = xa(N_ALT + 1)
ax.plot([xe + 0.5, xe + 0.5], [y_alt_b - 0.5, y_alt_t + 0.5], color=FSC, lw=1.1, zorder=4, solid_capstyle="butt")  # stop mark
T(AX0 - 1.2, y_alt_b + BH / 2 + 0.2, "After %s" % TXT_DEL, 6.5, ha="right", va="bottom", weight="bold")
T(AX0 - 1.2, y_alt_b + BH / 2 - 0.2, "%s aa" % format(N_ALT, ","), 6.0, ha="right", va="top")
T(xe + 2.2, y_alt_b + BH / 2, "%d out-of-frame aa (%s-%s), stop" % (TAIL_N, format(TAIL0, ","), format(TAIL1, ",")), 6.0, color=FSC)
# brackets between ref and alt bar
yb = y_pl - 1.6
def bracket(a, b, y, color, lw=0.7):
    ax.plot([xa(a), xa(a), xa(b + 1), xa(b + 1)], [y + 0.7, y, y, y + 0.7], color=color, lw=lw, zorder=4, solid_capstyle="butt")
bracket(DEL0, DEL1, yb, "k"); bracket(OOF0, OOF1, yb, FSC)
T((xa(DEL0) + xa(DEL1 + 1)) / 2, yb - 0.5, "%s aa deleted, aa %s-%s (%s bp)" % (format(DEL1 - DEL0 + 1, ","), format(DEL0, ","), format(DEL1, ","), format(DEL_BP, ",")), 6.0, ha="center", va="top")
T(xa(OOF1 + 1), yb - 3.0, "%d aa out of frame (%s-%s)" % (OOF1 - OOF0 + 1, format(OOF0, ","), format(OOF1, ",")), 6.0, ha="right", va="top", color=FSC)
# axis
y_ax = y_alt_b - 1.8
ax.plot([xa(1), xa(N_REF + 1)], [y_ax, y_ax], color="#555555", lw=0.5)
for v in range(0, N_REF + 1, 5000):
    xv = xa(max(v, 1))
    ax.plot([xv, xv], [y_ax, y_ax - 0.6], color="#555555", lw=0.5); T(xv, y_ax - 0.9, format(v, ","), 5.5, ha="center", va="top", color="#555555")
T(xa(N_REF + 1) + 1.0, y_ax - 0.9, "aa", 5.5, ha="left", va="top", color="#555555")
# domain names above the bar
dom_runs = []
prev_name = None
for _, r in U.iterrows():
    if r["name_source"] != "pfam_cdd": prev_name = None; continue
    if dom_runs and prev_name == r["name"] and dom_runs[-1]["aa1"] <= r["start_aa"] + 5000 and dom_runs[-1]["last_idx"] == _ - 1:
        dom_runs[-1]["aa1"] = int(r["end_aa"]); dom_runs[-1]["last_idx"] = _
    else:
        dom_runs.append(dict(name=r["name"], aa0=int(r["start_aa"]), aa1=int(r["end_aa"]), cls=r["class"], last_idx=_))
    prev_name = r["name"]
placed = []     # (x0, x1, row)
labrow_h = 2.55
for d in dom_runs:
    w, h = text_size(d["name"], 5.8)
    anc = (xa(d["aa0"]) + xa(d["aa1"] + 1)) / 2
    for row in range(5):
        x0 = max(anc - w / 2, 2.0)
        for q in sorted([p for p in placed if p[2] == row]):
            if x0 < q[1] + 1.2 and x0 + w > q[0] - 1.2: x0 = q[1] + 1.2
        if x0 + w > FIGW - 1.0:
            x0 = FIGW - 1.0 - w
            if any(x0 < q[1] + 1.2 and x0 + w > q[0] - 1.2 for q in placed if q[2] == row): continue
        yt = y_ref + 1.6 + row * labrow_h
        # leader end under the text, closest to the anchor, not under a label of a lower row
        okl = [v for v in np.linspace(x0 + 0.5, x0 + w - 0.5, 40)
               if not any(q[2] < row and q[0] - 0.4 < v < q[1] + 0.4 for q in placed)]
        if not okl or (abs(anc - x0 - w / 2) < w / 2 and not any(q[2] < row and q[0] - 0.4 < anc < q[1] + 0.4 for q in placed) is False and False): continue
        lx = min(okl, key=lambda v: abs(v - anc))
        if row > 0 and abs(lx - anc) > 12: continue
        placed.append((x0, x0 + w, row)); d["row"] = row
        T(x0, yt, d["name"], 5.8, va="bottom", color="k")
        ax.plot([anc, lx], [y_ref + 0.1, yt - 0.1], color="#777777", lw=0.35, zorder=1)
        d["x0"] = x0; d["yt"] = yt
        break
    else: print("WARNING: no row for", d["name"])
T(1.0, top_a - 1.0, "a", 8.5, weight="bold", va="top")
layout_rows.append(dict(panel="a", etype="ref_bar", unit_id="", aa_range="1-%d" % N_REF, x_mm=xa(1), y_mm=y_ref_b, rotation=0, leg="", side="", retained=""))
layout_rows.append(dict(panel="a", etype="alt_bar", unit_id="", aa_range="1-%d" % N_ALT, x_mm=xa(1), y_mm=y_alt_b, rotation=0, leg="", side="", retained=""))
for d in dom_runs:
    layout_rows.append(dict(panel="a", etype="domain_label:" + d["name"], unit_id="", aa_range="%d-%d" % (d["aa0"], d["aa1"]), x_mm=d.get("x0", ""), y_mm=d.get("yt", ""), rotation=0, leg="", side="", retained=""))

# ================================================================== panels b and c
img_cache = {}


def unit_img(uid, rot, ghost, f):
    key = (uid, rot, ghost, round(f, 4))
    if key in img_cache: return img_cache[key]
    a = load_img(uid)
    r = UROW[uid]
    w_mm = r.width_px * s_mm_px * f; h_mm = r.height_px * s_mm_px * f
    # downsample once to 600 dpi equivalent when the native density is higher
    tgt_w = int(round(w_mm / 25.4 * 600)); tgt_h = int(round(h_mm / 25.4 * 600))
    im = Image.fromarray(a, "RGBA")
    if tgt_w < im.width: im = im.resize((tgt_w, tgt_h), Image.LANCZOS)
    arr = np.asarray(im).astype(np.float32) / 255.0
    if rot: arr = np.rot90(arr, 2)
    if ghost:
        al = arr[..., 3] * 0.55
        arr = np.dstack([np.full(al.shape, 0.80), np.full(al.shape, 0.80), np.full(al.shape, 0.80), al])
    img_cache[key] = arr
    return arr


def link_pieces(e, mode):
    """Return [(pts, kind)] with kind in solid / ghost / stub for a link in panel b (mode ref) or c (mode alt)."""
    cv = e["curve"]
    if mode == "ref": return [(cv, "solid")]
    if e["nres"] == 0:
        ref_aa = e["nxt"]["aa0"] if e["nxt"] is not None else e["prev"]["aa1"]
        return [(cv, "solid" if ref_aa <= RET_END else "ghost")]
    if e["aa1"] <= RET_END: return [(cv, "solid")]
    if e["aa0"] > RET_END: return [(cv, "ghost")]
    fr = (RET_END - e["aa0"] + 1) / e["nres"]
    i, q, tg, d = curve_split(cv, fr)
    stub_len = max(2.0, TAIL_N * P["LINK_MM_PER_AA"])
    fr2 = min(1.0, fr + stub_len / max(d[-1], 1e-9))
    j, q2, _, _ = curve_split(cv, fr2)
    return [(np.vstack([cv[:i], q]), "solid"), (np.vstack([q, cv[i:j], q2]), "stub"), (np.vstack([q2, cv[j:]]), "ghost")]


def draw_chain(mode, ox, oy, f, Hpanel, letter):
    """Draw b (mode ref) or c (mode alt). Layout coords (x, y) -> canvas (ox + f x, oy + f y)."""
    X = lambda x: ox + f * x
    Y = lambda y: oy + f * y
    obs = Obst(); obs.pad = 0.4 / f; obs.g = Obst()
    w_l = X1L - X0L
    # membrane band
    ax.add_patch(Rectangle((X(X0L) - 0.5, Y(-MEM_T / 2)), f * w_l + 1.0, f * MEM_T, fc=MEMC, ec="#CFC3A8", lw=0.3, zorder=0))
    obs.add(X0L - 0.5 / f, -MEM_T / 2, X1L + 0.5 / f, MEM_T / 2)   # band itself (layout coords)
    retained = lambda e: e["nres"] == 0 or e["aa1"] <= RET_END
    ghostel = lambda e: mode == "alt" and e["nres"] and e["aa0"] > RET_END
    # links
    lw = 0.6
    for e in CH:
        if e["etype"] != "link": continue
        for pts, kind in link_pieces(e, mode):
            col = {"solid": LINKC, "ghost": LINK_LIGHT, "stub": FSC}[kind]
            pts = pts.copy()
            for nb, at_end in ((e["prev"], False), (e["nxt"], True)):
                if nb is not None and nb["etype"] == "unit" and nb.get("mem") and len(pts) > 2:
                    bx = nb["bbox"]
                    inside = (pts[:, 0] > bx[0]) & (pts[:, 0] < bx[2]) & (pts[:, 1] > bx[1]) & (pts[:, 1] < bx[3])
                    idx = np.where(~inside)[0]
                    if len(idx) and inside.any():
                        pts = pts[:idx.max() + 1] if at_end else pts[idx.min():]
                        q = pts[-1] if at_end else pts[0]
                        ax.plot([X(q[0])], [Y(q[1])], marker="o", ms=1.0, color=col, mew=0, zorder=2.2)
            ax.plot(X(pts[:, 0]), Y(pts[:, 1]), color=col, lw=0.7 if kind != "ghost" else 0.55, zorder=2, solid_capstyle="round")
        for pts, kind in link_pieces(e, mode):
            if kind == "ghost": obs.g.add_curve(pts, pad=0.3 / f)
            else: obs.add_curve(pts, pad=0.3 / f)
    # elements
    for e in CH:
        if e["etype"] == "bar":
            b = e["bbox"]; g = ghostel(e)
            ax.add_patch(FancyBboxPatch((X(b[0]), Y(b[1])), f * (b[2] - b[0]), f * (b[3] - b[1]), boxstyle="round,pad=0,rounding_size=%g" % (f * (b[2] - b[0]) / 2),
                                        fc="#E4E4E4" if g else TMC, ec="none", zorder=4))
            if not g: obs.add(*b)
        elif e["etype"] == "unit":
            g = ghostel(e)
            arr = unit_img(e["unit_id"], e["rot"], g, f)
            b = e["bbox"]
            ax.imshow(arr, extent=(X(b[0]), X(b[2]), Y(b[1]), Y(b[3])), origin="upper", interpolation="antialiased", zorder=3 if not g else 2.5, aspect="auto")
            if not g: obs.add(*b)
            else: obs.g.add(*b)
    # reset limits (imshow changes them)
    ax.set_xlim(0, FIGW); ax.set_ylim(0, H_FIG)
    return obs, X, Y


# ---------- annotate b / c
def annotate(mode, obs, X, Y, f, oy, Hpanel, ytop, ybot, prefer=None):
    """Texts in layout coordinates; sizes divided by f so collision is exact."""
    bounds = ((1.0 - X(0)) / f + 0 * f, (ybot - oy) / f, (FIGW - 1.0 - X(0)) / f, (ytop - oy) / f)
    bounds = (X0L - 2.0 / f, bounds[1], bounds[2], bounds[3])
    mmw = lambda s_, fs=6.0, **kw: tuple(v / f for v in text_size(s_, fs, **kw))
    out_texts = []

    def put(txt, fs, cands_fn, color="k", weight="normal", ha="left", va="bottom", leader=None, style="normal", z=8, linecol="#777777"):
        w, h = mmw(txt, fs, weight=weight, style=style)
        cands = cands_fn(w, h)
        if prefer is not None and txt in prefer: cands = [(prefer[txt][0], prefer[txt][1], ("p", 0))] + cands
        r = place_text(obs, w, h, cands, bounds)
        if r is None:
            print("  WARNING: no free place for label", repr(txt[:30])); return None
        x0, y0, tag = r
        ax.text(X(x0), Y(y0), txt, fontsize=fs, ha="left", va="bottom", color=color, fontweight=weight, fontstyle=style, zorder=z, linespacing=1.05)
        obs.add(x0, y0, x0 + w, y0 + h)
        if leader is not None and tag[1] > 2.5:
            lx = min(max(leader[0], x0), x0 + w); ly = min(max(leader[1], y0), y0 + h)
            ax.plot([X(leader[0]), X(lx)], [Y(leader[1]), Y(ly)], color=linecol, lw=0.35, zorder=5)
        out_texts.append((txt, x0, y0, tag))
        return x0, y0, w, h

    def side_cands(b, uc):
        def fn(w, h):
            c = []
            for dist in (0.5, 2.5, 5.0, 8.0, 12.0, 18.0, 26.0, 36.0):
                xm = (b[0] + b[2]) / 2; ym = (b[1] + b[3]) / 2
                c += [(b[2] + dist, ym - h / 2, ("r", dist)), (b[0] - dist - w, ym - h / 2, ("l", dist)),
                      (xm - w / 2, b[3] + dist, ("t", dist)), (xm - w / 2, b[1] - dist - h, ("b", dist)),
                      (b[2] + dist, b[3] - h + dist * 0.0, ("r", dist)), (b[0] - dist - w, b[3] - h, ("l", dist)),
                      (b[2] + dist, b[1], ("r", dist)), (b[0] - dist - w, b[1], ("l", dist))]
            return c
        return fn

    # names of annotated units (first of a run of equal pfam_cdd names): beside the unit in the reserved slot
    for e in CH:
        if e["etype"] != "unit" or e["unit_id"] not in LABEL: continue
        if mode == "alt" and e["aa0"] > RET_END: continue
        txt = LABEL[e["unit_id"]]; b = e["bbox"]
        if mode == "alt":      # reduced panel c: only these names, beside the unit, no leader
            if txt.replace("\n", " ") not in ("TPR", "SpoT-like HD"): continue
            put(txt, 5.8, side_cands(b, None)); continue
        if "label_pos" in e and mode == "ref":
            x0, y0, w, h, vert, txt = e["label_pos"]
            if vert: ax.text(X(x0 + w / 2), Y(y0 + h / 2), txt, fontsize=5.5, rotation=90, ha="center", va="center", color="k", zorder=8)
            else: ax.text(X(x0), Y(y0), txt, fontsize=5.8, ha="left", va="bottom", color="k", zorder=8, linespacing=1.05)
            obs.add(x0, y0, x0 + w, y0 + h); out_texts.append((txt, x0, y0, ("slot", 0)))
            if x0 - b[2] > 0.8:
                ax.plot([X(b[2]), X(x0)], [Y((b[1] + b[3]) / 2)] * 2, color="#777777", lw=0.35, zorder=5)
        else:
            put(txt, 5.8, side_cands(b, None), leader=((b[0] + b[2]) / 2, (b[1] + b[3]) / 2))
    # repeat modules label (first repeat unit of the run), only when drawn solid
    reps = [e for e in CH if e["etype"] == "unit" and UCLASS[e["unit_id"]] == "repeat"]
    if reps and not (mode == "alt" and reps[0]["aa0"] > RET_END):
        n_rep = len(reps)
        ub = (min(e["bbox"][0] for e in reps), min(e["bbox"][1] for e in reps), max(e["bbox"][2] for e in reps), max(e["bbox"][3] for e in reps))
        rtxt = "repeat modules\n(%d units)" % n_rep
        def rep_c(w, h):
            c = []
            xm = (ub[0] + ub[2]) / 2
            for dist in (0.4, 1.0, 2.0, 3.5, 5.0):
                for xx in np.linspace(ub[0], ub[2] - w, 9):
                    c += [(xx, ub[3] + dist, ("t", dist)), (xx, ub[1] - dist - h, ("b", dist))]
            return c
        # label under the lowest legs with a thin bracket below the x range of the repeat units (no leader line)
        rr = None
        w_, h_ = mmw(rtxt.replace("\n", " "), 5.8)
        ymin_all = min(e["bbox"][1] for e in CH if e["etype"] == "unit")
        cands_b = [(xx, yy, ("brk", 0)) for yy in np.linspace(ymin_all - 2.5 - h_, bounds[1], 25) for xx in np.linspace(ub[0], ub[2] - w_, 15)]
        r_ = place_text(obs, w_, h_ + 1.8 / f, cands_b, bounds)
        if r_ is not None:
            rtxt1 = rtxt.replace("\n", " ")
            ax.text(X(r_[0]), Y(r_[1]), rtxt1, fontsize=5.8, ha="left", va="bottom", zorder=8)
            yb_ = r_[1] + h_ + 0.5 / f
            ax.plot([X(ub[0]), X(ub[0]), X(ub[2]), X(ub[2])], [Y(yb_ + 0.8 / f), Y(yb_), Y(yb_), Y(yb_ + 0.8 / f)], color="#555555", lw=0.5, zorder=8)
            obs.add(r_[0], r_[1], r_[0] + w_, r_[1] + h_ + 1.4 / f); out_texts.append((rtxt1, r_[0], r_[1], ("brk", 0))); rr = True
        if rr is None and put(rtxt, 5.8, rep_c) is None:
            for e in reps:
                b = e["bbox"]
                if put(rtxt, 5.8, side_cands(b, None), leader=((b[0] + b[2]) / 2, (b[1] + b[3]) / 2)) is not None: break
    # N and C
    for e in CH:
        if e["etype"] == "link" and e.get("free"):
            p = e["p0"] if e["free"] == "N" else e["p1"]
            out = -e["t0"] if e["free"] == "N" else e["t1"]
            w, h = mmw(e["free"], 7.0, weight="bold")
            q = p + out * (0.4 + h / 2)
            ax.text(X(q[0]), Y(q[1]), e["free"], fontsize=7.0, fontweight="bold", ha="center", va="center", zorder=8)
            obs.add(q[0] - w / 2, q[1] - h / 2, q[0] + w / 2, q[1] + h / 2)
            numt = "1" if e["free"] == "N" else format(N_REF, ",")
            nwid, nh = mmw(numt, 5.6)
            if not (mode == "alt" and e["free"] == "C"):
                qx = q[0] + (w / 2 + 0.3 / f + nwid / 2) * (1 if e["free"] == "N" else -1)
                ax.text(X(qx), Y(q[1]), numt, fontsize=5.6, color="#555555", ha="center", va="center", zorder=8)
                obs.add(qx - nwid / 2, q[1] - nh / 2, qx + nwid / 2, q[1] + nh / 2)
    return out_texts


# ------------- compute the canvas positions of b and c
top_b = H_FIG - HA - GAP_P
oy_b = top_b - TOPM - Y1L                      # y of the membrane centre in canvas (layout y 0)
ox_b = (FIGW - (X1L - X0L)) / 2 - X0L
fc_ = CFAC
top_c = top_b - HB - GAP_P
oy_c = top_c - TOPM - fc_ * Y1L
ox_c = (FIGW - fc_ * (X1L - X0L)) / 2 - fc_ * X0L

obs_b, Xb, Yb = draw_chain("ref", ox_b, oy_b, 1.0, HB, "b")
obs_c, Xc, Yc = draw_chain("alt", ox_c, oy_c, fc_, HC, "c")


def common_marks(mode, obs, X, Y, f, oy, ytop, ybot, prefer=None):
    return annotate(mode, obs, X, Y, f, oy, None, ytop, ybot, prefer)


tb = common_marks("ref", obs_b, Xb, Yb, 1.0, oy_b, top_b - 1.0, top_b - HB + 0.5)
tc = common_marks("alt", obs_c, Xc, Yc, fc_, oy_c, top_c - 0.5, top_c - HC + 0.5, prefer=None)

# ---------- membrane side labels, breakpoint, key, scale bar, notes (placed with the same collision machinery)


def band_label(obs, X, Y, f, txt, sgn, ybounds, ghosts=False):
    w, h = text_size(txt, 5.8); w /= f; h /= f
    c = []
    for tau in (0.6, 1.2, 2.0, 3.0, 5.0, 8.0):
        for x0 in np.linspace(X0L, X1L - w, 60):
            c.append((x0, (MEM_T / 2 + tau) * sgn - (h if sgn < 0 else 0), ("x", tau)))
    comb = Obst(); comb.pad = obs.pad; comb.r = list(obs.r) + (list(obs.g.r) if ghosts else [])
    r = place_text(comb, w, h, c, (X0L - 3 / f, ybounds[0], X1L + 3 / f, ybounds[1]))
    if r is None and ghosts:     # no free place beside the ghost: allow the label over the pale ghost
        comb.r = list(obs.r); r = place_text(comb, w, h, c, (X0L - 3 / f, ybounds[0], X1L + 3 / f, ybounds[1]))
    if r:
        ax.text(X(r[0]), Y(r[1]), txt, fontsize=5.8, color="#6B5E43", style="italic", va="bottom", ha="left", zorder=8)
        obs.add(r[0], r[1], r[0] + w, r[1] + h)
    else: print("WARNING: no place for", txt)


for (obs, X, Y, f, ot, hp) in [(obs_b, Xb, Yb, 1.0, top_b, HB), (obs_c, Xc, Yc, fc_, top_c, HC)]:
    yl_top = (ot - 3.0 - (Y(0) - 0)) / f + 0; yl_bot = (ot - hp + 0.5 - Y(0)) / f
    band_label(obs, X, Y, f, "cytoplasm (predicted)", -1, (yl_bot, yl_top), ghosts=(f is not None and obs is obs_c))
    band_label(obs, X, Y, f, "periplasm (predicted)", +1, (yl_bot, yl_top), ghosts=(obs is obs_c))

# ---- breakpoint marker (b) and stub text (c)
ek = CH[BP_K]
if ek["etype"] == "link" and ek["nres"] > 0:
    ib, qb, tgb, _ = curve_split(ek["curve"], BP_FR)
else:
    qb = ek["p1"]; tgb = ek["t1"] / np.hypot(*ek["t1"])
nrm = np.array([-tgb[1], tgb[0]])
for (obs, X, Y, f, mode) in [(obs_b, Xb, Yb, 1.0, "ref"), (obs_c, Xc, Yc, fc_, "alt")]:
    a = qb - nrm * 2.4 / f * 1.0; b_ = qb + nrm * 2.4 / f * 1.0
    if mode == "ref":
        ax.plot([X(a[0]), X(b_[0])], [Y(a[1]), Y(b_[1])], color=FSC, lw=0.9, ls=(0, (2, 1.2)), zorder=7)
    obs.add(min(a[0], b_[0]), min(a[1], b_[1]), max(a[0], b_[0]), max(a[1], b_[1]))
# stop mark in c: end of the stub
pieces = link_pieces(ek, "alt") if ek["etype"] == "link" and ek["nres"] > 0 else []
stub_end = None
if pieces:
    st = [p for p in pieces if p[1] == "stub"][0][0]
    stub_end = st[-1]; d_ = st[-1] - st[-2]; d_ = d_ / np.hypot(*d_)
    nn = np.array([-d_[1], d_[0]])
    a = stub_end - nn * 1.2 / fc_; b_ = stub_end + nn * 1.2 / fc_
    ax.plot([Xc(a[0]), Xc(b_[0])], [Yc(a[1]), Yc(b_[1])], color=FSC, lw=1.2, zorder=7, solid_capstyle="butt")


def put_text_near(obs, X, Y, f, txt, anchor, fs, color, ybounds, weight="normal", dists=(2.5, 4, 6, 9, 13, 18, 25), left_first=False):
    w, h = text_size(txt, fs, weight=weight); w /= f; h /= f
    c = []
    for dist in dists:
        d = dist / f
        order_ = [(0, 1, "c"), (0, -1, "c"), (1, 0.3, "l"), (-1, 0.3, "r"), (1, 1, "l"), (-1, 1, "r"), (1, -1, "l"), (-1, -1, "r")]
        if left_first: order_ = [(-1, 0.3, "r"), (-1, -1, "r"), (-1, 1, "r")] + order_
        for dx, dy, ha in order_:
            x0 = anchor[0] + dx * d - (w / 2 if ha == "c" else (0 if ha == "l" else w))
            y0 = anchor[1] + dy * d - (h if dy < 0 else 0) - (h / 2 if dy == 0.3 else 0)
            c.append((x0, y0, ("n", dist)))
    r = place_text(obs, w, h, c, (X0L - 3 / f, ybounds[0], X1L + 3 / f, ybounds[1]))
    if r is None: print("WARNING: no place for", txt[:30]); return None
    x0, y0, tag = r
    ax.text(X(x0), Y(y0), txt, fontsize=fs, color=color, fontweight=weight, ha="left", va="bottom", zorder=8, linespacing=1.05)
    obs.add(x0, y0, x0 + w, y0 + h)
    lx = min(max(anchor[0], x0), x0 + w); ly = min(max(anchor[1], y0), y0 + h)
    ax.plot([X(anchor[0]), X(lx)], [Y(anchor[1]), Y(ly)], color=color, lw=0.4, zorder=6)
    return x0, y0, w, h


def yb_of(ot, hp, Y): return ((ot - hp + 0.5 - Y(0)) / (1.0), (ot - 0.8 - Y(0)))


# note text lives in layout coords of each panel; ybounds in layout coords
ybb = ((top_b - HB + 0.5 - oy_b), (top_b - 3.0 - oy_b))
ybc = ((top_c - HC + 0.5 - oy_c) / fc_, (top_c - 3.0 - oy_c) / fc_)
put_text_near(obs_b, Xb, Yb, 1.0, "%s: everything after aa %s is lost" % (TXT_DEL, format(RET_END, ",")), qb, 6.0, FSC, ybb, weight="bold")
pae = pd.read_csv(f"{S}/single_chain_unit_pae.csv")
pcol = [c_ for c_ in pae.columns if "mean" in c_][0]
pae_off = pae[pae.unit_a != pae.unit_b][pcol]
PAE_MIN, PAE_MAX = int(round(pae_off.min())), int(round(pae_off.max()))
rc = put_text_near(obs_c, Xc, Yc, fc_, "%d out-of-frame residues, stop; %s aa\n%d reads, AF %.2f" % (TAIL_N, format(N_ALT, ","), TXT_READS, TXT_AF),
              stub_end if stub_end is not None else qb, 6.0, FSC, ybc, weight="bold", left_first=True)
pae_txt = textwrap.fill("single-chain AlphaFold3 model of these %s residues: no arrangement between units predicted (inter-unit PAE %d-%d \u00c5)" % (format(N_ALT, ","), PAE_MIN, PAE_MAX), 52)
if rc is not None:
    wp, hp = text_size(pae_txt, 5.5); wp /= fc_; hp /= fc_
    xp = min(rc[0], X1L + 2 / fc_ - wp, (stub_end[0] if stub_end is not None else qb[0]) - wp - 1.5 / fc_); yp = rc[1] - hp - 0.5 / fc_
    ax.text(Xc(xp), Yc(yp), pae_txt, fontsize=5.5, color="#666666", ha="left", va="bottom", zorder=8, linespacing=1.1)
    obs_c.add(xp, yp, xp + wp, yp + hp)

# ---- aa numbers at the anchors and the turns (b only; same chain in c)
def aa_numbers(obs, X, Y, f, ybounds, mode):
    tfs = 5.6
    items = []
    # anchors: first and last TM helix of each cluster (clusters split where consecutive helices are > 1000 aa apart)
    hs = HEL.values
    cl = [[0]]
    for i in range(1, len(HEL)):
        if HEL.start_aa[i] - HEL.end_aa[i - 1] > 1000: cl.append([i])
        else: cl[-1].append(i)
    bars = {e["helix"]: e for e in CH if e["etype"] == "bar"}
    units_h = {k: e for e in CH if e["etype"] == "unit" and e.get("mem") for k in HEL_IN_UNIT if HEL_IN_UNIT[k] == e["unit_id"]}
    for c in cl:
        for k, lab in ((c[0], int(HEL.start_aa[c[0]])), (c[-1], int(HEL.end_aa[c[-1]]))):
            e = bars.get(k) or units_h.get(k)
            if e is None: continue
            side = e["side"] if "side" in e else 1
            sgn = -1 if (k % 2 == 0) else 1   # entry side of helix k
            if e["etype"] == "bar":
                anchor = e["p0"] if k == c[0] else e["p1"]
                if k == c[0]: anchor = np.array([e["x"], e["p0"][1]])
                else: anchor = np.array([e["x"], e["p1"][1]])
            else:
                anchor = np.array([e["x"], e["bbox"][1] if (k % 2 == 0) else e["bbox"][3]])
            items.append((format(lab, ","), anchor, "anchor"))
    for txt, anchor, kind in items:
        if mode == "alt":
            num = int(txt.replace(",", ""))
            if num > RET_END: continue
        w, h = text_size(txt, tfs); w /= f; h /= f
        sg = 1 if anchor[1] > 0 else -1
        c = []
        for dist in (0.3, 1.0, 2.0, 3.0, 4.5, 6.5, 9):
            for dx in (0, 0.3, -0.3):
                x0 = anchor[0] + dx * w - w / 2
                y0 = anchor[1] + sg * dist / f - (h if sg < 0 else 0)
                c.append((x0, y0, ("a", dist)))
        r = place_text(obs, w, h, c, (X0L - 2 / f, ybounds[0], X1L + 2 / f, ybounds[1]))
        if r is None: continue
        ax.text(X(r[0]), Y(r[1]), txt, fontsize=tfs, color="#555555", ha="left", va="bottom", zorder=8)
        obs.add(r[0], r[1], r[0] + w, r[1] + h)


aa_numbers(obs_b, Xb, Yb, 1.0, ybb, "ref")
aa_numbers(obs_c, Xc, Yc, fc_, ybc, "alt")

# ---- colour key (b) and units note, scale bar
cls_count = {c: int((U["class"] == c).sum()) for c in CORDER}
n_units = len(U); n_tm = len(HEL)
nbar = sum(1 for e in CH if e["etype"] == "bar")
key_lines = [(COL[c], "%s (%d)" % (KEYNAME[c], cls_count[c])) for c in CORDER if cls_count[c]]
key_lines.append((TMC, "TM helix (%d)" % n_tm))
key_lines.append((LINKC, "linker / chain"))
kw = max(text_size(t, 5.8)[0] for _, t in key_lines) + 4.0
kh = len(key_lines) * 2.5
note = "Units: AlphaFold3 models of %d fold units, all at one scale.\nTheir arrangement along the chain is schematic, not predicted;\nlinker length is proportional to residues." % n_units
nw, nh = text_size(note, 5.6)
def put_block(obs, X, Y, f, w, h, ybounds, prefer, drawfn):
    wl, hl = w / f, h / f
    c = []
    xs = np.linspace(X0L, X1L - wl, 40); ys = np.linspace(ybounds[0], ybounds[1] - hl, 40)
    if prefer == "tr": order = [(x, y) for y in ys[::-1] for x in xs[::-1]]
    elif prefer == "tl": order = [(x, y) for y in ys[::-1] for x in xs]
    elif prefer == "br": order = [(x, y) for y in ys for x in xs[::-1]]
    else: order = [(x, y) for y in ys for x in xs]
    r = place_text(obs, wl, hl, [(x, y, ("blk", 0)) for x, y in order], (X0L - 3 / f, ybounds[0], X1L + 3 / f, ybounds[1]))
    if r is None: print("WARNING: no place for block"); return None
    obs.add(r[0], r[1], r[0] + wl, r[1] + hl)
    drawfn(X(r[0]), Y(r[1]) + h * 0 )
    return r
def draw_key(x, y):
    for i, (c, t) in enumerate(key_lines):
        yy = y + kh - (i + 0.5) * 2.5
        ax.add_patch(Rectangle((x, yy - 0.8), 2.2, 1.6, fc=c, ec="#777777" if c in (COL["repeat"],) else "none", lw=0.3, zorder=8))
        ax.text(x + 3.0, yy, t, fontsize=5.8, va="center", ha="left", zorder=8)
def draw_note(x, y): ax.text(x, y, note, fontsize=5.6, va="bottom", ha="left", color="#444444", zorder=8, linespacing=1.15)
def draw_scale(x, y):
    L_ = 50 * P["MM_PER_A"] * (1.0 if CUR_F == 1.0 else CUR_F)
    ax.plot([x, x + L_], [y + 0.4, y + 0.4], color="k", lw=1.0, solid_capstyle="butt", zorder=8)
    ax.text(x + L_ / 2, y + 1.0, "50 Å", fontsize=5.8, ha="center", va="bottom", zorder=8)
ybk = (Y0L + 0.5, Y1L)        # key, note and scale bar stay inside the drawn area (free corner under the short stretches)
put_block(obs_b, Xb, Yb, 1.0, nw, nh, ybk, "br", draw_note)
put_block(obs_b, Xb, Yb, 1.0, kw, kh, ybk, "br", draw_key)
CUR_F = 1.0
put_block(obs_b, Xb, Yb, 1.0, 50 * P["MM_PER_A"] + 1, 3.2, ybk, "bl", draw_scale)
CUR_F = fc_
r_ = put_block(obs_c, Xc, Yc, fc_, 50 * P["MM_PER_A"] * fc_ + 1, 3.2, ybc, "bl", draw_scale)
if False:
    nt = "" % round(fc_ * 100)
    w, h = text_size(nt, 5.8)
    put_block(obs_c, Xc, Yc, fc_, w, h, ybc, "br", lambda x, y: ax.text(x, y, nt, fontsize=5.8, color="#444444", va="bottom", ha="left", zorder=8))

# panel letters and genus / species
ax.text(1.0, top_b + 0.0, "b", fontsize=8.5, fontweight="bold", va="top", ha="left", zorder=9)
ax.text(1.0, top_c + 0.0, "c", fontsize=8.5, fontweight="bold", va="top", ha="left", zorder=9)
ax.text(8.0, top_b - 0.2, "Reference protein g00802 (%s aa), Omnitrophota genome susan2_1125_C, genus $\\it{%s}$" % (format(N_REF, ","), GENUS), fontsize=6.5, va="top", ha="left", zorder=9)
ax.text(8.0, top_c - 0.2, "Protein after %s (%s aa); %s of %s residues lost (%.1f %%)%s" % (TXT_DEL, format(N_ALT, ","), format(LOST_N, ","), format(N_REF, ","), LOST_PCT, "" if fc_ > 0.999 else "; drawn at %d %% of the scale of panel b (same layout)" % round(fc_ * 100)), fontsize=6.5, va="top", ha="left", zorder=9)

# ------------------------------------------------------------------ save
fig.savefig(f"{OUT}/{NAME}.pdf", dpi=400)
fig.savefig(f"{OUT}/{NAME}.png", dpi=400)
print("saved", f"{OUT}/{NAME}.pdf", "%.1f MB" % (os.path.getsize(f"{OUT}/{NAME}.pdf") / 1e6))

# ------------------------------------------------------------------ layout.csv, source data
rows = list(layout_rows)
for e in CH:
    ret = "yes" if (e["nres"] == 0 or e["aa1"] <= RET_END) else ("partial" if e["aa0"] <= RET_END else "no")
    rows.append(dict(panel="b/c", etype=e["etype"] + (":" + e["kind"] if e["etype"] == "link" and e.get("kind") == "stub" else ""),
                     unit_id=e.get("unit_id", ""), aa_range="%d-%d" % (e["aa0"], e["aa1"]) if e["nres"] else "",
                     x_mm=round(float(e["x"]), 3), y_mm=round(float(e["y"]), 3), rotation=180 if e.get("rot") else 0,
                     leg=e.get("leg", ""), side=("B_above" if e.get("side") == 1 else "A_below"), retained=ret,
                     p0_x=round(float(e["p0"][0]), 3), p0_y=round(float(e["p0"][1]), 3), p1_x=round(float(e["p1"][0]), 3), p1_y=round(float(e["p1"][1]), 3),
                     n_res=e["nres"], panel_c_scale=round(fc_, 4)))
lay = pd.DataFrame(rows)
lay.to_csv(f"{S}/layout.csv", index=False)
# figure-level source data: one row per drawn unit with its layout position
sd = []
for e in CH:
    if e["etype"] == "unit":
        r = UROW[e["unit_id"]]
        sd.append(dict(unit_id=e["unit_id"], aa_start=e["aa0"], aa_end=e["aa1"], n_res=e["nres"], cls=UCLASS[e["unit_id"]], name=r.name,
                       name_source=r.name_source, mean_plddt=r.mean_plddt, n_tm_res=r.n_tm_res, layout_x_mm=round(e["x"], 3), layout_y_mm=round(e["y"], 3),
                       rotation=180 if e["rot"] else 0, leg=e["leg"], side="B_above" if e["side"] == 1 else "A_below",
                       retained_in_alt=("yes" if e["aa1"] <= RET_END else ("partial" if e["aa0"] <= RET_END else "no")),
                       width_mm=round(e["w"], 3), height_mm=round(e["h"], 3)))
pd.DataFrame(sd).to_csv(f"{OUT}/{NAME}_source_data.csv", index=False)

# ------------------------------------------------------------------ README / COMMAND
n_ret_units = sum(1 for e in CH if e["etype"] == "unit" and e["aa1"] <= RET_END)
n_lost_units = sum(1 for e in CH if e["etype"] == "unit" and e["aa0"] > RET_END)
n_bar_ret = sum(1 for e in CH if e["etype"] == "bar" and e["aa1"] <= RET_END)
n_mem_units = sum(1 for e in CH if e["etype"] == "unit" and e.get("mem"))
n_leg_pairs = {}
for e in CH:
    if e["etype"] == "unit" and not e.get("mem"): n_leg_pairs.setdefault(e["stretch"], set()).add(e["leg"])
legs_per_stretch = sorted(len(v) for v in n_leg_pairs.values())
helix_ret = int((HEL.end_aa <= RET_END).sum())
ups = "%d" % len(HEL)
readme = f"""# g00802_complete_protein

Complete giant protein g00802 (Omnitrophota genome susan2_1125_C, genus UBA6249, {N_REF:,} aa) before and after DEL_64.
Script: /home/shuaiw/Findel/bench/plot_g00802_complete_protein.py (run command in COMMAND.txt). Files: {NAME}.pdf / .png,
{NAME}_source_data.csv (one row per drawn unit), source_data/layout.csv (one row per drawn element, layout coordinates in mm).

## Panels
- a. Linear map to scale (aa axis, {AX1 - AX0:.0f} mm for {N_REF:,} aa). Top bar reference, bottom bar the protein after DEL_64 ({N_ALT:,} aa). Residue colours:
  unit (class colour), TM helix (black, taller tick), linker (light grey), frameshift tail and stop (vermillion). Strip under the reference =
  per-residue pLDDT (<50, 50-70, 70-90, >90). Domain names: units with name_source = pfam_cdd, one label per run of equal names.
  Brackets: deleted aa {DEL0:,}-{DEL1:,} ({DEL_BP:,} bp), out of frame aa {OOF0:,}-{OOF1:,} ({OOF1 - OOF0 + 1} aa).
- b. The reference protein as one continuous chain. Each of the {n_units} reference units (units.csv, allele ref) is its PyMOL render at one scale
  ({P['MM_PER_A']} mm per Angstrom, scale bar 50 A). Arrangement along the chain is schematic, not predicted.
- c. The protein after DEL_64 on the same layout coordinates below b (scale factor {fc_:.3f} relative to b; only TPR and SpoT-like HD are named). Retained: {n_ret_units} units and {n_bar_ret} TM bars
  plus the TM helices inside units; lost (grey ghost): {n_lost_units} units. Alt-only units (A001..) are models of the same residues and are not drawn.

## Numbers and their source
- {N_REF:,} aa, {N_ALT:,} aa, retained aa 1-{RET_END:,}, tail aa {TAIL0:,}-{TAIL1:,} ({TAIL_N} aa), deleted aa {DEL0:,}-{DEL1:,}, out of frame aa {OOF0:,}-{OOF1:,},
  {DEL_BP:,} bp, fraction lost {FRAC_LOST}: source_data/in_g00802_del64_summary.csv. "{TXT_READS} reads, AF {TXT_AF}" and the genus name are text given with the task (not in a table).
- {n_units} reference units, class counts {cls_count}, mean pLDDT per unit: source_data/units.csv.
- {len(HEL)} TM helices: source_data/in_tm_helices.csv (ref); {n_mem_units} units contain TM helices and sit on the membrane band, the other helices are schematic bars.
- Per-residue colours and pLDDT: source_data/residues.csv.

## Layout rules (all computed from the tables)
1. TM-helix parity: helices completed before a residue, even = side A (below the band, "cytoplasm (predicted)"), odd = side B (above).
2. A stretch between two membrane elements gets an EVEN number of legs (down, up, ...; the smallest even number for which a split with every leg
   <= LEG_CAP exists). The units (sequence order) are split by dynamic programming that minimises the summed leg widths (widest unit per leg) with a small
   penalty on long legs, so wide units share a leg; N end first along the direction of travel (down leg: image as is; up leg: rotated
   180 degrees); a unit is never split over two legs. Leg pitch = half the widest unit of each of two adjacent legs + {P['LEG_GAP']} mm. Turns at the far end
   are arcs with radius = half the pitch; a turn near the band stays just beyond the nearest unit. A stretch with one unit keeps one leg (the
   return is a bare strand). Unit-bearing legs per stretch: {legs_per_stretch}. A stretch with no unit is an arc.
   Units with orientation = membrane (units.csv) are placed with (tm_x_px, tm_y_px) on the mid line of the band, rotated 180 degrees only when most
   of their soluble residues are on side B; other membrane units use a heuristic.
3. Every unit image is at MM_PER_A = {P['MM_PER_A']} mm per Angstrom; linkers are Bezier curves joining the N and C points of the units (n_x_px.. c_y_px).
   Between two units on one leg the straight gap is max(1 mm, {args.link_mm_per_aa} mm per aa * residues) (axial N-C distance); linkers at a turn are arcs
   whose length follows the geometry, not the residues.
4. Overlap check on the bounding boxes of all unit images and TM bars: {len(chk['bbox_overlaps'])} overlaps. Chain continuity (end of an element = start of the next): {chk['continuity']}.
   Residue coverage: every residue 1..{N_REF} belongs to exactly one element ({chk['residues_in_elements']} residues).
5. Units are ordered by their first residue; a nested unit follows its host in the same leg; interior non-unit residues of a unit span become linker after it.
6. Labels: only units with name_source = pfam_cdd are named (foldseek hits are fold similarity, not a family, and are not printed); "repeat modules" has a
   bracket under the x range of the repeat units. Percent lost = {LOST_N:,} of {N_REF:,} residues = {LOST_PCT} % (round half up, from in_g00802_del64_summary.csv).
   A name is written horizontally beside its unit where that is free (outer legs); otherwise vertically (rotated 90 degrees, 5.5 pt) in a gap widened
   by at most 3 mm (legs widened: {len(L['reserve'])}). No leader crosses a chain line or a unit. aa numbers are shown only at the four anchors (first and last
   TM residue of each cluster), at N and C, and in the DEL_64 text; turn numbers were dropped. Chain lines of membrane units stop at the image bounding box (small dot); the hidden part is not drawn.
7. Panel c grey line: "inter-unit PAE {PAE_MIN}-{PAE_MAX} A" = rounded min and max of mean_pae over unit_a != unit_b rows of source_data/single_chain_unit_pae.csv.

## Caveats
- Only {TXT_READS} reads support DEL_64 (AF {TXT_AF}).
- The arrangement of units along the chain is schematic, not predicted; linker length is proportional to residues only between two units on one leg.
- Topology (side A / B) is derived from the parity of the predicted TM helices (in_tm_helices.csv, tmhmm calls), not from experiment.
- The segment and bridge AlphaFold3 models have low confidence (pTM 0.26-0.59, value from the task statement, not a source table); the single-chain model of
  the 4,151 residues has pTM {{single_ptm}} (source_data/single_chain_summary.csv).
- Foldseek hits are fold similarities, not family assignments: those units are drawn and counted as "fold, no annotated family" and carry no name.
- Scale: MM_PER_A {P['MM_PER_A']} is the largest value of the searched list whose layout fits the page width with every unit while panel c keeps a factor of at least 0.3; panel c is drawn at {round(fc_ * 100)} % of the scale of panel b. The search table is printed by the script.
- The repo copy under Finddel/bench/figures/paper_final_v2/fig_g00802_protein/ {{repo_note}}.
"""
single_ptm = dict(pd.read_csv(f"{S}/single_chain_summary.csv").values).get("ptm", "n/a")
REPO = "/home/shuaiw/Findel/bench/figures/paper_final_v2/fig_g00802_protein"
ren_mb = sum(os.path.getsize(os.path.join(dp, f_)) for dp, _, fs in os.walk(f"{S}/renders") for f_ in fs) / 1e6
tab_files = ["layout.csv", "units.csv", "residues.csv", "in_tm_helices.csv", "in_domains.csv", "in_g00802_del64_summary.csv", "single_chain_unit_pae.csv", "single_chain_summary.csv"]
base_mb = sum(os.path.getsize(f) for f in [f"{OUT}/{NAME}.pdf", f"{OUT}/{NAME}.png", f"{OUT}/{NAME}_source_data.csv"] + [f"{S}/{x}" for x in tab_files]) / 1e6
with_ren = base_mb + ren_mb < 5.0
repo_note = ("holds the figure, README, COMMAND.txt, source_data tables and renders/ (%.1f MB)" % (base_mb + ren_mb)) if with_ren else \
    ("holds the figure, README, COMMAND.txt and the source_data tables (%.1f MB); renders/ (%.1f MB, 50 PNG) is left out to stay under 5 MB and stays in %s/renders" % (base_mb, ren_mb, S))
readme = readme.replace("{single_ptm}", str(single_ptm)).replace("{repo_note}", repo_note)
open(f"{OUT}/README.md", "w").write(readme)
cmd = ("/home/shuaiw/miniconda3/envs/sv_bench/bin/python /home/shuaiw/Findel/bench/g00802_units_data.py all\n"
       "/home/shuaiw/miniconda3/envs/sv_bench/bin/python /home/shuaiw/Findel/bench/plot_g00802_complete_protein.py %s\n" % " ".join(sys.argv[1:]))
open(f"{OUT}/COMMAND.txt", "w").write(cmd)
# repo copy (not git added)
os.makedirs(REPO + "/source_data", exist_ok=True)
for f_ in [f"{OUT}/{NAME}.pdf", f"{OUT}/{NAME}.png", f"{OUT}/{NAME}_source_data.csv", f"{OUT}/README.md", f"{OUT}/COMMAND.txt"]: shutil.copy(f_, REPO)
for x in tab_files: shutil.copy(f"{S}/{x}", f"{REPO}/source_data/{x}")
if with_ren:
    shutil.copytree(f"{S}/renders", f"{REPO}/source_data/renders", dirs_exist_ok=True)
repo_mb = sum(os.path.getsize(os.path.join(dp, f_)) for dp, _, fs in os.walk(REPO) for f_ in fs) / 1e6
print("repo copy %s: %.2f MB (renders %s)" % (REPO, repo_mb, "included" if with_ren else "left out"))

# ------------------------------------------------------------------ print key numbers
print("MM_PER_A %.3f  LINK_MM_PER_AA %.4f  LEG_CAP %.0f  panel c factor %.3f  figure %.1f x %.1f mm" % (P["MM_PER_A"], args.link_mm_per_aa, P["LEG_CAP"], fc_, FIGW, H_FIG))
print("unit-bearing legs per stretch:", legs_per_stretch)
print("units %d (retained %d, lost %d), TM helices %d, bars %d, membrane units %d" % (n_units, n_ret_units, n_lost_units, len(HEL), nbar, n_mem_units))
print("class counts", cls_count)
print("figure:", f"{OUT}/{NAME}.png", "\nsource data:", f"{OUT}/{NAME}_source_data.csv", f"{S}/layout.csv")
