"""`ontq`: an Oxford Nanopore R10.4.1 read model whose base qualities are coupled to its errors.

Profile = bench/read_profile_ont.py (JSON measured from real reads mapped to their own genome). Used by
bench/simulate.py as `--read-model ontq:<profile.json>` (also `paired:ontq:<profile.json>`).

Why the qualities matter: the Finddel ONT profile treats a base of Phred < 20 as unconfident and predicts a read's error
from its qualities, so a simulated read must carry qualities that go with its errors the way a real read's do.

One fragment (a template of length L in reference orientation):
  1. a quality track: a slice of a real read's Phred string (a track shorter than needed is joined with another draw),
     so the real autocorrelation of low-quality stretches and the per-read level are kept;
  2. the template is walked in READ coordinates: the read base j has quality q_j (from the track) and the template
     pointer t (the next template base). Before the read base: a deletion of m template bases with the measured rate
     del[q_j][c(t)] (m from the measured length distribution of context c). Then the read base is an inserted base
     (rate ins_rep[q_j][c(t)] repeating the template base t, ins_other[q_j][c(t)] a random base; the template does
     not advance), else a substitution (rate sub[q_j]) or the template base. The base is written with q_j.
     c(t) = 0 inside a homopolymer run (t is not the run's first base), c = k (1..5, 6 = 6 or more) at the first base
     of a run of length k: aligners left-align gaps, so a run's indel is observed at its first base.
  3. the read is reverse-complemented (qualities reversed) for a minus-strand read; then, when profile["ends"] is true,
     a junk head / tail (random bases, real clipped-end qualities) is added by the measured clip distribution.
All draws of one fragment come from one numpy generator seeded by one draw of the caller's random.Random.
"""
import base64
import json
import zlib

import numpy as np

NC = 7                      # contexts: 0 inside a run, 1..6 first base of a run of length 1..6+
MAXQ = 64
_B2I = np.full(256, 4, dtype=np.int8)
for _i, _c in enumerate(b"ACGT"):
    _B2I[_c] = _i
_I2B = np.frombuffer(b"ACGTN", dtype=np.uint8)
_COMP = np.arange(256, dtype=np.uint8)
for _a, _b in zip(b"ACGTacgt", b"TGCAtgca"):
    _COMP[_a] = _b
_MAXDEL = 49
LOC_W = 15                  # local quality: the mean Phred over the read bases within +-LOC_W (the base itself included)
LOC_EDGES = [0, 8, 12, 16, 20, 24, 28, 32, 36, 40, 43, 46, 200]
NL = len(LOC_EDGES) - 1


def local_bin(q):
    """Index (0..NL-1) of the local mean Phred (window +-LOC_W, shrinking at the ends) of every base of a Phred array."""
    q = np.asarray(q, dtype=float)
    ker = np.ones(2 * LOC_W + 1)
    num = np.convolve(q, ker, mode="same"); cnt = np.convolve(np.ones(len(q)), ker, mode="same")
    return np.clip(np.searchsorted(LOC_EDGES, num / np.maximum(cnt, 1), side="right") - 1, 0, NL - 1)


def run_ctx(arr):
    """Context of every position of a uint8 sequence: 0 inside a run, min(run length, 6) at its first base."""
    n = len(arr)
    if n == 0:
        return np.zeros(0, dtype=np.int8)
    starts = np.flatnonzero(np.concatenate(([True], arr[1:] != arr[:-1])))
    lens = np.diff(np.concatenate((starts, [n])))
    ctx = np.zeros(n, dtype=np.int8)
    ctx[starts] = np.minimum(lens, 6)
    return ctx


def pack(a):
    return base64.b64encode(zlib.compress(np.asarray(a, dtype=np.uint8).tobytes(), 9)).decode()


def unpack(s):
    return np.frombuffer(zlib.decompress(base64.b64decode(s)), dtype=np.uint8)


class OntQModel:
    CH = 256                # bases scanned per vectorised step
    counts = None           # set to a dict to count the true events a simulation draws (validation, not used otherwise)

    def __init__(self, prof):
        if isinstance(prof, str):
            prof = json.load(open(prof))
        self.prof = prof
        qb = np.zeros(MAXQ, dtype=np.int16)
        for i, (lo, hi) in enumerate(prof["qbins"]):
            qb[lo:hi + 1] = i
            if hi == prof["qbins"][-1][1]:
                qb[hi + 1:] = i
        self.qbin = qb
        self.pdel = np.array(prof["del_rate"], dtype=float)
        self.pir = np.array(prof["ins_rep_rate"], dtype=float)
        self.pio = np.array(prof["ins_other_rate"], dtype=float)
        self.psub = np.array(prof["sub_rate"], dtype=float)
        self.dlen = [np.cumsum(np.array(prof["del_len"][str(c)], dtype=float)) for c in range(NC)]
        self.dlen = [d / d[-1] if d[-1] > 0 else np.array([1.0]) for d in self.dlen]
        sm = np.array(prof["sub_matrix"], dtype=float)
        self.submat = np.cumsum(sm / np.maximum(sm.sum(1, keepdims=True), 1e-12), axis=1)
        self.lengths = [int(x) for x in prof["lengths"]]
        tr = sorted((unpack(t) for t in prof["tracks"]), key=len)
        self.tracks = tr
        lh = prof.get("local_h")      # H[event][q bin][local-quality bin]: the rate at a Phred depends on the neighbourhood
        self.hdel = np.array(lh["del"]) if lh else None
        self.hins = np.array(lh["ins"]) if lh else None
        self.hsub = np.array(lh["sub"]) if lh else None
        self.resid = np.array(prof.get("read_residual") or [1.0])   # per-read over-dispersion draws (mean 1)
        il = prof.get("ins_len")
        self.ilen = None
        if il:
            self.ilen = {k: np.cumsum(np.array(il[k], dtype=float)) for k in ("rep", "other")}
            self.ilen = {k: (v / v[-1] if v[-1] > 0 else np.array([1.0])) for k, v in self.ilen.items()}
            self.icont = prof["ins_cont"]
        g_ = prof.get("base_gain") or {}
        one = [[1.0] * 4, [1.0] * 4]                    # gain[context class (1-2, 3+)][base in read orientation]
        # lookup [context, base]: contexts 0 and unknown bases (index 4) have gain 1
        self.gdel = np.ones((NC, 5)); self.grep = np.ones((NC, 5))
        for tab, key in ((self.gdel, "del"), (self.grep, "rep")):
            gg = g_.get(key, one)
            for c in range(1, NC):
                tab[c, :4] = gg[0 if c <= 2 else 1]
        self.track_len = np.array([len(t) for t in tr])
        self.ends = bool(prof.get("ends", False))
        self.pool = {}
        if self.ends:
            for side in ("head", "tail"):
                e = prof["end_pools"][side]
                self.pool[side] = (float(e["p_long"]), [unpack(q) for q in e["long"]],
                                   float(e["p_short"]), [unpack(q) for q in e["short"]])

    # ---- quality tracks
    def draw_track(self, need, g):
        """A Phred array of at least `need` values: a slice of one real track, joined with more draws when short."""
        out, have = [], 0
        while have < need:
            want = need - have
            i = int(np.searchsorted(self.track_len, want))
            if i >= len(self.tracks):
                t = self.tracks[int(g.integers(len(self.tracks)))]       # all shorter: take a random one, join
                out.append(t); have += len(t)
                continue
            j = min(len(self.tracks) - 1, i + int(g.integers(0, 25)))   # one of the 25 nearest tracks that fit
            t = self.tracks[j]
            s = int(g.integers(0, len(t) - want + 1))
            out.append(t[s:s + want]); have += want
        return out[0] if len(out) == 1 else np.concatenate(out)

    # ---- the walk
    def mutate(self, template, rng, minus=False):
        """(read sequence, Phred array) in the template's orientation. `rng` is a random.Random: one getrandbits."""
        g = np.random.default_rng(rng.getrandbits(64))
        tm = np.frombuffer(template.encode(), dtype=np.uint8)
        L = len(tm)
        ctx = run_ctx(tm)
        bi = _B2I[tm]
        # the homopolymer indel rates depend on the base IN READ ORIENTATION (a run of A on a plus read behaves like a run
        # of T on a minus read, measured in 3 isolates): the template is in reference orientation, so complement for minus
        br = np.where(bi < 4, 3 - bi, 4) if minus else bi
        track = self.draw_track(int(L * 1.1) + 300, g)
        f = float(self.resid[int(g.integers(len(self.resid)))])       # the read's over-dispersion beyond Poisson
        pdel, pir, pio, psub = self.pdel * f, self.pir * f, self.pio * f, self.psub * f
        qb = self.qbin[np.minimum(track, MAXQ - 1)]
        lb = local_bin(track) if self.hdel is not None else None
        out, oq = [], []
        j = t = 0
        CH = self.CH
        while t < L:
            if j + CH > len(track):
                more = self.draw_track(int(L * 0.3) + CH, g)
                track = np.concatenate((track, more)); qb = self.qbin[np.minimum(track, MAXQ - 1)]
                lb = local_bin(track) if self.hdel is not None else None
            hi = min(CH, L - t)                     # read bases to scan: the template pointer cannot pass L
            jq = qb[j:j + hi]
            tc = ctx[t:t + hi]                      # context while no event has shifted the pointer
            ud, ui, us = g.random(hi), g.random(hi), g.random(hi)
            bt = br[t:t + hi]
            gd = self.gdel[tc, bt]; gr = self.grep[tc, bt]
            if lb is not None:
                jl = lb[j:j + hi]
                hd, hi_, hs = self.hdel[jq, jl], self.hins[jq, jl], self.hsub[jq, jl]
            else:
                hd = hi_ = hs = 1.0
            ev = (ud < np.minimum(pdel[jq, tc] * gd * hd, 1.0)) | (ui < np.minimum((pir[jq, tc] * gr + pio[jq, tc]) * hi_, 1.0)) \
                | (us < np.minimum(psub[jq] * hs, 1.0))
            e = int(np.argmax(ev)) if ev.any() else hi
            if e:                                    # the event-free stretch is copied
                out.append(tm[t:t + e]); oq.append(track[j:j + e]); j += e; t += e
            if e == hi:
                continue
            b = int(qb[j])
            u_ui, u_us = ui[e], us[e]
            h1 = (self.hdel[b, lb[j]], self.hins[b, lb[j]], self.hsub[b, lb[j]]) if lb is not None else (1.0, 1.0, 1.0)
            if ud[e] < min(pdel[b, ctx[t]] * self.gdel[ctx[t], br[t]] * h1[0], 1.0):
                m = int(np.searchsorted(self.dlen[int(ctx[t])], g.random())) + 1
                t += min(m, L - t)
                if self.counts is not None:
                    self.counts["del"] = self.counts.get("del", 0) + 1
                if t >= L:
                    break
            c = int(ctx[t])
            pr, po = pir[b, c] * self.grep[c, br[t]] * h1[1], pio[b, c] * h1[1]
            if u_ui < min(pr + po, 1.0):
                # an insertion EVENT of m bases (real ones are multi-base: 32 % in AF8), each with the track's quality at its
                # position; the template does not advance. "repeat": the first base repeats the template base t (an
                # aligner left-aligns an insertion that repeats the base before it, so this is also that class);
                # "other": a base that is neither of the template bases beside it.
                kd = "rep" if u_ui < pr else "other"
                m = (int(np.searchsorted(self.ilen[kd], g.random())) + 1) if self.ilen else 1
                if kd == "rep":
                    first = int(bi[t])
                else:
                    ok = [x for x in range(4) if x != bi[t] and not (t > 0 and x == bi[t - 1])]
                    first = ok[int(g.integers(len(ok)))]
                if first > 3:
                    first = int(g.integers(4))
                bases = np.full(m, first, dtype=np.int64)
                if m > 1:
                    pc = self.icont[kd] if self.ilen else 0.0
                    other = g.integers(0, 4, m - 1)
                    bases[1:] = np.where(g.random(m - 1) < pc, first, other)
                if self.counts is not None:
                    self.counts["ins"] = self.counts.get("ins", 0) + 1
                out.append(_I2B[bases]); oq.append(track[j:j + m]); j += m
                continue
            elif u_us < min(psub[b] * h1[2], 1.0) and bi[t] < 4:
                k = int(np.searchsorted(self.submat[bi[t]], g.random()))
                k = min(k, 3)
                if k == bi[t]:
                    k = (k + 1) % 4
                out.append(_I2B[k:k + 1]); oq.append(track[j:j + 1]); t += 1
            else:
                out.append(tm[t:t + 1]); oq.append(track[j:j + 1]); t += 1
            j += 1
        if not out:
            return "", np.zeros(0, dtype=np.uint8)
        return np.concatenate(out).tobytes().decode(), np.concatenate(oq)

    def read(self, template, rng, minus):
        """Errors in reference orientation, then the strand flip. Returns (seq, qual string)."""
        seq, q = self.mutate(template, rng, minus)
        if minus:
            seq = seq.translate(_RC)[::-1]
            q = q[::-1]
        return seq, qstr(q)

    def add_ends(self, seq, qual, rng):
        """Junk head / tail by the measured clip distribution (profile["ends"] false: nothing, no draw)."""
        if not self.ends:
            return seq, qual
        g = np.random.default_rng(rng.getrandbits(64))
        parts = []
        for side in ("head", "tail"):
            p_long, lg, p_short, sh = self.pool[side]
            u = g.random(); v = g.random()
            qs = lg if u < p_long else (sh if v < p_short else None)
            if qs:
                q = qs[int(g.integers(len(qs)))]
                s = _I2B[g.integers(0, 4, len(q))].tobytes().decode()
                parts.append((s, qstr(q)))
            else:
                parts.append(("", ""))
        return parts[0][0] + seq + parts[1][0], parts[0][1] + qual + parts[1][1]


_RC = str.maketrans("ACGTacgtN", "TGCAtgcaN")


def qstr(q):
    return (np.minimum(np.asarray(q, dtype=np.int16), 93) + 33).astype(np.uint8).tobytes().decode()
