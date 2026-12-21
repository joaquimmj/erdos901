"""Vectorised (float) evaluation of the w2 rows of greedy4.py over all ordered patterns, rows over the 966 types,
and the separation / measurement tools.  Scores are divided by prod_c d_c! (probabilities of the events).
Exact integer recomputation of any key: greedy4.zscore (pure Python)."""
import numpy as np
from math import factorial
from itertools import combinations, product
from functools import lru_cache
from types4 import ordered_patterns, types
from greedy4 import parse_key, terms, norm_key, cells_of

FT = np.zeros((64, 32))
for a in range(64):
    for k in range(32):
        r = 1.0
        for x in range(k): r *= (a - x)
        FT[a, k] = r if a >= k else 0.0


def fa(a, k):
    """falling factorial, a and k integer arrays (a may be negative -> 0)"""
    a = np.asarray(a); k = np.asarray(k)
    ok = (a >= 0) & (k >= 0) & (a < 64) & (k < 32)
    return np.where(ok, FT[np.clip(a, 0, 63), np.clip(k, 0, 31)], 0.0)


class Pat:
    """ordered patterns of four distinct n-edges on v points"""
    def __init__(s, n=5, v=21):
        s.n, s.v = n, v
        s.G = np.array(ordered_patterns(n, v), dtype=np.int64)
        T, ix, tp = types(n, v); s.T = T; s.nt = len(T); s.typ = np.array(tp)
        orb = np.bincount(s.typ, minlength=s.nt); s.orbit = orb
        s.w24 = 24.0 / orb[s.typ]                     # rowvec[t] = sum_p in orbit (24/|orbit|) z_p
        s.i2 = s.G[:, [3, 7, 11, 15]].sum(1)          # |R0 & R1|

    def to_types(s, z):
        return np.bincount(s.typ, weights=z * s.w24, minlength=s.nt)


def _cells(f):
    fm = (1 << f) - 1
    return [m & fm for m in range(16)]


def zvec(P, key, K, sub=None, parts=False):
    """normalised score of every ordered pattern (or of the rows 'sub').  parts=True: also the -1 constant part."""
    fam, f, i, b, word, choice = parse_key(key)
    n, v = P.n, P.v; h = len(word)
    D = cells_of(f, n, v, i)
    if any(b[c] + word.count(c) > D[c] for c in range(len(D))): raise ValueError("overdrawn")
    if sub is None:
        sub = np.arange(len(P.G)) if f < 2 else np.where(P.i2 == i)[0]
    G = P.G[sub]; N = len(G); cellm = _cells(f)
    fs = [[t for t in range(h) if word[t] == c] for c in range(len(D))]
    blue = [D[c] - b[c] - len(fs[c]) for c in range(len(D))]
    z = np.zeros(N)
    def nrow(row):
        return [G[:, [m for m in range(16) if (m >> row) & 1 and cellm[m] == c]].sum(1) for c in range(len(D))]
    def err(row):
        nc = nrow(row); r1 = np.ones(N); r2 = np.ones(N)
        for c in range(len(D)):
            r1 *= fa(b[c], nc[c]) / fa(D[c], nc[c]); r2 *= fa(blue[c], nc[c]) / fa(D[c], nc[c])
        return r1 + r2
    for r in range(f): z += err(r)
    z += (K - f) * err(f)
    const = -np.ones(N)
    for k, brow, wit, ts, ex in _terms(key):
        coef = float(np.prod([K - f - x for x in range(k)]))
        z += coef * event(G, f, D, b, word, fs, blue, cellm, brow, wit, ts, ex)
    if parts: return z + const, const, sub
    return z + const, sub


@lru_cache(None)
def _terms(key):
    fam, f, i, b, word, choice = parse_key(key)
    return terms(fam, f, word, choice)


def event(G, f, D, b, word, fs, blue, cellm, brow, wit, ts, exact):
    N = len(G); tj = {j + 1: t for j, t in enumerate(ts)}
    valid = np.ones(N, bool); cand = []
    for row, j in wit:
        if j not in tj: return np.zeros(N)
        regs = [m for m in range(16) if (m >> brow) & 1 and (m >> row) & 1]
        valid &= G[:, regs].sum(1) == 1
        cand.append([(j, m) for m in regs if cellm[m] == word[tj[j]]])
    if len({j for _, j in wit}) < len(wit): return np.zeros(N)
    if not valid.any(): return np.zeros(N)
    wrows = [r for r, _ in wit]; wj = {j for _, j in wit}; free_js = [j for j in tj if j not in wj]
    tau = {row: tj[j] for row, j in wit}
    out = np.zeros(N)
    for combo in product(*cand):
        ms = [m for _, m in combo]
        if len(set(ms)) < len(ms): continue
        wt = valid.astype(float); Gc = G.copy()
        for j, m in combo: wt = wt * (Gc[:, m] == 1); Gc[:, m] -= 1
        if not wt.any(): continue
        xs = dict(combo)
        opts = [[(j, m) for m in range(16) if (m >> brow) & 1 and cellm[m] == word[tj[j]] and not any((m >> r) & 1 for r in wrows)] for j in free_js]
        for combo2 in product(*opts):
            w2 = wt.copy(); G2 = Gc.copy(); xs2 = dict(xs)
            for j, m in combo2:
                w2 = w2 * np.maximum(G2[:, m], 0); G2[:, m] -= 1; xs2[j] = m
            if not w2.any(): continue
            out += w2 * place(G2, D, b, word, fs, blue, cellm, brow, tau, xs2, tj, ts, exact)
    return out


def place(G, D, b, word, fs, blue, cellm, brow, tau, xs, tj, ts, exact):
    N = len(G); T = ts[-1]; res = np.ones(N)
    for c in range(len(D)):
        late_m = [m for m in range(16) if cellm[m] == c and (m >> brow) & 1]
        nl = G[:, late_m].sum(1)
        groups = {}
        for m in range(16):
            if cellm[m] != c or (m >> brow) & 1: continue
            tt = [tau[r] for r in tau if (m >> r) & 1]
            if tt: groups.setdefault(min(tt), []).append(m)
        late = blue[c] + (0 if exact else sum(1 for t in fs[c] if t > T))
        r = fa(late, nl); early = np.zeros(N, dtype=np.int64)
        xin = [j for j, m in xs.items() if cellm[m] == c]
        for tt in sorted(groups):
            k = G[:, groups[tt]].sum(1)
            avail = b[c] + sum(1 for t in fs[c] if t < tt) - sum(1 for j in xin if tj[j] < tt)
            r = r * fa(avail - early, k); early = early + k
        den = fa(D[c], nl + early + len(xin))
        res *= np.where(den > 0, r / np.where(den > 0, den, 1), 0.0)
    return res


def row(P, key, K):
    z, sub = zvec(P, key, K)
    full = np.zeros(len(P.G)); full[sub] = z
    return P.to_types(full)
