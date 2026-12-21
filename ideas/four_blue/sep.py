"""Separation and measurement for the w2 rows (floats).

y = distribution of the unordered type of four random distinct edges (length = number of types); the probability of
an ordered pattern p is y[type(p)] / |orbit|.  For a prescription, with E the conditional expectation given the
fixed rows (f = 2: and |E & F| = i):
    plain(b, word) = E[errors + sum_B p_1(B)]          (manuscript's path test when f = 2)
    new(b, word)   = E[errors + sum_B phi_B]           with phi chosen per class (min over the minimal covers)
A row is violated by y iff its bound is < 1.  The gain of the new rows is plain - new on the same prescription,
and min plain vs min new over prescriptions.
"""
import numpy as np, itertools as it, time
from functools import lru_cache
from types4 import canon
from fast4 import Pat, event, fa
from greedy4 import norm_key, cells_of, classes, monomials, best_cover, plain_option


class Ctx:
    def __init__(s, P, y, K, f, i=None):
        s.P, s.K, s.f, s.i = P, K, f, i
        sub = np.arange(len(P.G)) if f < 2 else np.where(P.i2 == i)[0]
        w = y[P.typ[sub]] / P.orbit[P.typ[sub]]
        keep = w > 0; s.sub = sub[keep]; s.w = w[keep]; s.G = P.G[s.sub]
        s.mass = s.w.sum(); s.D = cells_of(f, P.n, P.v, i); s.nc = len(s.D)
        s.cellm = [m & ((1 << f) - 1) for m in range(16)]
        s.coef = lambda k: float(np.prod([K - f - x for x in range(k)]))
        s.cache = {}

    # ---------------- generic weighted event (normalised probabilities, conditional on the class)
    def ev(s, b, word, brow, wit, ts, exact):
        key = (b, word, brow, wit, ts, exact)
        if key not in s.cache:
            fs = [[t for t in range(len(word)) if word[t] == c] for c in range(s.nc)]
            blue = [s.D[c] - b[c] - len(fs[c]) for c in range(s.nc)]
            s.cache[key] = float(s.w @ event(s.G, s.f, s.D, b, word, fs, blue, s.cellm, brow, wit, ts, exact)) / s.mass
        return s.cache[key]

    def errors(s, b, word):
        f, D, G = s.f, s.D, s.G; blue = [D[c] - b[c] - word.count(c) for c in range(s.nc)]; tot = 0.
        for row in range(f + 1):
            r1 = np.ones(len(G)); r2 = np.ones(len(G))
            for c in range(s.nc):
                nc = G[:, [m for m in range(16) if (m >> row) & 1 and s.cellm[m] == c]].sum(1)
                r1 *= fa(b[c], nc) / fa(D[c], nc); r2 *= fa(blue[c], nc) / fa(D[c], nc)
            tot += (1 if row < f else s.K - f) * float(s.w @ (r1 + r2)) / s.mass
        return tot

    def mono_cost(s, b, word, bk, mon, ts, exact):
        """expected value of one monomial (with its multiplicities (K-f)_k) for B of kind bk"""
        f = s.f; brow = bk if bk >= 0 else f; nxt = f + (0 if bk >= 0 else 1); tot = 0.
        opts = [[(r, j, False) for r in range(f) if r != brow] if src == 'f' else [(None, j, True)] for j, src in mon]
        for combo in it.product(*opts):
            wl = []; r = nxt
            for row, j, samp in combo:
                if samp: wl.append((r, j)); r += 1
                else: wl.append((row, j))
            tot += s.coef(r - f) * s.ev(b, word, brow, tuple(wl), ts, exact)
        return tot

    def analyse(s, b, word, fam='w2'):
        """returns (base, plain, best, choice): base = errors; plain / best = sum over the classes of the cost of
        p_1 / of the cheapest cover"""
        b = tuple(b); word = tuple(word); h = len(word); f = s.f
        base = s.errors(b, word); plain = best = 0.; choice = {}
        for cl in classes(fam, f, h):
            bk, ts, ex = cl; J = len(ts)
            costs = {m: s.mono_cost(b, word, bk, m, ts, ex) for m in monomials(f, bk >= 0, J)}
            p = sum(costs[m] for m in plain_option(f, bk >= 0))
            v, o = best_cover(costs, f, bk >= 0, J)
            plain += p; best += v; choice[cl] = o
        return base, plain, best, choice

    def bounds(s, b, word, fam='w2'):
        base, pl, be, ch = s.analyse(b, word, fam)
        return base + pl, base + be, ch

    # ---------------- plain shortest path (manuscript's search idea, own implementation)
    def plain_dp(s):
        """best plain path by DP on count vectors: cost(path) = red endpoint(b) + sum of step costs + blue endpoint.
        Step costs from the engine with a one-letter 'word' placed after the counts (single + all later)."""
        D = s.D; nc = s.nc
        states = list(it.product(*[range(d + 1) for d in D]))
        # step cost at counts y, next cell q : expected number of (A,B) pivots with x = this point
        # = cost of the single-letter prescription b=y, word=(q,) minus its errors, where 'blue' = everything after
        def step(y, q):
            if y[q] >= D[q]: return None
            b = tuple(y); word = (q,); h = 1; tot = 0.
            for bk in list(range(s.f)) + [-1]:
                for mon in plain_option(s.f, bk >= 0):
                    tot += s.mono_cost(b, word, bk, mon, (0,), True)
            return tot
        def ered(y):
            return s.errors(tuple(y), ()) if True else 0
        # errors(b, ()) = red(b) + blue(D-b); split them: red part with blue empty is errors(b, word = all rest free)?
        # simpler: compute red and blue endpoint costs separately
        red = {}; blue = {}
        triv = s.trivial
        for y in states:
            red[y], blue[y] = s.endpoints(y)
            if triv(y, 'red'): red[y] = np.inf             # a fixed row wholly red: the row is >= 0 trivially
            if triv(y, 'blue'): blue[y] = np.inf
        best = {}
        order = sorted(states, key=sum)
        for y in order:
            c0 = red[y]; arg = (y, ())
            for q in range(nc):
                if y[q] > 0:
                    yp = tuple(v - (c == q) for c, v in enumerate(y))
                    st = s._step(yp, q, step)
                    if st is not None and best[yp][0] + st < c0: c0 = best[yp][0] + st; arg = (best[yp][1][0], best[yp][1][1] + (q,))
            best[y] = (c0, arg)
        tot = [(best[y][0] + blue[y], best[y][1]) for y in states]
        return min(tot)

    def trivial(s, y, side):
        rows = [[1, 3]] if s.f == 2 else [[1]] if s.f == 1 else []
        if s.f == 2: rows = [[1, 3], [2, 3]]
        for cs in rows:
            if side == 'red' and all(y[c] == s.D[c] for c in cs): return True
            if side == 'blue' and all(y[c] == 0 for c in cs): return True
        return False

    def _step(s, y, q, fn):
        k = ('step', y, q)
        if k not in s.cache: s.cache[k] = fn(y, q)
        return s.cache[k]

    def endpoints(s, y):
        """red endpoint with red counts y; blue endpoint with blue counts D - y (positions after y)"""
        f, D, G = s.f, s.D, s.G; r = 0.; bl = 0.
        for row in range(f + 1):
            r1 = np.ones(len(G)); r2 = np.ones(len(G))
            for c in range(s.nc):
                nc = G[:, [m for m in range(16) if (m >> row) & 1 and s.cellm[m] == c]].sum(1)
                r1 *= fa(y[c], nc) / fa(D[c], nc); r2 *= fa(D[c] - y[c], nc) / fa(D[c], nc)
            mu = 1 if row < f else s.K - f
            r += mu * float(s.w @ r1) / s.mass; bl += mu * float(s.w @ r2) / s.mass
        return r, bl


def path_from(D, start, word):
    return tuple(start), tuple(word)


def local_search(C, b, word, iters=60, hmax=7, rng=None, verbose=False, fam='w2', width=40):
    """improve the NEW bound by moves on (b, word)"""
    import random
    rng = rng or random.Random(0); D = C.D; nc = C.nc
    def ok(b, w):
        return len(w) >= 1 and len(w) <= hmax and all(b[c] >= 0 and b[c] + w.count(c) <= D[c] for c in range(nc))
    cur = (tuple(b), tuple(word)); pl, nw, ch = C.bounds(*cur, fam=fam); best = (nw, cur, pl)
    for itn in range(iters):
        b, w = best[1]; cands = []
        for t in range(len(w)):
            for q in range(nc):
                if q != w[t]: cands.append((b, w[:t] + (q,) + w[t + 1:]))
            cands.append((b, w[:t] + w[t + 1:]))
            # move the free point to the red prefix / to the blue end
            cands.append((tuple(x + (c == w[t]) for c, x in enumerate(b)), w[:t] + w[t + 1:]))
        for t in range(len(w) + 1):
            for q in range(nc): cands.append((b, w[:t] + (q,) + w[t:]))
        for c in range(nc):
            for d in (-1, 1): cands.append((tuple(x + d * (k == c) for k, x in enumerate(b)), w))
            # first red point of cell c becomes the first free point, or last free -> red...
            cands.append((tuple(x - (k == c) for k, x in enumerate(b)), (c,) + w))
        cands = [x for x in set(cands) if ok(*x)]
        rng.shuffle(cands); improved = False
        for x in cands[:width]:
            p, n_, _ = C.bounds(*x, fam=fam)
            if n_ < best[0] - 1e-12: best = (n_, x, p); improved = True
        if verbose: print("   ls", itn, "%.5f" % best[0], best[1], flush=True)
        if not improved: break
    return best


def y_of_hypergraph(P, H, v):
    """distribution of the type of four random distinct edges of H (list of sets on range(v))"""
    from collections import Counter
    idx = {tuple(int(x) for x in g): k for k, g in enumerate(P.G)}
    masks = [sum(1 << x for x in e) for e in H]; full = (1 << v) - 1; pop = int.bit_count
    cnt = np.zeros(P.nt)
    for a, E in enumerate(masks):
        for b, F in enumerate(masks):
            if b == a: continue
            for c, G in enumerate(masks):
                if c in (a, b): continue
                regs = [full & ~(E | F | G)]
                base = {}
                cl = []
                for m in range(8):
                    x = full
                    for k, X in enumerate((E, F, G)): x &= X if (m >> k) & 1 else ~X
                    cl.append(x & full)
                occ = Counter(tuple(pop(x & Hm) for x in cl) for d, Hm in enumerate(masks) if d not in (a, b, c))
                for o, q in occ.items():
                    g = [0] * 16
                    for m in range(8): g[m] = pop(cl[m]) - o[m]; g[m | 8] = o[m]
                    cnt[P.typ[idx[tuple(g)]]] += q
    return cnt / cnt.sum()
