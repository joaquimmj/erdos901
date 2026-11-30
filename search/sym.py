#!/usr/bin/env python3
"""Weighted products with symmetric classes of single vertices (search/wprod.py, larger sizes).

Components: heavy ones (weights u_i, m(u_i) edges each) plus classes of identical blocks:
`--pairs k` adds k pairs {a_j, b_j}, `--singles s` adds s single vertices.  Solutions are taken
invariant under all permutations of the pairs and of the singles, so one 0/1 variable stands for a
whole orbit of skeleton sets: (heavy subset, x pairs giving a, y giving b, z giving both, w singles).
Rows are colourings up to the same symmetry: (heavy colours, numbers of pairs coloured RR RB BR BB,
number of red singles).  Abbott-Hanson-Toft is the case of one heavy component and k = n pairs.
Usage: sym.py --n 7 --heavy 5 --pairs 7          (expect 421)
"""
import argparse, itertools, math, os, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wprod import M

def comps(k, parts):
    for c in itertools.combinations(range(k + parts - 1), parts - 1):
        b = (-1,) + c + (k + parts - 1,)
        yield tuple(b[i + 1] - b[i] - 1 for i in range(parts))

def solve(n, heavy, k, s, target=None, tl=600):
    h = len(heavy)
    pats = [(x, y, z) for x in range(k + 1) for y in range(k + 1 - x) for z in range(k + 1 - x - y)]
    cols = []
    for H in range(1 << h):
        hw = sum(heavy[i] for i in range(h) if H >> i & 1); hc = math.prod(M[heavy[i]] for i in range(h) if H >> i & 1)
        for (x, y, z) in pats:
            for w in range(s + 1):
                tot = hw + x + y + 2 * z + w
                small = min([heavy[i] for i in range(h) if H >> i & 1] + ([1] if x + y + z + w else []), default=0)
                if tot < n or tot - small >= n: continue          # minimal sets only
                size = math.factorial(k) // (math.factorial(x) * math.factorial(y) * math.factorial(z) * math.factorial(k - x - y - z)) * math.comb(s, w)
                cost = size * hc
                if target is None or cost <= target: cols.append((H, x, y, z, w, cost))
    if not cols: return None, True, []
    C = np.array(cols, dtype=np.int64)
    rows = [(Hc, t, r) for Hc in range(1 << max(h - 1, 0)) for t in comps(k, 4) for r in range(s + 1)]   # heavy 0 red (bit = blue)
    Hc = np.array([q[0] for q in rows]); T = np.array([q[1] for q in rows]); R = np.array([q[2] for q in rows])
    Hs, x, y, z, w = (C[:, i] for i in range(5))
    full = (1 << h) - 1
    redH = (~(Hc[:, None] << 1) & full) if h else np.zeros((len(rows), 1), np.int64)   # heavy components coloured red
    def side(mono_heavy, both, aonly, bonly, singles):
        rem = both[:, None] - z[None, :]
        ok = ((Hs[None, :] & ~mono_heavy) == 0) & (rem >= 0)
        ok &= (x[None, :] <= rem + aonly[:, None]) & (y[None, :] <= rem + bonly[:, None])
        ok &= (x[None, :] + y[None, :] <= rem + aonly[:, None] + bonly[:, None]) & (w[None, :] <= singles[:, None])
        return ok
    RR, RB, BR, BB = T[:, 0], T[:, 1], T[:, 2], T[:, 3]
    A = side(redH, RR, RB, BR, R) | side(full & ~redH, BB, BR, RB, s - R)    # a red & b blue is RB
    if not A.any(axis=1).all(): return None, True, []
    A = np.unique(A, axis=0); cost = C[:, 5].astype(float)
    cons = [LinearConstraint(csr_matrix(A).astype(float), lb=1, ub=np.inf)]
    if target: cons.append(LinearConstraint(cost.reshape(1, -1), lb=0, ub=target))
    r = milp(cost, constraints=cons, integrality=np.ones(len(cost)), bounds=Bounds(0, 1),
             options={"time_limit": tl, "disp": False})
    if r.x is None: return None, r.status == 2, []
    sel = [tuple(int(t) for t in cols[i][:5]) for i in np.flatnonzero(r.x > .5)]
    return int(round(cost[r.x > .5].sum())), r.status == 0, sel

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True); ap.add_argument("--heavy", default="")
    ap.add_argument("--pairs", type=int, default=0); ap.add_argument("--singles", type=int, default=0)
    ap.add_argument("--target", type=int); ap.add_argument("--time", type=float, default=600)
    ap.add_argument("--known", default="")
    ap.add_argument("--chain", type=int); ap.add_argument("--hmax", type=int, default=3); ap.add_argument("--smax", type=int, default=6)
    a = ap.parse_args()
    M.update({int(q): int(v) for q, v in (t.split(":") for t in a.known.split(",") if t)})
    if a.chain:      # n = a.n .. a.chain, heavy multisets of size <= --hmax, pairs <= n + 2, singles <= --smax
        import time, recur
        t0 = time.time()
        for q in range(5, a.n):          # bounds below n not given: the published recurrences
            recur.m.update(wprod.M if 'wprod' in globals() else M)
            (wprod.M if 'wprod' in globals() else M).setdefault(q, min(recur.candidates(q))[0])
        for n in range(a.n, a.chain + 1):
            recur.m.update(M); best = min(min(recur.candidates(n))[0], M.get(n, 10 ** 30)); how = "known"
            for hn in range(0, a.hmax + 1):
                for hv in itertools.combinations_with_replacement(range(n - 1, 1, -1), hn):
                    if sum(hv) > 3 * n: continue
                    for k in range(0, n + 3):
                        for sg in range(0, a.smax + 1):
                            if sum(hv) + 2 * k + sg < n: continue
                            c, ok, sel = solve(n, list(hv), k, sg, best - 1, a.time)
                            if c is not None:
                                best, how = c, f"heavy {list(hv)} pairs {k} singles {sg} orbits {sel}"
                                print(f"   [{time.time()-t0:.0f}s] n={n} -> {c}  {how}", flush=True)
            M[n] = best
            print(f"[{time.time()-t0:.0f}s] n={n} best {best} (published {recur.TABLE2.get(n)}) {how}", flush=True)
        sys.exit(0)
    heavy = [int(t) for t in a.heavy.split(",") if t]
    c, ok, sel = solve(a.n, heavy, a.pairs, a.singles, a.target, a.time)
    print(f"n={a.n} heavy={heavy} pairs={a.pairs} singles={a.singles}: cost {c} proved={ok}")
    for t in sel: print("  heavy subset", t[0], "pattern a,b,both,singles", t[1:])
