#!/usr/bin/env python3
"""Floating search for better random bounds than alteration.txt (every v, continuous optimum in m), and for the
MIXED random family: x single vertices + p components of weight u, each random set = j components + (n-u*j) singles.
Expected proper colourings are averaged over (a red singles, b red components).  Cost m(u)^j per set.
Usage: check_opt.py plain n lo hi | check_opt.py mixed n u"""
import sys
from math import lgamma, log, log1p, exp
def lc(a, b): return lgamma(a + 1) - lgamma(b + 1) - lgamma(a - b + 1) if 0 <= b <= a else -1e300
def opt(terms, cost=1.0):
    """min over m of cost*m + E/2-ish; terms = [(log multiplicity, -log q)]; each repair costs one set as well"""
    f = lambda m: m + sum(exp(min(t - m * r, 600)) for t, r in terms) / 2
    lo, hi = 1.0, 1e15
    for _ in range(200):                       # convex in m: ternary search on a log scale
        a = exp((2 * log(lo) + log(hi)) / 3); b = exp((log(lo) + 2 * log(hi)) / 3)
        if f(a) < f(b): hi = b
        else: lo = a
    return cost * f(lo), lo
def terms(v, n, p=0, j=0):
    T = []; base = lc(v, n) + lc(p, j)
    for a in range(v + 1):
        for b in range(p + 1):
            q = exp(lc(a, n) + lc(b, j) - base) + exp(lc(v - a, n) + lc(p - b, j) - base)
            if q >= 1 - 1e-13: continue
            T.append((lc(v, a) + lc(p, b), -log1p(-q)))
    return T
if sys.argv[1] == "plain":
    n, lo, hi = map(int, sys.argv[2:])
    print("n", n, "best (bound, m, v)", min(opt(terms(v, n)) + (v,) for v in range(lo, hi + 1)), flush=True)
else:
    # Set types j = 0..floor(n/u) may be mixed freely (a single type j>0, k>0 never works: all components red, singles blue).
    # Relaxation: LP min sum_j x_j M^j s.t. for every (a,b) with expected count: sum_j x_j (-ln q_j) >= ln(multiplicity).
    # It only asks each class expectation <= 1, so it is OPTIMISTIC; compare with the same relaxation at p = 0.
    import numpy as np
    from scipy.optimize import linprog
    n, u = map(int, sys.argv[2:4]); M = {2: 3, 3: 7, 4: 23, 5: 51}[u]
    def relax(v, p):
        A = []; B = []
        for a in range(v + 1):
            for b in range(p + 1):
                row = []
                for j in range(0, n // u + 1):
                    k = n - u * j; base = lc(v, k) + lc(p, j)
                    if v < k or p < j: row.append(0.0); continue
                    q = exp(lc(a, k) + lc(b, j) - base) + exp(lc(v - a, k) + lc(p - b, j) - base)
                    row.append((-log1p(-q) if q < 1 - 1e-12 else 60.0) / float(M) ** j * 1e6)
                A.append(row); B.append(lc(v, a) + lc(p, b))
        r = linprog(np.ones(len(A[0])), A_ub=-np.array(A), b_ub=-np.array(B), method="highs")
        return (r.fun * 1e6, [round(x * 1e6 / r.fun / 1e6, 4) for x in r.x]) if r.status == 0 else (float("inf"), [])
    b0 = min((relax(v, 0)[0], v) for v in range(n * n // 5, n * n * 7 // 10, 4))
    print(f"n={n} u={u}: plain relaxation {b0[0]:.6g} (v={b0[1]})", flush=True)
    for p in (1, 2, 3, 5, 8, 12, 20, 40):
        g = min((relax(v, p) + (v,) for v in range(n * n // 6, n * n * 6 // 10, 12)), key=lambda t: t[0])
        print(f"   p={p}: {g[0]:.6g} ratio {g[0]/b0[0]:.4f} v={g[2]} cost share by j {g[1]}", flush=True)
