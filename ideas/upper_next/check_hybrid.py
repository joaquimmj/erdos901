#!/usr/bin/env python3
"""Same optimistic relaxation as check_opt.py mixed, but in the SMALL-v region where products live, with two
heavy weights u1, u2 at once.  Floating, heuristic.  Usage: check_hybrid.py n u1 u2 (u2 = 0: one weight)"""
import sys, itertools
import numpy as np
from math import comb, log, log1p
from scipy.optimize import linprog
M = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51, 6: 147, 7: 421, 8: 1163, 9: 2401}
n, u1, u2 = map(int, sys.argv[1:4])
def relax(v, p1, p2):
    types = []
    for i in range(0, min(p1, n // u1 + 1) + 1):
        for j in range(0, (min(p2, n // u2 + 1) if u2 else 0) + 1):
            k = max(0, n - u1 * i - (u2 * j if u2 else 0))
            if k <= v and i + j + k >= 2: types.append((k, i, j))
    if not types: return float("inf")
    A = []; B = []
    for a in range(v + 1):
        for b in range(p1 + 1):
            for c in range(p2 + 1):
                if (a, b, c) > (v - a, p1 - b, p2 - c): continue
                row = []
                for k, i, j in types:
                    T = comb(v, k) * comb(p1, i) * comb(p2, j)
                    q = (comb(a, k) * comb(b, i) * comb(c, j) + comb(v - a, k) * comb(p1 - b, i) * comb(p2 - c, j)) / T
                    row.append(60.0 if q > 1 - 1e-12 else -log1p(-q))
                A.append(row); B.append(max(log(comb(v, a) * comb(p1, b) * comb(p2, c)), 1e-3))
    cost = np.array([float(M[u1]) ** i * (float(M[u2]) ** j if u2 else 1) for k, i, j in types])
    A = np.array(A) / cost * 1e6
    r = linprog(np.ones(len(cost)), A_ub=-A, b_ub=-np.array(B), method="highs")
    return r.fun * 1e6 if r.status == 0 else float("inf")
P1 = (3, 4, 5, 7, 9, 12, 15); P2 = (2, 3, 4, 6) if u2 else (0,)
V = (0, 2, 4, 6, 8, 11, 15, 20, 30, 45, 70, 110)
if u2: V = V[:9]
res = sorted((relax(v, p, q), v, p, q) for v in V for p in P1 for q in P2)
print(f"n={n} u={u1},{u2}: best relaxed cost {res[0][0]:.5g} at (v,p1,p2)={res[0][1:]}; next {res[1][0]:.5g} {res[1][1:]}", flush=True)
