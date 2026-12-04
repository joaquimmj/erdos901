#!/usr/bin/env python3
"""tau_k(C): fewest (u-k)-sets such that every edge of the u-uniform C contains one of them.
Such a family F is non-2-colourable (a monochromatic edge of C contains a monochromatic member of F)
and, used together with C, has the SAME colour as C: a face of weight u-k tied to C.
Usage: tau.py edges.txt k [--out f]   (exact set-cover ILP, HiGHS)"""
import sys
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def tau(E, k):
    cand = sorted({frozenset(s) for e in E for s in combinations(sorted(e), len(e) - k)}, key=sorted)
    A = lil_matrix((len(E), len(cand)))
    for i, e in enumerate(E):
        for j, s in enumerate(cand):
            if s <= e: A[i, j] = 1
    r = milp(np.ones(len(cand)), constraints=[LinearConstraint(A.tocsr(), lb=1, ub=np.inf)],
             integrality=np.ones(len(cand)), bounds=Bounds(0, 1), options={"time_limit": 300})
    F = [cand[j] for j in range(len(cand)) if r.x[j] > .5]
    assert all(any(s <= e for s in F) for e in E)
    return len(F), r.status == 0, F

if __name__ == "__main__":
    E = [frozenset(map(int, l.split())) for l in open(sys.argv[1]) if l.strip()]
    t, ok, F = tau(E, int(sys.argv[2]))
    print(f"{sys.argv[1]} |C|={len(E)} u={len(E[0])} k={sys.argv[2]}: tau={t} optimal={ok}")
    if len(sys.argv) > 4:
        with open(sys.argv[4], "w") as f:
            for s in F: f.write(" ".join(map(str, sorted(s))) + "\n")
