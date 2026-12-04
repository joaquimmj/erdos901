#!/usr/bin/env python3
"""Cheapest COMMON-COLOUR face of a fixed non-2-colourable u-uniform C (weaker than containment).

Tied-face lemma, general form: F (w-uniform, on V(C)) can be tied to C as soon as in every 2-colouring
there is a colour c in which C AND F both have a monochromatic edge.  Containment (every edge of C
contains a member of F, ../overlap/tau.py) is one way to get it.  Here: min |F| by CEGAR,
covering ILP over the w-subsets of V(C) (HiGHS) + SAT oracle (pysat) for a colouring that breaks it.
Usage: cface.py C.txt w [--extra k] [--out F.txt]   (--extra: k new vertices allowed in F)
The condition is symmetric in C and F, so cface.py F.txt u finds the cheapest C for a given small F.
"""
import sys
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from pysat.solvers import Cadical153

def read(fn): return [frozenset(map(int, l.split())) for l in open(fn) if l.strip()]

def breaker(C, F, V):
    """a colouring (dict v->bool red) with no colour c where C and F are both c-monochromatic, or None"""
    x = {v: i + 1 for i, v in enumerate(V)}; a = {True: len(V) + 1, False: len(V) + 2}
    s = Cadical153()
    for red in (True, False):
        sg = 1 if red else -1          # literal "v has colour red/blue"
        for e in C: s.add_clause([-a[red]] + [-sg * x[v] for v in e])      # a_c -> C has no c-mono edge
        for f in F: s.add_clause([a[red]] + [-sg * x[v] for v in f])       # not a_c -> F has no c-mono edge
    if not s.solve(): return None
    m = set(l for l in s.get_model() if l > 0)
    return {v: x[v] in m for v in V}

def common_ok(C, F, col):
    mono = lambda H, c: any(all(col[v] == c for v in e) for e in H)
    return any(mono(C, c) and mono(F, c) for c in (True, False))

def cface(C, w, tl=600, extra=0):
    V = sorted(set().union(*C)); V += list(range(max(V) + 1, max(V) + 1 + extra)); cand = [frozenset(t) for t in combinations(V, w)]
    rows, F = [], []
    while True:
        col = breaker(C, F, V)
        if col is None: return F
        cols = [c for c in (True, False) if any(all(col[v] == c for v in e) for e in C)]
        rows.append([j for j, f in enumerate(cand) if any(all(col[v] == c for v in f) for c in cols)])
        A = lil_matrix((len(rows), len(cand)))
        for i, r in enumerate(rows):
            for j in r: A[i, j] = 1
        r = milp(np.ones(len(cand)), constraints=[LinearConstraint(A.tocsr(), lb=1, ub=np.inf)],
                 integrality=np.ones(len(cand)), bounds=Bounds(0, 1), options={"time_limit": tl})
        if r.status == 2: raise SystemExit(f"no common-colour partner of uniformity {w} on these vertices (proved infeasible)")
        assert r.status == 0, r.message      # optimal on the pool => final F is optimal
        F = [cand[j] for j in np.flatnonzero(r.x > .5)]

if __name__ == "__main__":
    C = read(sys.argv[1]); w = int(sys.argv[2])
    ex = int(sys.argv[sys.argv.index("--extra") + 1]) if "--extra" in sys.argv else 0
    F = cface(C, w, extra=ex)
    # brute-force check of the common-colour condition when V(C) is small enough
    V = sorted(set().union(*C, *F))
    if len(V) <= 20:
        for b in range(1 << (len(V) - 1)):
            assert common_ok(C, F, {v: bool(b >> i & 1) for i, v in enumerate(V)})
    print(f"{sys.argv[1]} |C|={len(C)} u={len(C[0])} w={w} extra={ex}: common-colour face {len(F)} (optimal)"
          + (" brute-force checked" if len(V) <= 20 else ""))
    if "--out" in sys.argv:
        with open(sys.argv[sys.argv.index("--out") + 1], "w") as f:
            for e in F: f.write(" ".join(map(str, sorted(e))) + "\n")
