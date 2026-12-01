#!/usr/bin/env python3
"""Independent check of "m(n, v) > K" with SCIP (no code shared with search/), cube by cube.

Model from the definition: a 0/1 variable per n-subset; at most K chosen; every 2-colouring of
the v vertices (vertex v-1 blue) has a chosen monochromatic n-subset; every pair of vertices lies
in a chosen n-subset (valid when m(n, v-1) > K); vertex v-1 has degree exactly d and every vertex
degree >= d (WLOG: v-1 is a vertex of minimum degree).  Run every d from 0 to floor(nK/v):
all infeasible means m(n, v) > K.
A 7th argument "exact" asks for exactly K edges (to split a hard cube by edge count).
An argument "d2=e" adds: vertex v-2 has degree exactly e and every vertex other than v-1 has degree
>= e (WLOG v-2 is a vertex of second smallest degree; run e = d .. floor((nK - d)/(v-1))).
Usage: verify/exact_scip.py 5 13 50 d [seconds] [exact] [d2=e]
"""
import sys
from itertools import combinations
from pyscipopt import Model, quicksum
n, v, K, d = map(int, sys.argv[1:5]); T = float(sys.argv[5]) if len(sys.argv) > 5 else 3600
sets = list(combinations(range(v), n))
m = Model(); m.hideOutput(); m.setParam("limits/time", T)
x = {s: m.addVar(vtype="B") for s in sets}
m.addCons(quicksum(x.values()) <= K)
if "exact" in sys.argv[6:]: m.addCons(quicksum(x.values()) >= K)
e = next((int(t[3:]) for t in sys.argv[6:] if t.startswith("d2=")), None)
for c in range(1 << (v - 1)):
    red = [i for i in range(v) if c >> i & 1]; blue = [i for i in range(v) if not c >> i & 1]
    m.addCons(quicksum([x[s] for s in combinations(red, n)] + [x[s] for s in combinations(blue, n)]) >= 1)
for i, j in combinations(range(v), 2):
    m.addCons(quicksum(x[s] for s in sets if i in s and j in s) >= 1)
for i in range(v):
    deg = quicksum(x[s] for s in sets if i in s)
    m.addCons(deg >= d)
    if i == v - 1: m.addCons(deg <= d)
    elif e is not None:
        m.addCons(deg >= e)
        if i == v - 2: m.addCons(deg <= e)
m.optimize()
print(f"m({n},{v}) <= {K} with minimum degree {d}, second {e}, argv {sys.argv[6:]}?", m.getStatus(), f"{m.getSolvingTime():.0f}s", flush=True)
