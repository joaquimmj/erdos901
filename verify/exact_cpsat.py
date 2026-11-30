#!/usr/bin/env python3
"""Independent check of "m(n, v) > K" with OR-Tools CP-SAT (no code shared with search/).

Same model, written from the definition: a 0/1 variable per n-subset, at most K chosen, every
2-colouring of the v vertices (vertex v-1 blue) has a chosen monochromatic n-subset, and every pair
of vertices lies in a chosen n-subset (valid when m(n, v-1) > K, see REPORT.md).
Prints INFEASIBLE when no such hypergraph exists.
Usage: verify/exact_cpsat.py 5 13 50 [seconds]
"""
import sys
from itertools import combinations
from ortools.sat.python import cp_model
n, v, K = map(int, sys.argv[1:4]); T = float(sys.argv[4]) if len(sys.argv) > 4 else 3600
subsets = list(combinations(range(v), n))
m = cp_model.CpModel(); x = {s: m.NewBoolVar(str(s)) for s in subsets}
m.Add(sum(x.values()) <= K)
for c in range(1 << (v - 1)):
    red = [i for i in range(v) if c >> i & 1]; blue = [i for i in range(v) if not c >> i & 1]
    m.AddBoolOr([x[s] for s in combinations(red, n)] + [x[s] for s in combinations(blue, n)])
for i, j in combinations(range(v), 2):
    m.AddBoolOr([x[s] for s in subsets if i in s and j in s])
solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = T; solver.parameters.num_workers = 4
print(f"m({n},{v}) <= {K}?", solver.StatusName(solver.Solve(m)), f"{solver.WallTime():.0f}s", flush=True)
