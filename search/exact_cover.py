#!/usr/bin/env python3
"""m(n, v) exactly as a set-cover ILP: one 0/1 variable per n-subset of v vertices, one row per
2-colouring (vertex v-1 blue): some chosen n-set is monochromatic.  HiGHS; prints the optimum
or the proven lower bound reached in the time limit.
Usage: exact_cover.py --n 5 --v 12 --time 600
"""
import argparse
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, required=True); ap.add_argument("--v", type=int, required=True)
ap.add_argument("--time", type=float, default=600)
a = ap.parse_args(); n, v = a.n, a.v
S = np.array([sum(1 << x for x in s) for s in combinations(range(v), n)], dtype=np.int64)
c = np.arange(1 << (v - 1), dtype=np.int64)
A = ((c[:, None] & S) == S) | ((c[:, None] & S) == 0)
A = np.unique(A, axis=0)
r = milp(np.ones(len(S)), constraints=[LinearConstraint(csr_matrix(A).astype(float), lb=1, ub=np.inf)],
         integrality=np.ones(len(S)), bounds=Bounds(0, 1), options={"time_limit": a.time, "disp": False})
lb = r.mip_dual_bound if r.mip_dual_bound is not None else float("nan")
print(f"m({n},{v}): status {r.status} ({r.message}); best {None if r.x is None else int(round(r.x.sum()))}, "
      f"lower bound {lb:.2f}", flush=True)
