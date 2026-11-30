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
ap.add_argument("--K", type=int, help="look only for hypergraphs with at most K edges (infeasible: m(n,v) > K)")
ap.add_argument("--sym", action="store_true", help="vertex degrees non-increasing (valid symmetry breaking)")
ap.add_argument("--exact", action="store_true", help="exactly K edges (to split a cube by edge count)")
ap.add_argument("--mindeg", type=int, help="cube: vertex v-1 has degree exactly d, every vertex at least d")
ap.add_argument("--pairs", action="store_true", help="every pair covered: valid only when m(n, v-1) > K")
a = ap.parse_args(); n, v = a.n, a.v
S = np.array([sum(1 << x for x in s) for s in combinations(range(v), n)], dtype=np.int64)
c = np.arange(1 << (v - 1), dtype=np.int64)
A = ((c[:, None] & S) == S) | ((c[:, None] & S) == 0)
A = np.unique(A, axis=0)
cons = [LinearConstraint(csr_matrix(A).astype(float), lb=1, ub=np.inf)]
inc = ((S[None, :] >> np.arange(v)[:, None]) & 1).astype(float)          # vertex x in set f
if a.K: cons.append(LinearConstraint(np.ones((1, len(S))), lb=a.K if a.exact else 0, ub=a.K))
if a.sym: cons.append(LinearConstraint(inc[:-1] - inc[1:], lb=0, ub=np.inf))
if a.mindeg is not None:
    cons.append(LinearConstraint(inc, lb=a.mindeg, ub=np.inf))
    cons.append(LinearConstraint(inc[-1:], lb=a.mindeg, ub=a.mindeg))
if a.pairs:
    P = np.array([inc[i] * inc[j] for i in range(v) for j in range(i + 1, v)])
    cons.append(LinearConstraint(P, lb=1, ub=np.inf))
r = milp(np.ones(len(S)), constraints=cons,
         integrality=np.ones(len(S)), bounds=Bounds(0, 1), options={"time_limit": a.time, "disp": False})
lb = r.mip_dual_bound if r.mip_dual_bound is not None else float("nan")
print(f"m({n},{v}): status {r.status} ({r.message}); best {None if r.x is None else int(round(r.x.sum()))}, "
      f"lower bound {lb:.2f}", flush=True)
