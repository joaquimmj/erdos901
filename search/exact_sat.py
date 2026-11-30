#!/usr/bin/env python3
"""Is there an n-uniform non-2-colourable hypergraph with at most K edges on v vertices?  SAT.

Variables: one per n-subset.  Clauses: every 2-colouring (vertex v-1 blue) has a monochromatic
chosen set; at most K chosen (totalizer).  Symmetry: WLOG {0..n-1} is an edge.  With --pairs, every
pair of vertices lies in a chosen set: valid when m(n, v-1) > K (merge two vertices that never meet
and the hypergraph keeps its edges count or less on v-1 vertices).  UNSAT means m(n, v) > K.
--cnf writes the formula (for an external solver with a DRAT proof).
Usage: exact_sat.py --n 5 --v 13 --K 50 --pairs
"""
import argparse, time
from itertools import combinations
from pysat.card import CardEnc, EncType
from pysat.formula import CNF
from pysat.solvers import Cadical153
ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, required=True); ap.add_argument("--v", type=int, required=True)
ap.add_argument("--K", type=int, required=True); ap.add_argument("--pairs", action="store_true")
ap.add_argument("--cnf")
a = ap.parse_args(); n, v, K = a.n, a.v, a.K
S = list(combinations(range(v), n)); var = {s: i + 1 for i, s in enumerate(S)}
cnf = CNF()
for c in range(1 << (v - 1)):
    red = {x for x in range(v) if c >> x & 1}
    cnf.append([var[s] for s in S if all(x in red for x in s) or not any(x in red for x in s)])
cnf.append([var[tuple(range(n))]])
if a.pairs:
    for p in combinations(range(v), 2):
        cnf.append([var[s] for s in S if p[0] in s and p[1] in s])
cnf.extend(CardEnc.atmost(list(var.values()), bound=K, top_id=len(S), encoding=EncType.totalizer).clauses)
if a.cnf: cnf.to_file(a.cnf)
t0 = time.time()
with Cadical153(bootstrap_with=cnf.clauses) as s:
    sat = s.solve()
    if sat:
        E = [x for x in S if s.get_model()[var[x] - 1] > 0]
        print(f"SAT: {len(E)} edges, e.g. {E[:3]} ({time.time()-t0:.0f}s)")
    else:
        print(f"UNSAT: m({n},{v}) > {K} ({time.time()-t0:.0f}s)")
