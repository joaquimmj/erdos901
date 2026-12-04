#!/usr/bin/env python3
"""Seymour-type port gadgets, optimised by ILP, then fed to the generalised skeleton ILP (gwprod).

Gadget X(n, a, k, f): v = a*k + f vertices, port class P = the k disjoint a-blocks, internal class
Q = n-sets chosen (min |Q|, exact ILP with lazily added colourings) so that every colouring of V
either has a monochromatic Q-set or has both a red and a blue block.  The 23 is X(4,2,4,0) with
|Q| = 11 plus a triangle on the ports.  The gadget's true profile is then recomputed from its pieces
by enumeration (gwprod.gadget), and the skeleton ILP combines it with heavy components.

Usage: portgadget.py --n 6 --a 3 --k 4 [--f 0] [--heavy 3] [--time 300]
"""
import argparse, itertools, sys, os, time, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gwprod as G


def min_Q(n, a, k, f, tl=300, ub=None):
    v = a * k + f
    x = np.arange(1 << (v - 1), dtype=np.int64)            # colourings up to complement (vertex v-1 blue)
    red = np.zeros(len(x), bool); blue = np.zeros(len(x), bool)
    for b in range(k):
        m = ((1 << a) - 1) << (a * b); red |= (x & m) == m; blue |= (x & m) == 0
    bad = x[~(red & blue)]
    cols = np.array([sum(1 << i for i in c) for c in itertools.combinations(range(v), n)], dtype=np.int64)
    rng = np.random.default_rng(0); rows = rng.choice(bad, min(400, len(bad)), replace=False)
    t0 = time.time()
    while True:
        A = ((rows[:, None] & cols) == cols) | ((rows[:, None] & cols) == 0)
        cons = [LinearConstraint(csr_matrix(A.astype(float)), lb=1, ub=np.inf)]
        left = tl - (time.time() - t0)
        if left <= 0: return None, False
        r = milp(np.ones(len(cols)), constraints=cons, integrality=np.ones(len(cols)), bounds=Bounds(0, 1),
                 options={"time_limit": left, "disp": False})
        if r.x is None: return None, r.status == 2
        ch = cols[r.x > .5]
        hit = np.zeros(len(bad), bool)
        for q in ch: hit |= ((bad & q) == q) | ((bad & q) == 0)
        if hit.all():
            return [frozenset(i for i in range(v) if q >> i & 1) for q in ch.tolist()], r.status == 0
        miss = bad[~hit]; rows = np.concatenate([rows, rng.choice(miss, min(300, len(miss)), replace=False)])


def port_gadget(n, a, k, f, tl=300):
    Q, ok = min_Q(n, a, k, f, tl)
    if Q is None: return None, ok
    P = [frozenset(range(a * b, a * b + a)) for b in range(k)]
    return G.gadget(f"X{n}.{a}.{k}.{f}", [P, sorted(Q, key=sorted)]), ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for o in ("n", "a", "k"): ap.add_argument("--" + o, type=int, required=True)
    ap.add_argument("--f", type=int, default=0); ap.add_argument("--time", type=float, default=300)
    ap.add_argument("--heavy", default=""); ap.add_argument("--out")
    A = ap.parse_args()
    g, ok = port_gadget(A.n, A.a, A.k, A.f, A.time)
    if g is None: print("no gadget", ok); sys.exit(0)
    print(f"gadget {g.name}: |P|={g.costs[0]} |Q|={g.costs[1]} Q-optimal={ok} profile={g.prof}", flush=True)
    heavy = [int(x) for x in A.heavy.split(",") if x] or [A.n - A.a]
    comps = [G.uniform(u) for u in heavy] + [g]
    c, ok2, sol = G.solve(A.n, comps, None, A.time)
    print(f"n={A.n} heavy {heavy} + {g.name}: cost {c} proved={ok2} (bound {G.M[A.n]}) skeleton {sol}", flush=True)
    if c and A.out and all(cp.pieces for cp in comps):
        H = G.build(A.n, comps, sol); G.write(H, A.out)
        print("explicit", len(H), "non2col", G.non2col(H))
