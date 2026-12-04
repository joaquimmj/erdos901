#!/usr/bin/env python3
"""Weighted products where a component may enter a skeleton set through a TIED FACE.

Component i (u_i-uniform, explicit C_i) has faces F = families of (u_i - k)-sets such that every edge of
C_i contains a member (tau.py gives the fewest).  In a 2-colouring C_i has a monochromatic edge e of
colour c_i; e contains a member of F, monochromatic of the same colour.  So in a skeleton set S each
member can contribute either a full edge (weight u_i, cost |C_i|) or a face member (weight u_i - k,
cost |F|), with the SAME colour c_i: the skeleton condition is unchanged (non-2-colourable family of
component sets), only the weight/cost of a set improves.  Same vertex set used in two roles.

cost(S) = min over face choices with total weight >= n of the product of the chosen costs.
Exact ILP over all 2^(p-1) colourings (p <= 14).
Usage: wfaces.py --n 8 --weights 5,3,3,1,1,1,1,1,1     |   wfaces.py --n 8 --sweep 9 [--target T]
"""
import argparse, time
from itertools import combinations_with_replacement, product
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

M = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51, 6: 147, 7: 421, 8: 1163, 9: 2401, 10: 7803, 11: 21568,
     12: 55223, 13: 158061, 14: 426775, 15: 857157, 16: 3076791, 17: 8614403}
# weight -> cost of the cheapest face, for the explicit components (tau.py, exact ILP):
# triangle, Fano, Seymour-Toft 23, AHT 51, product 147
FACES = {2: {1: 2}, 3: {2: 7, 1: 3}, 4: {3: 15, 2: 7, 1: 4}, 5: {4: 51, 3: 15, 2: 9, 1: 5},
         6: {3: 14, 2: 14, 1: 6}}
assert all(c >= {1: 1, 2: 3, 3: 7, 4: 23}[w] for f in FACES.values() for w, c in f.items())  # exact m(w), w<=4

def opts(u, use_faces=True):
    o = {u: M[u]}
    if use_faces: o.update(FACES.get(u, {}))
    return sorted(o.items())

def set_cost(n, ws, use_faces=True):
    """min product of costs with sum of weights >= n, one option per member; (cost, choice)"""
    best = (None, None)
    for ch in product(*(opts(w, use_faces) for w in ws)):
        if sum(x for x, _ in ch) >= n:
            c = 1
            for _, y in ch: c *= y
            if best[0] is None or c < best[0]: best = (c, ch)
    return best

def solve(n, u, target=None, tl=20, use_faces=True):
    p = len(u); full = (1 << p) - 1; Ss, cost, how = [], [], []
    tot = lambda s: sum(u[i] for i in range(p) if s >> i & 1)
    cache = {}
    for s in range(1, 1 << p):
        if tot(s) < n: continue
        ws = tuple(u[i] for i in range(p) if s >> i & 1)
        if ws not in cache: cache[ws] = set_cost(n, ws, use_faces)
        c, ch = cache[ws]
        # dominated if a one-smaller subset already reaches n at no larger cost (covers more colourings)
        dom = False
        for i in range(p):
            if s >> i & 1 and tot(s ^ (1 << i)) >= n:
                ws2 = tuple(u[j] for j in range(p) if (s ^ (1 << i)) >> j & 1)
                if ws2 not in cache: cache[ws2] = set_cost(n, ws2, use_faces)
                if cache[ws2][0] <= c: dom = True; break
        if dom or (target and c > target): continue
        Ss.append(s); cost.append(c); how.append(ch)
    if not Ss: return None, True, []
    S = np.array(Ss); cost = np.array(cost, float)
    sig = np.arange(1 << (p - 1))
    A = ((sig[:, None] & S) == S) | (((sig[:, None] ^ full) & S) == S)
    if not A.any(axis=1).all(): return None, True, []
    cons = [LinearConstraint(csr_matrix(A).astype(float), lb=1, ub=np.inf)]
    if target: cons.append(LinearConstraint(cost.reshape(1, -1), lb=0, ub=target))
    r = milp(cost, constraints=cons, integrality=np.ones(len(S)), bounds=Bounds(0, 1),
             options={"time_limit": tl, "disp": False})
    if r.x is None: return None, r.status == 2, []
    x = np.flatnonzero(r.x > .5)
    return int(round(cost[x].sum())), r.status == 0, [([i for i in range(p) if S[j] >> i & 1], how[j]) for j in x]

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True); ap.add_argument("--weights"); ap.add_argument("--sweep", type=int)
    ap.add_argument("--target", type=int); ap.add_argument("--time", type=float, default=20)
    ap.add_argument("--nofaces", action="store_true"); ap.add_argument("--maxw", type=int, default=6)
    a = ap.parse_args(); n = a.n
    if a.weights:
        u = [int(x) for x in a.weights.split(",")]
        c, ok, sets = solve(n, u, a.target, a.time, not a.nofaces)
        print("cost", c, "proved:", ok)
        for s, ch in sets: print(" ", s, "weight/cost per member", ch)
    else:
        best, t0 = a.target or M[n], time.time()
        for p in range(2, a.sweep + 1):
            for u in combinations_with_replacement(range(min(n - 1, a.maxw), 0, -1), p):
                if sum(u) < n: continue
                c, ok, sets = solve(n, u, best, a.time, not a.nofaces)
                if c is not None and c <= best:
                    print(f"[{time.time()-t0:.0f}s] n={n} cost {c} ({'RECORD' if c < M[n] else 'ties'}) weights {u} "
                          f"proved={ok} sets {[(s, ch) for s, ch in sets]}", flush=True)
                    best = min(best, c)
            print(f"[{time.time()-t0:.0f}s] n={n} p={p} done, best {best}", flush=True)
