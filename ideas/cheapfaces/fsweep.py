#!/usr/bin/env python3
"""Face-skeleton sweep with a configurable face table (generalises ../overlap/wfaces.py).

A component of weight u may enter a skeleton set with any of its options (w, cost): w = u is the
component itself, w < u a tied face (same colour as the component).  Set cost = min product of
option costs with total weight >= n (knapsack DP, exact).  Skeleton optimum = exact covering ILP
over all 2^(p-1) colourings (HiGHS), as in wfaces.py.

--table optimistic : every u gets every w < u at the LOWER BOUND cost  max(M[w], u)
                     (a tied w-face is non-2-colourable, and |F| >= tau(F) >= u, see README).
                     Nothing found here => no face table of any cost can help these shapes.
--table FILE.json  : {"u": {"w": cost}} explicit faces (e.g. the ones found by pairs.py).
--table none       : plain weighted products (control).
Usage: fsweep.py --n 8 --sweep 9 --table optimistic [--maxw 6]
       fsweep.py --n 13 --weights 5,5,5,5,5,3,3,3,3,2,1,1,1 --table optimistic
"""
import argparse, json, time
from itertools import combinations_with_replacement
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

M = {1: 1, 2: 3, 3: 7, 4: 23, 5: 51, 6: 147, 7: 421, 8: 1163, 9: 2401, 10: 7803, 11: 21568,
     12: 55223, 13: 158061, 14: 426775, 15: 857157, 16: 3076791, 17: 8614403}

def table_opt(maxu=17):
    return {u: {w: max(M[w], u) for w in range(1, u)} for u in range(2, maxu + 1)}   # |F| >= tau(F) >= u

def opts(u, T):
    """u: a weight (plain component, faces from T[u]) or a dict {w: cost} (an explicit face type)"""
    if isinstance(u, dict): return sorted(u.items())
    o = dict(T.get(u, {})); o[u] = M[u]
    return sorted(o.items())

def wt(u): return max(u) if isinstance(u, dict) else u

def set_cost(n, ws, T):
    """min product of option costs with total weight >= n; (cost, options) or (None, None)"""
    dp = {0: (1, ())}
    for u in ws:
        nd = {}
        for w0, (c0, ch) in dp.items():
            for w, c in opts(u, T):
                k = min(n, w0 + w)
                if k not in nd or c0 * c < nd[k][0]: nd[k] = (c0 * c, ch + ((w, c),))
        dp = nd
    return dp.get(n, (None, None))

def solve(n, u, T, target=None, tl=20):
    p = len(u); full = (1 << p) - 1; Ss, cost, how = [], [], []
    cache = {}
    key = [tuple(sorted(x.items())) if isinstance(x, dict) else x for x in u]   # hashable member descriptors
    def sc(s):
        ws = tuple(key[i] for i in range(p) if s >> i & 1)
        if ws not in cache: cache[ws] = set_cost(n, [u[i] for i in range(p) if s >> i & 1], T)
        return cache[ws]
    for s in range(1, 1 << p):
        c, ch = sc(s)
        if c is None or (target and c > target): continue
        # dominated if a one-smaller subset reaches n at no larger cost (it covers more colourings)
        if any(s >> i & 1 and sc(s ^ (1 << i))[0] is not None and sc(s ^ (1 << i))[0] <= c for i in range(p)):
            continue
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

def load(t):
    if t == "optimistic": return table_opt()
    if t == "none": return {}
    return {int(u): {int(w): c for w, c in d.items()} for u, d in json.load(open(t)).items()}

if __name__ == "__main__":
    assert solve(8, (5, 3, 3, 1, 1, 1, 1, 1, 1), {})[0] == 1163      # self-check: n = 8 record skeleton
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True); ap.add_argument("--weights"); ap.add_argument("--sweep", type=int)
    ap.add_argument("--table", default="none"); ap.add_argument("--target", type=int)
    ap.add_argument("--time", type=float, default=20); ap.add_argument("--maxw", type=int, default=6)
    ap.add_argument("--minp", type=int, default=2)
    ap.add_argument("--types", help="JSON list of face types [{w: cost}], each shape gets 1..--maxtyped of them")
    ap.add_argument("--maxtyped", type=int, default=2)
    a = ap.parse_args(); n = a.n; T = load(a.table)
    if a.weights:
        c, ok, sets = solve(n, [int(x) for x in a.weights.split(",")], T, a.target, a.time)
        print("cost", c, "proved:", ok, "record", M[n])
        for s, ch in sets: print(" ", s, ch)
    elif a.types:
        TY = [{int(w): c for w, c in d.items()} for d in json.load(open(a.types))]
        TY = [d for d in TY if max(d) < n]
        best, t0, unres = a.target or M[n], time.time(), 0
        for p in range(a.minp, a.sweep + 1):
            for k in range(1, min(a.maxtyped, p) + 1):
                for ty in combinations_with_replacement(range(len(TY)), k):
                    for pl in combinations_with_replacement(range(min(n - 1, a.maxw), 0, -1), p - k):
                        u = [TY[t] for t in ty] + list(pl)
                        if sum(map(wt, u)) < n: continue
                        c, ok, sets = solve(n, u, T, best, a.time)
                        unres += not ok
                        if c is not None and (c < best or c < M[n]):
                            print(f"[{time.time()-t0:.0f}s] n={n} cost {c} ({'RECORD' if c < M[n] else 'ties'}) members {u} "
                                  f"proved={ok} sets {sets}", flush=True)
                            best = min(best, c)
            print(f"[{time.time()-t0:.0f}s] n={n} p={p} done, best {best}, unresolved {unres}", flush=True)
    else:
        best, t0, unres = a.target or M[n], time.time(), 0
        for p in range(a.minp, a.sweep + 1):
            for u in combinations_with_replacement(range(min(n - 1, a.maxw), 0, -1), p):
                if sum(u) < n: continue
                c, ok, sets = solve(n, u, T, best, a.time)
                unres += not ok
                if c is not None and (c < best or c < M[n]):
                    print(f"[{time.time()-t0:.0f}s] n={n} cost {c} ({'RECORD' if c < M[n] else 'ties'}) weights {u} "
                          f"proved={ok} sets {sets}", flush=True)
                    best = min(best, c)
            print(f"[{time.time()-t0:.0f}s] n={n} p={p} done, best {best}, unresolved {unres}", flush=True)
