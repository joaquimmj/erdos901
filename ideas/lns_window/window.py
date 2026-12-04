#!/usr/bin/env python3
"""Exact window replacement for an explicit non-2-colourable n-uniform hypergraph H.

Pick a vertex window W and a set D of edges to delete (default: the edges inside W).
New edges are restricted to n-subsets of W, so a colouring only matters through its
pattern on W.  Enumerate all patterns p on W (first window vertex fixed to colour 0;
everything is colour-swap symmetric), keep those that extend to a proper colouring of
H minus D (SAT with assumptions), and solve the exact set cover
    min |X|, X subset of C(W, n), every kept pattern has a monochromatic set in X.
This is the CEGAR of search/cegar.py with all constraints enumerated up front, so the
answer is exact for (H, W, D): if the optimum is >= |D|, no smaller replacement exists.

Usage: window.py --file H.txt --window 17,18,...  [--delete-groups ...] --time 600
       (as a module: run(H, W, D, time) -> dict)
"""
import argparse, json, os, sys, time
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

ROOT = "/home/user/erdos901"
sys.path.insert(0, ROOT)
from hg import read_edges, write_edges


def extendable_patterns(rest, v, W):
    """masks p over positions of W (bit i <-> W[i]), bit 0 = 0, extending to a proper colouring of rest"""
    from pysat.solvers import Cadical153
    s = Cadical153()
    for e in rest:
        s.add_clause([x + 1 for x in e]); s.add_clause([-(x + 1) for x in e])
    w, out = len(W), []
    for p in range(0, 1 << w, 2):
        if s.solve(assumptions=[(W[i] + 1) if p >> i & 1 else -(W[i] + 1) for i in range(w)]):
            out.append(p)
    s.delete()
    return np.array(out, dtype=np.int64)


def run(H, W, D, n, tl=600, log=print):
    t0 = time.time()
    v = max(map(max, H)) + 1
    Dset = set(D)
    rest = [e for e in H if e not in Dset]
    W = sorted(W); w = len(W)
    P = extendable_patterns(rest, v, W)
    log(f"  w={w} |D|={len(D)} extendable patterns {len(P)}/{1 << (w - 1)} ({time.time()-t0:.1f}s)")
    cands = np.array([sum(1 << i for i in c) for c in combinations(range(w), n)], dtype=np.int64)
    full = (1 << w) - 1
    if len(P) == 0:
        return {"status": "rest_suffices", "D": len(D), "best": 0, "new": []}
    # rows are generated lazily (cutting planes): a pattern p needs a chosen candidate inside one colour class
    nb = np.array([bin(int(p)).count("1") for p in P])
    if (np.maximum(nb, w - nb) < n).any():
        return {"status": "impossible", "D": len(D)}
    def row(p):
        return np.nonzero(((p & cands) == 0) | (((p ^ full) & cands) == 0))[0]
    def coverage(sel, xs):
        cov = np.zeros(len(P))
        for j, xj in zip(sel, xs):
            c = cands[j]; m = P & c
            cov += xj * ((m == 0) | (m == c))
        return cov
    order = np.argsort(np.abs(2 * nb - w))          # most balanced patterns first (fewest candidates)
    rows = [row(P[k]) for k in order[:1000]]
    rep = {"w": w, "D": len(D), "patterns": int(len(P)), "cols": int(len(cands))}
    def master(integer, target=None):
        while True:
            left = tl - (time.time() - t0)
            if left < 5: return None, "timeout"
            ri = np.concatenate([np.full(len(r), k) for k, r in enumerate(rows)]); ci = np.concatenate(rows)
            A = csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(len(rows), len(cands)))
            obj = np.ones(len(cands)); cons = [LinearConstraint(A, lb=1, ub=np.inf)]
            if target is not None: cons.append(LinearConstraint(obj.reshape(1, -1), lb=0, ub=target))
            r = milp(obj, constraints=cons, integrality=np.ones(len(cands)) if integer else None,
                     bounds=Bounds(0, 1), options={"time_limit": left, "disp": False})
            if r.x is None: return None, ("infeasible" if r.status == 2 else "timeout")
            if r.status != 0 and not integer: return None, "timeout"
            sel = np.nonzero(r.x > 1e-9)[0]
            cov = coverage(sel, r.x[sel])
            bad = np.nonzero(cov < 1 - 1e-7)[0]
            if len(bad) == 0: return r, "ok"
            bad = bad[np.argsort(cov[bad])][:2000]
            rows.extend(row(P[k]) for k in bad)
    lp, st = master(False)
    rep["lp"] = lp.fun if lp is not None else None; rep["rows"] = len(rows)
    log(f"  LP bound {rep['lp']} rows={len(rows)} ({time.time()-t0:.1f}s)")
    if lp is None:
        rep["status"] = "lp_" + st; return rep
    if np.ceil(lp.fun - 1e-6) >= len(D):
        rep["status"] = "lp_proves_no_gain"; return rep
    r, st = master(True, len(D) - 1)
    rep["rows"] = len(rows)
    if r is None:
        rep["status"] = "infeasible_below_D" if st == "infeasible" else "timeout"
        return rep
    X = [frozenset(W[i] for i in range(w) if cands[j] >> i & 1) for j in np.nonzero(r.x > .5)[0]]
    rep.update(status="IMPROVED", best=len(X), optimal=r.status == 0, new=[sorted(e) for e in X])
    return rep


def sat_non2col(H):
    from pysat.solvers import Cadical153, Glucose4
    res = []
    for S in (Cadical153, Glucose4):
        with S() as s:
            for e in H:
                s.add_clause([x + 1 for x in e]); s.add_clause([-(x + 1) for x in e])
            res.append(not s.solve())
    return all(res)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--file", required=True)
    ap.add_argument("--window", required=True, help="comma-separated vertices")
    ap.add_argument("--time", type=float, default=600)
    ap.add_argument("--out")
    a = ap.parse_args()
    H = read_edges(a.file); n = len(H[0])
    W = [int(x) for x in a.window.split(",")]
    D = [e for e in H if e <= set(W)]
    rep = run(H, W, D, n, a.time)
    print(json.dumps({k: v for k, v in rep.items() if k != "new"}))
    if rep["status"] == "IMPROVED":
        H2 = [e for e in H if e not in set(D)] + [frozenset(e) for e in rep["new"]]
        assert len(set(H2)) == len(H2) and all(len(e) == n for e in H2)
        ok = sat_non2col(H2)
        print("NEW", len(H2), "edges, non-2-colourable (Cadical+Glucose):", ok)
        if ok and a.out: write_edges(H2, a.out)
