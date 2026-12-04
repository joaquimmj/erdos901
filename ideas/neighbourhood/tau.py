#!/usr/bin/env python3
"""Covering bound: tau(H) = min number of n-subsets of [V] that are monochromatic in every
proper 2-colouring of H (V = V(H) + `--extra` vertices; vertex 0 has colour 0).

If G is non-2-colourable on [V] with |G| <= K, the new sets A = G \\ H kill every proper
colouring of H, so |A| >= tau and |H \\ G| = |H| - |G| + |A| >= tau - (K - |H|).
So no such G is within distance tau - 1 - (K - |H|) deletions of H.  Prints the LP bound
and the ILP optimum (or HiGHS's dual bound at the time limit): both are valid lower bounds.

Usage: tau.py H.txt [H2.txt ...] [--extra 0] [--time 300]
"""
import argparse, os, sys, time
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import hg


def tau(H, extra=0, tlimit=300):
    n = len(H[0]); V = 1 + max(map(max, H)) + extra
    cand = list(combinations(range(V), n))
    cm = np.array([sum(1 << x for x in s) for s in cand], dtype=np.int64)
    cols = np.arange(1 << (V - 1), dtype=np.int64) << 1
    bad = np.zeros(len(cols), bool)
    for e in H:
        x = sum(1 << i for i in e); bad |= ((cols & x) == 0) | ((cols & x) == x)
    P = cols[~bad]
    B = csr_matrix(np.array([((P & s) == 0) | ((P & s) == s) for s in cm]).T.astype(np.float64))
    best1 = int(B.sum(axis=0).max())                       # most colourings one set kills
    c = [LinearConstraint(B, 1, np.inf)]; o = np.ones(len(cand))
    lp = milp(o, constraints=c, bounds=Bounds(0, 1)).fun
    r = milp(o, constraints=c, integrality=o, bounds=Bounds(0, 1),
             options={"time_limit": tlimit, "disp": False})
    db = getattr(r, "mip_dual_bound", None)
    lb = max(int(np.ceil(lp - 1e-6)), int(np.ceil(db - 1e-6)) if db is not None and np.isfinite(db) else 0); ub = int(round(r.fun)) if r.x is not None else None
    return dict(V=V, proper=len(P), best1=best1, lp=lp, lb=lb, ub=ub, exact=r.status == 0,
                cover=[cand[i] for i in np.flatnonzero(r.x > 0.5)] if r.x is not None else None)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+"); ap.add_argument("--extra", type=int, default=0)
    ap.add_argument("--time", type=float, default=300); ap.add_argument("--K", type=int, default=50)
    a = ap.parse_args()
    for f in a.files:
        H = hg.read_edges(f); t0 = time.time(); r = tau(H, a.extra, a.time)
        print(f"{f}: |H|={len(H)} V={r['V']} proper={r['proper']} max-kill={r['best1']} LP={r['lp']:.3f} "
              f"tau in [{r['lb']},{r['ub']}] exact={r['exact']} => any non-2-col G on V with <= {a.K} edges "
              f"deletes >= {r['lb'] - (a.K - len(H))} edges of H [{time.time()-t0:.0f}s]", flush=True)
