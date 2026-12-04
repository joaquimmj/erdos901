#!/usr/bin/env python3
"""Exact distance from an n-uniform hypergraph H to the nearest small non-2-colourable one.

delta_K(H) = min |H \\ G| over non-2-colourable n-uniform G on V = V(H) + `--extra` vertices
with |G| <= K.  ILP over all n-subsets s of [V] (x_s binary):
    min sum_{s in H} (1 - x_s)   s.t.  sum_s x_s <= K,
    sum_{s monochromatic in c} x_s >= 1  for the colourings c in R.
R = colourings with t(c) <= L, t(c) = number of edges of H monochromatic in c (vertex 0 has
colour 0).  Any R gives a relaxation, so the optimum (or HiGHS's dual bound at the time limit)
is a valid LOWER bound on delta_K(H).  L = 0 is the pure covering bound: the added sets alone
must kill every proper colouring of H.  If the optimal G is non-2-colourable (brute force) it
is a genuine example; otherwise its proper colourings are added to R and we re-solve (CEGAR).

Usage: dist.py H.txt [--L 0] [--K 50] [--extra 0] [--time 600] [--iters 20]
"""
import argparse, os, sys, time
from itertools import combinations
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import hg


def mono(cols, x):
    return ((cols & x) == 0) | ((cols & x) == x)


def dist(H, L=0, K=50, extra=0, tlimit=600, iters=20, log=print):
    H = sorted(tuple(sorted(e)) for e in H); n = len(H[0])
    V = 1 + max(map(max, H)) + extra
    cand = list(combinations(range(V), n)); idx = {s: i for i, s in enumerate(cand)}
    cm = np.array([sum(1 << x for x in s) for s in cand], dtype=np.int64)
    inH = np.zeros(len(cand)); inH[[idx[e] for e in H]] = 1
    cols = np.arange(1 << (V - 1), dtype=np.int64) << 1
    t = np.zeros(len(cols), np.int32)
    for x in cm[inH == 1]: t += mono(cols, x)
    R = cols[t <= L]
    log(f"V={V} cand={len(cand)} |H|={len(H)} proper(H)={int((t == 0).sum())} L={L} K={K} rows={len(R)}")
    t0 = time.time(); lb = 0
    for it in range(1, iters + 1):
        B = np.array([mono(R, s) for s in cm]).T                 # rows x cand, bool
        cons = [LinearConstraint(csr_matrix(B.astype(np.float64)), 1, np.inf),
                LinearConstraint(np.ones((1, len(cand))), -np.inf, K)]
        left = tlimit - (time.time() - t0)
        if left <= 1: break
        res = milp(-inH, constraints=cons, integrality=np.ones(len(cand)), bounds=Bounds(0, 1),
                   options={"time_limit": left, "disp": False})
        if res.status == 2:
            log("infeasible: no non-2-colourable G with <= K edges at all on these vertices"); return 10**9, None
        db = getattr(res, "mip_dual_bound", None)
        if db is None or not np.isfinite(db): break
        lb = max(lb, len(H) + int(np.ceil(db - 1e-6)))           # db is a lower bound on -kept
        if res.x is None: break
        sel = np.flatnonzero(res.x > 0.5); kept = int(inH[sel].sum())
        bad = np.zeros(len(cols), bool)
        for x in cm[sel]: bad |= mono(cols, x)
        P = cols[~bad]
        log(f"it {it}: lower bound {lb} (status {res.status}); solution {len(sel)} edges, deletes {len(H)-kept}, "
            f"{len(P)} proper colourings [{time.time()-t0:.0f}s]")
        if len(P) == 0:
            G = [frozenset(cand[i]) for i in sel]
            assert hg.proper_coloring(G) is None and len(G) <= K
            if res.status == 0: return len(H) - kept, G                # exact distance
            return lb, G
        if res.status != 0: break
        R = np.concatenate([R, P])
    return lb, None


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file"); ap.add_argument("--L", type=int, default=0)
    ap.add_argument("--K", type=int, default=50); ap.add_argument("--extra", type=int, default=0)
    ap.add_argument("--time", type=float, default=600); ap.add_argument("--iters", type=int, default=20)
    a = ap.parse_args()
    lb, G = dist(hg.read_edges(a.file), a.L, a.K, a.extra, a.time, a.iters, log=lambda s: print(s, flush=True))
    print(f"RESULT {a.file} L={a.L} K={a.K} extra={a.extra}: distance >= {lb}" + (" ; FOUND" if G else ""), flush=True)
    if G: hg.write_edges(G, a.file + ".found.txt")
