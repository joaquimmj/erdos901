#!/usr/bin/env python3
"""Validity of the local inequalities on real non-2-colourable hypergraphs (root = a vertex of maximum degree, put first or last).
 1. greedy colouring along every order (or a sample): some edge is blue, and its first vertex i satisfies the local indicator
    a_i >= 1 and l'_g >= 1 (kind M: edge last at the second vertex of g, avoiding i);
 2. S = sum_i P[indicator at i] >= 1 (exact average over all orders when v <= 9, else a sample);
 3. val(T_H) = sum over pivots of the inner LP minimum at the true triple counts >= S >= 1 (exact LP, floating point).
Usage: test_valid.py fano|k53|st|aht [root] [samples]"""
import sys, itertools, random, time
import numpy as np, highspy
sys.path.insert(0, "../..")
import hg
from local import RLP, Place
from blocks import pivot_family
from test_place import tcounts

def inner_min(A, lo, c):
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1)
    nz = A.shape[1]; A = A.tocsc(); inf = highspy.kHighsInf
    lp = highspy.HighsLp(); lp.num_col_ = nz; lp.num_row_ = A.shape[0]; lp.col_cost_ = c; lp.col_lower_ = np.full(nz, -inf); lp.col_upper_ = np.full(nz, inf)
    lp.row_lower_ = lo; lp.row_upper_ = np.full(len(lo), inf); lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data; h.passModel(lp); h.run()
    st = h.modelStatusToString(h.getModelStatus())
    return h.getObjectiveValue() if st == "Optimal" else (-np.inf if "nbounded" in st else np.nan), st

def indicators(H, x, order, root, gk):
    """per pivot position: indicator; also the first vertices of blue edges of the greedy colouring"""
    W = len(order); pos = {u: p for p, u in enumerate(order)}; pos[x] = -1 if root == "first" else W
    P = [sorted(pos[u] for u in e) for e in H]; who = {p: u for u, p in pos.items()}
    last = [p[-1] for p in P]; first = [p[0] for p in P]
    ind = np.zeros(W)
    for i in range(W):
        a = sum(l == i for l in last)
        if not a: continue
        for e, p in zip(H, P):
            if p[0] != i or p[0] < 0 or p[0] >= W: continue
            q = p[1]
            if q >= W: continue
            l = sum(1 for f, pf in zip(H, P) if pf[-1] == q and (gk == "L" or i not in pf))
            if l >= 1: ind[i] = 1; break
    red = {}
    for p in sorted(who):
        u = who[p]; red[u] = not any(pf[-1] == p and all(red.get(who[z], False) for z in pf[:-1]) for pf in P)
    blue = [e for e in H if not any(red[u] for u in e)]
    assert not any(all(red[u] for u in e) for e in H)
    return ind, blue, pos

if __name__ == "__main__":
    name = sys.argv[1]; root = sys.argv[2] if len(sys.argv) > 2 else "first"; ns = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
    H = {"fano": hg.fano, "k53": lambda: hg.complete(3)}.get(name, None)
    if H: H = H()
    else: H = hg.read_edges({"st": "../../constructions/seymour_toft.txt", "aht": "../../constructions/aht51.txt"}[name])
    if name == "k53": H = [e for e in itertools.combinations(range(5), 3)]
    H = [frozenset(e) for e in H]; V = sorted(set().union(*H)); n = len(H[0]); v = len(V); K = len(H)
    deg = {u: sum(u in e for e in H) for u in V}; x0 = max(V, key=lambda u: deg[u]); mp = {x0: v - 1}; k = 0
    for u in V:
        if u != x0: mp[u] = k; k += 1
    H = [frozenset(mp[u] for u in e) for e in H]; x = v - 1; d = deg[x0]; d0 = min(deg.values())
    pairs = all(any(a in e and b in e for e in H) for a, b in itertools.combinations(range(v), 2))
    print(name, "n", n, "v", v, "K", K, "root degree", d, "min degree", d0, "pairs covered", pairs, "root", root)
    M = RLP(n, v, K, d, 0, pairs, d0=d0 if pairs else None, rootmax=True); T = tcounts(M, H, x); t1 = np.r_[1., T]
    eqv = max(abs(e[0] + e[1:] @ T) for _, e in M.eq); rows = (M.R[:, 0] + M.R[:, 1:] @ T).min()
    print("  equalities max residual %.1e, rooted rows min %.3e (>= 0 expected)" % (eqv, rows))
    # brute force / sample of orders
    others = list(range(v - 1)); t0 = time.time()
    allp = v <= 9
    perms = itertools.permutations(others) if allp else (random.Random(1).sample(others, len(others)) for _ in range(ns))
    S = {"L": np.zeros(v - 1), "M": np.zeros(v - 1)}; cnt = 0; bad = 0
    for order in perms:
        for gk in ("L", "M"):
            ind, blue, pos = indicators(H, x, list(order), root, gk); S[gk] += ind
            if gk == "M":
                for g in blue:
                    i = min(pos[u] for u in g)
                    if not (0 <= i < v - 1 and ind[i]): bad += 1
                if not blue: bad += 1
        cnt += 1
    for gk in S: S[gk] /= cnt
    print("  orders %d (%s): greedy check failures %d ; sum_i P[ind] : L %.4f  M %.4f" % (cnt, "all" if allp else "sample", bad, S["L"].sum(), S["M"].sum()))
    P = Place(M, root)
    for pv, gv, cl in (("ab", "", "one"), ("ab", "l", "q"), ("ab", "m", "q"), ("abd", "m", "q")):
        fam = pivot_family(P, M, pvars=pv, gvars=gv, classes=cl, d0=d0)
        val = 0.; sts = set()
        for A, lo, C in fam:
            z, st = inner_min(A, lo, C @ t1); val += z; sts.add(st)
        print("  family p=%s g=%s c=%s : val(T_H) = %.4f  %s" % (pv, gv or "-", cl, val, sts))
