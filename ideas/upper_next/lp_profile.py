#!/usr/bin/env python3
"""Range of the pair-intersection profile allowed by the triple LP (ideas/triples_lp/lp3.py rows).

For a hypothetical 5-uniform non-2-colourable H with K edges on v vertices (pair-covered with
--pairs), N_i = number of ordered pairs of edges (e, e') with |e & e'| = i.  The triple LP is a
relaxation, so every real H satisfies min_LP N_i <= N_i(H) <= max_LP N_i.  FLOATING POINT (HiGHS),
used only to steer searches, never as a proof.  Prints the profile of the explicit 51 for comparison.
Usage: lp_profile.py v K [--pairs]
"""
import os, sys
import numpy as np, highspy
from scipy.sparse import csc_matrix
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "ideas", "triples_lp"))
from lp3 import LP


def primal(M, K, obj):
    """optimise obj . y over {rows >= 0, equalities, y >= 0}; T = K^2 y. Returns value of obj . T or None."""
    n, N = M.n, M.N
    A = M.R[:, 2:] * K * K; c = M.R[:, 0] + M.R[:, 1] * K
    sc = np.maximum(np.abs(A).max(1), np.abs(c)); sc[sc == 0] = 1; A = A / sc[:, None]; c = c / sc
    eqs = []; e = np.zeros(N); e[M.Nv(n)] = K; eqs.append((e, 1.)); e = np.zeros(N)
    for i in range(M.i0, n + 1): e[M.Nv(i)] += 1
    eqs.append((e, 1.))
    for i in range(M.i0, n + 1):
        e = np.zeros(N)
        for t in M.ot:
            if t[0] + t[1] == i: e[M.id[(t[0],) + tuple(sorted(t[1:]))]] += 1
        e[M.Nv(i)] -= K; eqs.append((e / K, 0.))
    B = np.vstack([A] + [q[0][None] for q in eqs])
    lo = np.r_[-c, [q[1] for q in eqs]]; hi = np.r_[np.full(len(c), 1e30), [q[1] for q in eqs]]
    C = csc_matrix(B)
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1)
    lp = highspy.HighsLp(); lp.num_col_ = N; lp.num_row_ = B.shape[0]
    lp.col_cost_ = np.asarray(obj, float); lp.col_lower_ = np.zeros(N); lp.col_upper_ = np.full(N, 1e30)
    lp.row_lower_ = lo; lp.row_upper_ = hi
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = C.indptr, C.indices, C.data
    h.passModel(lp); h.run()
    if h.getModelStatus() != highspy.HighsModelStatus.kOptimal: return None
    return h.getObjectiveValue() * K * K


def profile_51():
    E = [frozenset(map(int, l.split())) for l in open(os.path.join(ROOT, "constructions", "aht51.txt")) if l.strip()]
    N = [0] * 6
    for a in E:
        for b in E: N[len(a & b)] += 1
    return N


if __name__ == "__main__":
    v, K = int(sys.argv[1]), int(sys.argv[2]); pairs = "--pairs" in sys.argv
    M = LP(5, v, 1, pairs)
    out = []
    for i in range(M.i0, 5):
        o = np.zeros(M.N); o[M.Nv(i)] = 1
        mn = primal(M, K, o); mx = primal(M, K, -o)
        out.append(f"N{i} in [{mn:.1f}, {-mx:.1f}]" if mn is not None and mx is not None else f"N{i}: infeasible")
    print(f"v={v} K={K} pairs={pairs}: " + "; ".join(out), "| 51 on 17 vertices:", profile_51(), flush=True)
