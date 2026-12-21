"""Active rooted rows for (n,v,K,d): cached list of row indices (of Theta.R) that are binding for the one-class family."""
import os, numpy as np, time
from theta import Theta, CG
from local import Place, H
from blocks import pivot_family
def active(Th, P, key):
    p = os.path.join(H, "cache", "act_%s.npy" % key)
    if os.path.exists(p): return np.load(p)
    Th.fams = []; Th.add_family(pivot_family(P, Th.M, classes="one")); G = CG(Th); G.run(); r = np.where(G.ract)[0]; Th.fams = []
    np.save(p, r); return r
def solve_rows(Th, ract, solver="ipm", verb=False, maxr=6):
    """solve with the rooted rows restricted to ract, add violated rows until none"""
    Rfull = Th.R; sv = Th.sv; Rn = Rfull / np.maximum(np.abs(Rfull[:, 1:]).max(1) * sv, np.abs(Rfull[:, 0]))[:, None]; tt = 0
    for r in range(maxr):
        Th.R = Rfull[ract]; th, T = Th.solve(solver=solver); tt += Th.time; Th.R = Rfull
        if T is None: return th, T, tt
        val = Rn[:, 0] + Rn[:, 1:] @ T; bad = np.setdiff1d(np.where(val < -1e-9)[0], ract)
        if verb: print("   rows", len(ract), "theta %.5f" % th, "violated", len(bad), "%.0fs" % Th.time, flush=True)
        if not len(bad): break
        ract = np.union1d(ract, bad)
        if getattr(Th, "actkey", None): np.save(os.path.join(H, "cache", "act_%s.npy" % Th.actkey), ract)
    Th.ract = ract; return th, T, tt
