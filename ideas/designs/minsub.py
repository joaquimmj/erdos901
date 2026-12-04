#!/usr/bin/env python3
"""Exact minimum non-2-colourable subfamily of a candidate family F (CEGAR).
Master: min sum x_e s.t. for every colouring c seen, sum of x_e over edges of F monochromatic under c >= 1
(HiGHS). Oracle: CaDiCaL finds a proper 2-colouring of the chosen edges or proves none.
If none, the chosen subfamily is optimal (master is a relaxation) -> exact min over subfamilies of F.
Usage: python3 minsub.py family.txt [--time 800] [--out best.txt]"""
import argparse, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
from pysat.solvers import Cadical153
sys.path.insert(0, __import__("os").path.dirname(__file__))
from hg import read_edges, write_edges


def colouring(E, V):
    idx = {x: i + 1 for i, x in enumerate(V)}
    with Cadical153() as s:
        for e in E:
            s.add_clause([idx[x] for x in e]); s.add_clause([-idx[x] for x in e])
        if not s.solve(): return None
        m = s.get_model(); return {x for x in V if m[idx[x] - 1] > 0}


def minsub(F, budget=800, log=print, per_iter=20, seed=0):
    F = [frozenset(e) for e in F]; V = sorted(set().union(*F)); rng = np.random.default_rng(seed)
    rows = []; x = np.zeros(len(F)); t0 = time.time(); opt = True
    def mono_row(red):
        return [j for j, e in enumerate(F) if e <= red or not (e & red)]
    while time.time() - t0 < budget:
        chosen = [F[j] for j in range(len(F)) if x[j] > .5]
        red = colouring(chosen, V) if chosen else {y for y in V if rng.random() < .5}
        if red is None:
            return chosen, opt
        # add this colouring plus a few local flips that stay proper on the chosen edges
        for _ in range(per_iter):
            r = mono_row(red)
            if not r: return None, False   # F itself is 2-colourable
            if r and r not in rows: rows.append(r)
            y = V[rng.integers(len(V))]; red = red ^ {y}
            if any(e <= red or not (e & red) for e in chosen): red = red ^ {y}
        A = np.zeros((len(rows), len(F)))
        for i, r in enumerate(rows): A[i, r] = 1
        res = milp(np.ones(len(F)), constraints=LinearConstraint(csr_matrix(A), 1, np.inf),
                   integrality=np.ones(len(F)), bounds=Bounds(0, 1),
                   options={"time_limit": max(10, budget - (time.time() - t0)), "disp": False})
        if res.x is None: return None, False
        x = res.x; opt = res.status == 0; log(f"rows {len(rows)} master {round(res.fun)} {'opt' if res.status == 0 else res.message}", flush=True)
    return None, False


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("family"); ap.add_argument("--time", type=float, default=800)
    ap.add_argument("--out")
    a = ap.parse_args()
    F = read_edges(a.family)
    E, opt = minsub(F, a.time)
    if E is None: print("budget exhausted"); sys.exit(1)
    assert colouring(E, sorted(set().union(*E))) is None
    print(f"min non-2-colourable subfamily of {a.family} ({len(F)} edges): {len(E)}  exact={opt}")
    if a.out: write_edges(E, a.out)
