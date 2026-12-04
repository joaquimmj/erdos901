#!/usr/bin/env python3
"""Joint search for a component with a cheap tied face: C (u-uniform) and F (w-uniform) on v vertices
such that in EVERY 2-colouring some colour c makes both C and F c-monochromatic (common-colour face).
Then C is non-2-colourable and F is a face of weight w tied to C (see cface.py, fsweep.py).

min |F|  s.t. |C| <= cmax        (or --fmax: min |C| s.t. |F| <= fmax)
Exact CP-SAT model over ALL 2^(v-1) colourings (vertex 0 red; the condition is colour-symmetric),
one boolean z per colouring (z: red is the common colour).  Brute-force re-check of the answer.
Usage: pairs.py --u 3 --w 2 --v 9 --cmax 8 [--time 600] [--out prefix]
"""
import argparse
from itertools import combinations
from ortools.sat.python import cp_model
from cface import common_ok

def solve(u, w, v, cmax=None, fmax=None, tl=600):
    V = range(v)
    CU = [frozenset(t) for t in combinations(V, u)]; CW = [frozenset(t) for t in combinations(V, w)]
    m = cp_model.CpModel()
    x = [m.NewBoolVar("") for _ in CU]; y = [m.NewBoolVar("") for _ in CW]
    for b in range(0, 1 << v, 2):                      # bit 0 clear: vertex 0 red (bit = 1 means blue)
        z = m.NewBoolVar("")
        for blue, lit in ((0, z), (1, z.Not())):
            mono = lambda e: all((b >> i & 1) == blue for i in e)
            m.AddBoolOr([x[j] for j, e in enumerate(CU) if mono(e)] or [m.NewConstant(0)]).OnlyEnforceIf(lit)
            m.AddBoolOr([y[j] for j, f in enumerate(CW) if mono(f)] or [m.NewConstant(0)]).OnlyEnforceIf(lit)
    if fmax is None: m.Add(sum(x) <= cmax); m.Minimize(sum(y))
    else: m.Add(sum(y) <= fmax); m.Minimize(sum(x))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = tl; s.parameters.num_workers = 1
    st = s.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None, None, st == cp_model.INFEASIBLE
    C = [CU[j] for j in range(len(CU)) if s.Value(x[j])]; F = [CW[j] for j in range(len(CW)) if s.Value(y[j])]
    for b in range(1 << (v - 1)):
        assert common_ok(C, F, {i: bool(b >> i & 1) for i in V})
    return C, F, st == cp_model.OPTIMAL

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ("u", "w", "v"): ap.add_argument("--" + k, type=int, required=True)
    ap.add_argument("--cmax", type=int); ap.add_argument("--fmax", type=int)
    ap.add_argument("--time", type=float, default=600); ap.add_argument("--out")
    a = ap.parse_args()
    C, F, ok = solve(a.u, a.w, a.v, a.cmax, a.fmax, a.time)
    tag = f"u={a.u} w={a.w} v={a.v} cmax={a.cmax} fmax={a.fmax}:"
    if C is None: print(tag, "INFEASIBLE" if ok else "no answer (timeout)", flush=True); raise SystemExit
    print(tag, f"|C|={len(C)} |F|={len(F)} {'optimal' if ok else 'feasible, not proved optimal'}, brute-force checked")
    print("C", sorted(map(sorted, C))); print("F", sorted(map(sorted, F)), flush=True)
    if a.out:
        for H, s in ((C, "C"), (F, "F")):
            with open(f"{a.out}_{s}.txt", "w") as f:
                for e in sorted(map(sorted, H)): f.write(" ".join(map(str, e)) + "\n")
